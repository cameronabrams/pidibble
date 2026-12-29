#!/usr/bin/env bash
# Release pidibble at a given version.
#
# Usage: ./scripts/release.sh <version>
# Example: ./scripts/release.sh 1.5.3
#
# Prerequisites (checked automatically):
#   - Working tree must be clean (no uncommitted changes)
#   - Must be on the main branch
#   - CHANGELOG.md must have an "## [Unreleased]" section
#
# What it does:
#   1. Rotates CHANGELOG.md: renames [Unreleased] to [<version>] - <date>
#      and inserts a fresh empty [Unreleased] section above it
#   2. Updates the version in pyproject.toml
#   3. Commits both changes as "Release v<version>"
#   4. Creates tag v<version>
#   5. Pushes the commit and the tag to origin
#   6. Waits for Read the Docs to publish `stable` at the new version, and
#      says so loudly if it does not (see "Docs assertion" below)
#
# The pushed tag triggers release.yaml, which runs tests, builds the package,
# publishes to PyPI, and creates a GitHub Release with the CHANGELOG notes.
#
# The docs build is NOT driven from there: Read the Docs has its own GitHub
# webhook on this repo, and the tag push triggers `stable` directly.
#
# Options:
#   --skip-docs-check     Push and stop; do not wait for Read the Docs.
# Environment:
#   DOCS_TIMEOUT   seconds to wait for the docs (default 600)
#   DOCS_INTERVAL  seconds between polls (default 15)

set -euo pipefail

SKIP_DOCS_CHECK=0
ARGS=()
for arg in "$@"; do
    case "$arg" in
        --skip-docs-check) SKIP_DOCS_CHECK=1 ;;
        -*) echo "ERROR: unknown option '$arg'"; exit 1 ;;
        *)  ARGS+=("$arg") ;;
    esac
done
set -- "${ARGS[@]+"${ARGS[@]}"}"

VERSION="${1:?Usage: scripts/release.sh <version> [--skip-docs-check]  (e.g. 1.5.3)}"
TODAY="$(date +%Y-%m-%d)"

DOCS_SLUG="pidibble"
DOCS_URL="https://${DOCS_SLUG}.readthedocs.io/en/stable/"
DOCS_API="https://readthedocs.org/api/v3/projects/${DOCS_SLUG}/versions/stable/"
DOCS_TIMEOUT="${DOCS_TIMEOUT:-600}"
DOCS_INTERVAL="${DOCS_INTERVAL:-15}"

# ── Preconditions ─────────────────────────────────────────────────────────────

if ! git diff --quiet || ! git diff --cached --quiet; then
    echo "ERROR: working tree has uncommitted changes — commit or stash them first"
    exit 1
fi

BRANCH="$(git branch --show-current)"
if [ "$BRANCH" != "main" ]; then
    echo "ERROR: must be on main branch (currently on '$BRANCH')"
    exit 1
fi

if ! grep -q "^## \[Unreleased\]" CHANGELOG.md; then
    echo "ERROR: no '## [Unreleased]' section found in CHANGELOG.md"
    exit 1
fi

if git rev-parse "v$VERSION" >/dev/null 2>&1; then
    echo "ERROR: tag v$VERSION already exists locally"
    exit 1
fi

if git ls-remote --tags origin "refs/tags/v$VERSION" | grep -q .; then
    echo "ERROR: tag v$VERSION already exists on origin"
    exit 1
fi

# ── CHANGELOG rotation ────────────────────────────────────────────────────────

echo "Rotating CHANGELOG.md: [Unreleased] -> [$VERSION] - $TODAY"
sed -i "s/^## \[Unreleased\]/## [$VERSION] - $TODAY/" CHANGELOG.md

# Insert a fresh [Unreleased] section before the new release
sed -i "s/^## \[$VERSION\] - $TODAY/## [Unreleased]\n\n## [$VERSION] - $TODAY/" CHANGELOG.md

# ── Version bump ──────────────────────────────────────────────────────────────

echo "Bumping pyproject.toml version to $VERSION"
sed -i "s/^version = \".*\"/version = \"$VERSION\"/" pyproject.toml

ACTUAL="$(grep '^version = ' pyproject.toml | sed 's/version = "\(.*\)"/\1/')"
if [ "$ACTUAL" != "$VERSION" ]; then
    echo "ERROR: version in pyproject.toml is '$ACTUAL' after sed — check the file"
    git checkout pyproject.toml CHANGELOG.md
    exit 1
fi

# ── Commit, tag, push ─────────────────────────────────────────────────────────

git add pyproject.toml CHANGELOG.md
git commit -m "Release v$VERSION"
git tag "v$VERSION"

echo "Pushing commit and tag v$VERSION to origin..."
git push origin main
git push origin "v$VERSION"

echo ""
echo "Pushed. The release.yaml workflow will now build and publish v$VERSION."

# ── Docs assertion ────────────────────────────────────────────────────────────
#
# The docs are the one release channel with nothing behind it. PyPI and the
# GitHub Release either happen or turn release.yaml red. The docs are built by
# Read the Docs' own webhook, outside CI, and RTD decides what `stable` serves
# by sorting tags -- so a single malformed tag pins `stable` to an old release
# permanently and nothing reports it. ycleptic served 1.3 docs against a
# released 2.5.0 for five months that way; sandlerchemeq was in that state as
# of 2026-12-29. Both were found by a person happening to look.
#
# IMPORTANT: by the time this runs, the tag is pushed and the release has
# already published. A failure here means the DOCS did not follow -- it never
# means the release failed, and re-running this script will not fix it.

# The page title is the end-to-end truth: what a reader actually sees. conf.py
# sets `release` from installed metadata and .readthedocs.yaml installs the
# checkout, so a correct build shows the released version.
docs_page_title() {
    curl -fsSL --max-time 20 "$DOCS_URL" 2>/dev/null \
        | grep -oiE '<title>[^<]*</title>' | head -1 | sed 's/<[^>]*>//g' || true
}

# Which tag RTD believes `stable` is. Independent of whether the build landed,
# so it separates "pinned to the wrong tag" from "right tag, bad page".
docs_stable_ref() {
    curl -fsS --max-time 20 "$DOCS_API" 2>/dev/null \
        | grep -oE '"ref"[[:space:]]*:[[:space:]]*"[^"]*"' | head -1 \
        | sed 's/.*"\([^"]*\)"$/\1/' || true
}

if [ "$SKIP_DOCS_CHECK" -eq 1 ]; then
    echo ""
    echo "Skipping the docs check (--skip-docs-check)."
    echo "Verify by hand that $DOCS_URL serves $VERSION."
    exit 0
fi

if ! command -v curl >/dev/null 2>&1; then
    echo ""
    echo "WARNING: curl not found, so the docs could not be checked."
    echo "Verify by hand that $DOCS_URL serves $VERSION."
    exit 0
fi

echo ""
echo "Waiting for Read the Docs to publish stable at $VERSION"
echo "  (up to ${DOCS_TIMEOUT}s; Ctrl-C is safe, the release is already out)"

DEADLINE=$(( $(date +%s) + DOCS_TIMEOUT ))
TITLE=""
while [ "$(date +%s)" -lt "$DEADLINE" ]; do
    TITLE="$(docs_page_title)"
    case "$TITLE" in
        *"$VERSION"*)
            echo ""
            echo "OK: $DOCS_URL serves \"$TITLE\""
            exit 0
            ;;
    esac
    printf '.'
    sleep "$DOCS_INTERVAL"
done

# ── Timed out: say which failure this is ──────────────────────────────────────

REF="$(docs_stable_ref)"
echo ""
echo ""
echo "============================================================"
echo "THE RELEASE PUBLISHED. THE DOCS DID NOT FOLLOW."
echo "============================================================"
echo "v$VERSION is tagged and pushed; PyPI and the GitHub Release"
echo "are handled by release.yaml and are not affected by this."
echo ""
echo "  expected version : $VERSION"
echo "  page title       : ${TITLE:-<could not read $DOCS_URL>}"
echo "  RTD stable ref   : ${REF:-<could not read the RTD API>}"
echo ""
if [ -n "$REF" ] && [ "$REF" != "v$VERSION" ]; then
    echo "RTD has stable pinned to '$REF', not 'v$VERSION'. That is the"
    echo "malformed-tag failure: RTD picks stable by sorting tags, so a tag"
    echo "like 'v140' parses as 140.0.0 and outranks every real release."
    echo ""
    echo "  Check:  curl -s $DOCS_API"
    echo "  Then:   inspect the tag list for one that sorts above $VERSION."
    echo ""
    echo "Before deleting any such tag, run 'gh release list' first -- a junk"
    echo "tag can still carry a published release with real artifacts, and"
    echo "this repo publishes on 'tags: v*', so re-pushing one is not a clean"
    echo "undo."
elif [ -n "$REF" ]; then
    echo "RTD has stable on the right tag ('$REF'), so this is not the"
    echo "malformed-tag case. Likely the build is slow, failed, or the page"
    echo "no longer prints the full version in its title (conf.py sets"
    echo "\`release\` from installed metadata; a switch to \`version\` would"
    echo "show $(echo "$VERSION" | cut -d. -f1-2) and trip this check falsely)."
    echo ""
    echo "  Builds: https://readthedocs.org/projects/$DOCS_SLUG/builds/"
else
    echo "Neither the docs page nor the RTD API could be read. This may be a"
    echo "network problem at your end rather than a docs problem."
fi
echo ""
echo "Re-running this script will NOT help: the tag already exists."
exit 3
