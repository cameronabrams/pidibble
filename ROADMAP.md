# pidibble roadmap

Where an idea about this code waits before anyone acts on it. This is the
**only** place such items live: the fleet-level roadmap
(`~/.config/fleet/ROADMAP.md`) indexes this file, it never copies from it.

Nothing here is a commitment or a schedule. An item earns a place by being a
real, stated gap — not by being imaginable. Items move out by being done (note
the release) or by being dropped (say why).

Created 2026-10-04, at release 1.12.2.

## Open

### mmCIF coverage

- **`hydrog` and `saltbr` are dropped from `struct_conn`.** LINK folds in
  `covale`, `disulf` and `metalc` (2026-07-14); these two still fall on the
  floor. Unclear whether PDB LINK is the right target for either — decide that
  before mapping. Source: `docs/mmcif_coverage.md` item 6.
- **Evaluate `mmcif.api.DictionaryApi`** for type-correct coercion and for
  generating the format map rather than hand-maintaining it. Source:
  `docs/mmcif_coverage.md` item 11, already filed there as "later".

### Release

- **Nothing checks that the published docs match the release.** The docs leg
  is the one release channel with no assertion behind it: PyPI and the GitHub
  Release either happen or turn the job red, while the docs are built by Read
  the Docs' own webhook, outside CI, where a failure is silent. RTD picks what
  `stable` serves by sorting tags, so a single malformed tag pins `stable` to
  an old release permanently and nothing reports it.

  Not hypothetical, and not a worry borrowed from elsewhere: ycleptic served
  1.3 docs against a released 2.5.0 for five months (fixed 2026-12-29), and
  sandlerchemeq is in that state now. pidibble is correct today — `stable`
  serves 1.12.2 — but only because its tags happen to sort cleanly.

  What would close it: a post-release check that `pidibble.readthedocs.io/en/
  stable/` serves the version just released. Shape not decided — a step in
  `release.sh` after the push, a separate workflow, or a manual line in the
  release checklist. Scope note: the useful version of this is fleet-wide, and
  that item belongs in `~/.config/fleet/ROADMAP.md`, not here; this entry is
  pidibble's own copy of the gap. Source: cross-repo sweep 2026-12-29,
  `~/.local/state/fleet/drops/rtd-uniformity-sweep-20261229.md`.

### Writer

- **`REMARK` and `COMPND`/`SOURCE` cannot be written from an mmCIF parse** —
  the parse does not retain what those records need. Closing this means
  deciding what the mmCIF path should retain, not patching the writer. Source:
  `CLAUDE.md`, round-trip contract.

## Done

*(nothing yet — items land here with the release that carried them)*

## Dropped

*(nothing yet — items land here with the reason)*
