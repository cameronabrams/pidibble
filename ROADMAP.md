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

### Writer

- **`REMARK` and `COMPND`/`SOURCE` cannot be written from an mmCIF parse** —
  the parse does not retain what those records need. Closing this means
  deciding what the mmCIF path should retain, not patching the writer. Source:
  `CLAUDE.md`, round-trip contract.

## Done

- **Nothing checks that the published docs match the release.** Closed by
  `78ab319` (2026-12-29), unreleased at time of writing. `release.sh` now
  polls `pidibble.readthedocs.io/en/stable/` after the tag push until the page
  title shows the released version, exits 3 with a diagnosis if it does not,
  and distinguishes a wrong `stable` pin from a slow or failed build. Filed
  and closed the same day; it is here rather than silently dropped because the
  roadmap should show what the entry turned into. The fleet-wide version of
  this item is coord's, indexed from `~/.config/fleet/ROADMAP.md`.

## Dropped

*(nothing yet — items land here with the reason)*
