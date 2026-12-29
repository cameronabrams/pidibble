# Changelog

All notable changes to this project are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added
- `scripts/release.sh` now asserts the docs leg of a release. After pushing
  the tag it polls `pidibble.readthedocs.io/en/stable/` until the page title
  shows the version just released, and exits 3 with a diagnosis if it does
  not. The docs were the one release channel with nothing behind them: PyPI
  and the GitHub Release turn the workflow red when they fail, but Read the
  Docs builds from its own webhook, outside CI, and picks what `stable`
  serves by sorting tags — so one malformed tag pins `stable` to an old
  release silently. A sibling project served docs two major versions behind
  for five months before anyone noticed. The check distinguishes a wrong
  `stable` pin from a slow or failed build, and says plainly that the release
  itself already published. `--skip-docs-check` opts out; `DOCS_TIMEOUT` and
  `DOCS_INTERVAL` tune the wait.

### Changed
- The release workflow no longer asks the reusable workflow to trigger a Read
  the Docs build. That step required an `RTD_SECRET` this project does not
  have, and because its `curl` lacked `--fail` it reported success on the
  resulting 401 — a docs trigger that had never worked and could not be seen
  to have failed. Read the Docs builds this repo from its own GitHub webhook,
  which is what has been building the docs all along.

## [1.12.2] - 2026-10-03

### Changed
- The documentation now says what conformance means on each path: the legacy
  PDB parse covers all of the final v3.3 record set, while PDBx/mmCIF files are
  read by the wwPDB's own `py-mmcif` against the PDBx/mmCIF Exchange Dictionary
  (V5), of whose categories pidibble interprets 18 — a conformant consumer of
  the format, not a general mmCIF reader. Cites the dictionary and Westbrook et
  al. 2022 (doi:10.1016/j.jmb.2022.167599).

### Added
- Artwork in the documentation: a banner on the landing page, the medallion
  icon as the sidebar logo, and a favicon. The favicon is a crop of the
  medallion — the scribe's masked head — because the whole scene is
  unreadable at 16 px.

### Fixed
- `FieldFormatter.format` now writes the `*****` overflow marker for an
  `HxInteger` too wide for its field, instead of clipping the hex digits to a
  well-formed serial naming a different atom — the same rule `_emit_serial`
  follows. Latent today, since `_render_line` routes every `HxInteger` through
  `_emit_serial`; it would bite if a composite or list field ever carried one.
  Reported by pestifer-sweep.

## [1.12.1] - 2026-09-20

### Fixed
- Atom serials written as `*****` no longer raise `ValueError`. Past
  0xFFFFF (1,048,575) a 5-column serial field cannot hold a number, and VMD
  writes `*****` instead. `AtomSerialParser` tested for that marker *after* its
  hex branch, but hex trips at serial 100000 — long before the first marker can
  appear — so the guard was unreachable on any real file, and every structure
  over 1,048,575 atoms failed to re-read. The marker is now tested first and
  parses as 0.
- Writing a serial too wide for its field now emits the same `*****` marker
  instead of the truncated hex digits, which re-parsed silently as a different,
  well-formed serial.

## [1.12.0] - 2026-09-13

### Changed
- **`mmcif` is now an optional dependency.** Install `pidibble[mmcif]` to read
  PDBx/mmCIF files; PDB parsing, PDB writing and citations no longer need it.
  `mmcif` is a compiled package that conda-forge does not carry, and requiring
  it kept pidibble itself off conda-forge. It is now imported only on the mmCIF
  path, and `PDBParser(..., input_format='mmCIF').parse()` without it raises an
  `ImportError` naming the fix *before* fetching anything.
  **If you read mmCIF and install with plain `pip install pidibble`, change
  that to `pidibble[mmcif]`.**

### Fixed
- The Read the Docs build now installs the commit being built instead of
  pulling `pidibble` from PyPI. A tag push starts the docs build and the PyPI
  publish at the same moment, and the docs build could win, so release docs
  were labeled with -- and could document the API of -- the previous release
  (1.11.1's docs were titled "1.11.0").

## [1.11.1] - 2026-09-12

### Fixed
- `requires-python` now declares `>=3.10`, which is what the package has
  actually required since it began using PEP 604 unions (`str | Path`) in
  runtime-evaluated signatures. The old `>=3.7` let `pip` install pidibble on
  interpreters where it cannot import, and made dependency resolution
  unsatisfiable for tools that resolve across the whole declared range (no
  `numpy>=1.24` supports 3.7-3.9). CI has tested 3.10-3.12 throughout.

## [1.11.0] - 2026-08-18

### Added
- `JRNL` is now serialized when the input was mmCIF, instead of being dropped.
  The writer re-emits `JRNL`/`REMARK` verbatim from the source `.pdb` lines,
  and an mmCIF parse has none — so a CIF-to-PDB conversion silently lost the
  entry's own paper, even though 1.10.0 puts it in `parsed` as `JRNL.*`
  sub-records. `PDBWriter.emit_subrecord()` renders those: the card in cols
  1-6, the sub-record name in cols 13-16, and the sub-record's own field spec
  from col 17 on, wrapped across numbered continuation lines where it declares
  a `continues` field. A `.pdb` source keeps the byte-exact passthrough; this
  is the mmCIF fallback only.
  Across 35 entries the rebuilt block is byte-identical to the entry's own
  `.pdb` file for 27. The other 8 differ in exactly one character: mmCIF
  records an ISSN without saying whether it is the print or the electronic
  one, so `REFN` comes back `ISSN` where the `.pdb` says `ESSN`. That
  distinction is absent from the source data and cannot be recovered.
- A `sep` writer hint for list-valued fields, for a separator the type default
  does not fit: `JRNL`'s author list is comma-separated with no space, unlike
  `COMPND`'s. A field carrying the hint also gets the PDB's wrapping
  convention, where the separator stays at the end of the line it ends rather
  than leading the next one.

### Fixed
- A token wider than its own column was clipped and its tail silently lost.
  Long journal names now break after a comma, as the PDB does — 4INS emits
  `PHILOS.TRANS.R.SOC.LONDON,` / `SER.B` across a `REF 2` continuation instead
  of truncating to `PHILOS.TRANS.R.SOC.LONDON,SE`.

- Assembling a whole PDB document from an mmCIF parse raised
  `ValueError: invalid literal for int() with base 10: 'disulf1'` for any entry
  with disulfides — so most real structures. The mmCIF mapping put
  `struct_conn.id`, an arbitrary label, into `SSBOND.serNum`, which the PDB
  spec declares `Integer`; the value was wrong from the moment it was parsed
  and only surfaced on write. mmCIF has no counterpart to the PDB's 1..N
  disulfide serial, so it is now generated, via a new `enumerate` directive in
  the mmCIF mapspec. A survey of every numeric PDB field across 20 entries
  found this was the only place a non-numeric mmCIF value reached one.
- Re-parsing an mmCIF-sourced document asserted in `parse_tokens`
  (`Invalid type <class 'EmptyField'> ... expecting a list of token-strings`).
  Two causes, both fixed: the writer emitted a bare `COMPND`/`SOURCE` card
  when there was no content to put in it, and the tokenizer aborted the whole
  parse on such a card rather than skipping it. A continuation record that
  renders as nothing but its card name is now omitted and logged — the test is
  the rendered line, not any one field, so a record with no continued content
  but real other fields (a `REVDAT` initial-release entry, whose `records`
  list is empty) is still written.

  Note that an mmCIF-sourced `COMPND`/`SOURCE` genuinely has nothing to write:
  that path carries the tokenized attributes (`molID`, `molName`, `chains`)
  rather than the raw `compound` SList the PDB format declares. Reconstructing
  the PDB spelling from them is a separate piece of work; for now the cards are
  absent from the output rather than present and malformed.

## [1.10.0] - 2026-08-18

### Added
- `PDBParser.citations()` returns the papers an entry credits as normalized
  `citation.Citation` dataclasses — title, authors, journal, volume, pages,
  year, DOI, PMID, ISSN/ISBN, publisher, editors, ORCIDs — with a `role` of
  `'primary'` (the paper describing the structure), `'related'` (earlier work
  the entry cites) or `'original_data'`. The same citations come back whether
  the entry was read as PDB or as mmCIF, so a caller crediting the science
  behind a model no longer has to know which format it read.
- `PDBParser.citation_ids()` returns just DOI and PMID as `citation.CitationId`
  objects, for callers that resolve the bibliographic detail themselves.
  Identifiers cannot be wrong the way a reconstructed reference string can.
- `citation.Citation.reference_string()` renders a single-line reference for a
  "please cite" report; `asdict()` gives a plain dict for callers that would
  rather not depend on the dataclass. `doi_url`/`pubmed_url` give resolvable
  links.
- Opt-in `citations(enrich=True)` queries the RCSB Data API — the records the
  RCSB entry page shows — and overlays properly-cased titles and journals, the
  last page, ORCIDs, and authors in their own capitalization, none of which the
  PDB format can carry. **Every other citation call is offline**: a failed
  request is logged and ignored, never raised.
- The mmCIF path reads the `citation` and `citation_author` categories, which
  it previously dropped entirely, and emits them as `JRNL.*` and
  `REMARK.1.REFERENCE<n>.*` records. Code reading `parsed` directly now sees
  the same citation records from either input format.
- `JRNL`/`REMARK 1` gained the `EDIT` sub-record (a book reference's editors),
  which the format spec previously had no slot for; it fell through to the
  base record and lost its field structure.

### Fixed
- `REMARK 1` blocks holding more than one reference collapsed into a single
  `REMARK.1.REFERENCE1` record: because the format separates `REFERENCE 1`,
  `REFERENCE 2`, ... with no blank line, embedded-record capture never left the
  first block, and continuation merging then concatenated every reference's
  authors into one list and every title into one string. Each reference is now
  its own `REMARK.1.REFERENCE<n>.*` group. 1CA2 went from 1 mangled reference
  to its actual 4; 1LYZ, from 1 to 12. `REMARK 0`'s `ORIGREF` embeds are fixed
  by the same change. A block now also ends at a blank line without abandoning
  the scan, so a later reference in the same remark is still found.
- Citations come back in a deterministic order — primary, then numbered
  references counting up. mmCIF does not oblige its `citation` rows to appear
  in id order (4HHB files them 1, 3, 4, 5, 6, 2, 7, 8) while `REMARK 1` always
  counts up, so the two paths disagreed on order for such entries.
- `-1`, which mmCIF and the RCSB API use for "this paper has no PubMed ID"
  (1MBN, for one), is no longer reported as a PMID, and no longer produces a
  `JRNL.PMID` record from an mmCIF source. A `.pdb` file simply carries no
  `JRNL PMID` line in that case, so the paths agree again.

Verified across 35 entries: PDB- and mmCIF-sourced citations now agree exactly
on roles, identifiers, years, volumes, pages and author lists. The one thing a
PDB-format source cannot reproduce is capitalization — it stores
`A.B.MCDERMOTT`, from which `McDermott, A.B.` is not recoverable — so read the
mmCIF or pass `enrich=True` where the exact rendering matters.

## [1.9.0] - 2026-07-31

### Changed
- Fields declared `Float`, `Integer`, or `HxInteger` that the source record
  leaves blank (or whose text cannot be coerced) now parse to
  `baseparsers.EmptyField` rather than a bare `''`. It is a `str` subclass equal
  to `''`, falsy, written back out as blanks, and accepted anywhere `''` was
  before — including `record.empty()`, JSON, and YAML — so existing
  `if field == '':` / `!= ''` checks are unaffected. What it refuses is
  impersonating a number: `float()`, `int()`, and the arithmetic operators raise
  `TypeError` naming the field and why it is empty. Previously a blank `Float`
  field silently evaluated `rec.length * 2` to `''` by string repetition, and
  `float(rec.length)` raised a `ValueError` identifying neither record nor
  field. Fields declared `String` are unchanged: there `''` is a legitimate
  value, not a missing one.
- The mmCIF path applies the same rule. mmCIF carries no per-attribute type, so
  a missing value (`.`, `?`, or an omitted attribute) previously came back as a
  bare `''` whatever the field was; the declared type is now taken from the PDB
  record spec, at both record and sub-record level (`residue.seqNum` and
  friends, typed from `custom_formats`). A record read from `.cif` and the same
  record read from `.pdb` now behave identically. `MMCIF_Parser` takes a new
  optional `custom_formats` argument to do it.
- The writer tests' 4ZMJ structure is now a committed fixture rather than a
  run-time RCSB download, so the unit suite runs offline on a clean checkout and
  the byte-for-byte round-trip assertions are pinned to a known release.

### Fixed
- `baseparsers.safe_float` now recognizes a padded or capitalized NaN sentinel
  (`'   nan'`, `'NaN'`) and not only the bare lowercase string. Float fields are
  right-justified in fixed-column PDB, so the guard previously almost never
  fired and `float('nan')` let a NaN propagate silently into coordinates,
  occupancies, and B-factors.

### Added
- Regression tests for two previously untested paths: the `safe_float` NaN
  sentinel (`tests/unit/test_baseparsers.py`) and the strict `> 99999` decimal-
  to-hex trip threshold in `hex.AtomSerialParser` (`tests/unit/test_hex.py`).
- An "Empty fields" section in the data-model guide documenting the convention
  above.

## [1.8.0] - 2026-07-22

### Added
- PDB *writing*: parsed structures can be serialized back to conformant
  fixed-column PDB. `PDBParser.write_PDB()` assembles a document in canonical
  section order, reconstructs the coordinate section (`ATOM` with interleaved
  `ANISOU` and chain-terminating `TER` cards, then `HETATM`), and regenerates
  the `MASTER`/`END` bookkeeping records from the emitted content. The
  record-level engine (`pidibble.pdbwrite.PDBWriter`) is the inverse of the
  parser, driven by the same field specs plus optional per-field writer hints
  (`{prec, just}`) carried as a third element in the YAML field definitions.
- Coverage spans all four writable record families: single-line records
  (types 1/3, plus `TER`), continuation records (type 2 — `TITLE`, `COMPND`,
  `SOURCE`, `KEYWDS`, `AUTHOR`, …), and determinant-group records (type 4 —
  `SEQRES`, `HETNAM`, `HETSYN`, `FORMUL`, `SITE`, and the multi-line `REVDAT`),
  re-wrapped/chunked across numbered continuation lines. `REMARK` and `JRNL`
  (type 6) are re-emitted verbatim from the source lines.
- A full `parse -> write -> re-parse` round-trip preserves every parsed record
  type and all field values on 4ZMJ (60 keys) and 4TVP (64 keys, incl. `SITE`);
  the regenerated `MASTER` matches the original entry's byte-for-byte, and the
  coordinate/`SEQRES`/`HETNAM`/`FORMUL`/`KEYWDS`/`TITLE` records re-serialize
  byte-exactly.
- Hexadecimal serial numbers for structures with more than 99999 atoms (e.g.
  large solvated systems): `HexSerialEncoder` is the exact inverse of the
  parser's `AtomSerialParser`, switching to hex once a serial passes 99999 and
  staying hex thereafter — including small `CONECT` back-references, which the
  parser reads as hex once tripped. Serials round-trip up to the 5-column
  hybrid-hex ceiling (`0xFFFFF` = 1 048 575 atoms).
- CHARMM read/write **dialect** (`PDBParser(dialect='charmm')`,
  `write_PDB(dialect='charmm')`), for coordinate PDBs that must stay
  column-congruent with a CHARMM/psfgen PSF. It widens `resName` to 6 columns
  for CHARMM/glycan names (e.g. `BGLCNA`, `ANE5AC`) and writes the authoritative
  `segID` column (73-76) that psfgen `coordpdb` depends on, while **pinning
  x/y/z at columns 31-54** regardless of resName width — designing out the
  wide-resName coordinate-column drift that scrambles fixed-column readers.
  Parser and writer share one column model (`charmm_formats`/`ResidueCharmm` in
  the YAML) so they are exact inverses; the default `'standard'` dialect remains
  strict wwPDB. A `parse -> write -> parse` round-trip on a glycan structure
  with a populated segID column is the identity for every coordinate field.

### Changed
- Field specs may now carry an optional third element with writer formatting
  hints; parsing ignores it (the byte-range unpacking is now width-tolerant), so
  the change is fully backward-compatible.

### Not yet supported
- Re-serialization of `REMARK`/`JRNL` from the parsed model (they are passed
  through from the source instead, so they are omitted when the input was
  mmCIF), and multi-model coordinate sections.

## [1.7.2] - 2026-07-21

### Added
- Continuous-integration workflow (`tests.yaml`) running the unit tests on
  Python 3.10–3.12 and the documentation doctests on every push and pull
  request. Previously tests ran only on tagged releases.
- README now documents PDBx/mmCIF parsing (with a worked example) and carries
  version, Python-versions, license, tests, docs, and downloads badges.

### Changed
- Documentation overhauled from a single quickstart page into a multi-page User
  Guide — loading structures, the parsed data model, working with records,
  biological assemblies and symmetry, PDBx/mmCIF, large structures, nonconformant
  files, and advanced/customization — plus a supported-record-types coverage
  table. Numerous example corrections; every doctest is now validated
  (`sphinx -b doctest`), with `NORMALIZE_WHITESPACE` enabled so pretty-printed
  output validates on content rather than incidental spacing. The docs landing
  page is retitled from "Welcome to Pidibble's documentation!" to "pidibble".

## [1.7.1] - 2026-07-15

### Added
- mmCIF `REMARK.350` (biological assembly) records now expose `header_label`, the raw label asym_id list, alongside the existing `header` (author chains, mapped via the chainmap). This preserves the full per-chain (label) detail — including glycan/ligand chains — that the deduplicated author-chain list collapses.

## [1.7.0] - 2026-07-14

### Added
- Substantially expanded PDBx/mmCIF parsing: coverage grew from 6 to 16 record types (reading 22 of a typical file's ~73 categories). New mmCIF-mapped records: `HEADER`, `TITLE`, `EXPDTA`, `KEYWDS`, `CRYST1`, `SEQRES`, `HELIX`, `SHEET` (complete — ranges, sense, numStrands, H-bond registration), and `COMPND`/`SOURCE` (as native per-entity records). Metal coordination (`metalc`) now folds into `LINK`. Every mapping is validated against the legacy PDB parse.
- mmCIF↔PDB correspondence test suite revived and extended (atoms, links, ssbonds, seqadv, missing residues, assembly, metadata, seqres, helix, sheet, entities, metal coordination).
- mmCIF coverage summary logged at parse time: how many of a file's categories pidibble reads, with the unmapped ones listed at DEBUG level.
- `docs/mmcif_coverage.md`: PDB vs PDBx/mmCIF coverage audit and roadmap.
- Reusable declarative mmCIF mapspec directives: `merge`, `join` (multi-key `match:` conditions with nested residue dicts), `groupby`/`collect`/`lengths`, `as_list`, `value_maps`, list-aware `allcaps`, and multi-value `signal_value`.

### Changed
- mmCIF `gen_dict` refactored onto the py-mmcif higher-level API (`selectIndices`, `getRowAttributeDict`) instead of positional `getValue` loops; verified byte-for-byte identical output on existing records.
- A mapped-but-absent mmCIF category now emits no records (previously produced a spurious empty `{'tables': {}}` record).

### Removed
- Dead `MMCIFDict` class and `resolve()` stub in `mmcif_parse.py`.

## [1.6.0] - 2026-07-14

### Added
- `NonconformanceRegistry`: PDB-format deviations (e.g. a `charge` column that cannot be coerced to its declared type, or a record exceeding 80 bytes) are now aggregated by *type* — keyed by `(record_key, field, kind)` — rather than logged per instance. At the end of a parse, `PDBParser` emits a single INFO summary line per type with a count and one exemplar, replacing what could be tens of thousands of repeated warnings. The registry is available programmatically as `PDBParser.nonconformances` (`.types()`, `len()`, `bool()`).

### Changed
- Per-instance field/record parse-error messages demoted from WARNING to DEBUG; the INFO type-summary is the default-visible output, with full per-instance detail available by setting the logger to DEBUG.

## [1.5.4] - 2026-07-14

### Fixed
- ATOM/HETATM/ANISOU `charge` field retyped from `Float` to `String`. The PDB charge column (79–80) is a formatted string (e.g. `1-`, `2+`), never a plain float, so every populated charge previously failed `float()` and emitted a spurious "Could not parse field charge" warning while discarding the value. Charges are now captured correctly (e.g. `1-`).
- Off-by-one in `StringParser.report_record_error()` highlight: the error display dropped the character at the field's first column and coloured a window shifted one column to the right of the offending field. The highlight now wraps exactly the columns given by the field's byte range.

## [1.5.3] - 2026-05-03

### Fixed
- `PDBParser(PDBcode=...)` legacy parameter silently swallowed by `**kwargs`; restored via explicit mapping to `source_id`/`source_db='rcsb'`
- Eight bare `except:` clauses narrowed to specific exception types throughout
- Bitwise `&=` used as logical AND in `BaseRecord.empty()` replaced with `all()`
- `str2int_sig` raised `IndexError` on empty-string input; added guard before index access
- `!= None` / `== None` comparisons replaced with `is not None` / `is None` throughout
- `type(x) == T` identity comparisons replaced with `isinstance(x, T)` throughout
- `elif type(p) == list:` in `parse_tokens()` was unreachable; corrected to `isinstance(p, PDBRecordList)`
- Mutable default arguments `hold={}` and `hold=[]` in `gather_token` and `header_check` replaced with `None`

### Changed
- Global hex-tripped flag in `hex.py` replaced with `AtomSerialParser` callable class; each `PDBParser` instance owns its own state, eliminating thread-safety hazard and cross-parse contamination
- `mappers` default argument changed from a mutable dict literal to `None`; default built inside `__init__`
- Resource YAML files now loaded via `importlib.resources.files()` instead of `os.path.dirname(resources.__file__)`, ensuring correct behavior inside wheels and zip archives
- `resources/__init__.py` removed; `resources/` is now a plain data directory, not a sub-package
- `MANIFEST.in` removed; hatchling auto-discovers package data from git-tracked files
- PEP 8 spacing applied throughout all source files
- `parse_embedded()` refactored: `triggered`/`capturing` boolean pair replaced with explicit `_EmbedState` enum (`SEARCHING`, `PRE_CAPTURE`, `CAPTURING`); setup phase extracted into `_setup_embed_context()`

### Added
- `CHANGELOG.md` with full release history
- `scripts/release.sh` for automated version rotation, tagging, and push
- `[test]` optional dependency group in `pyproject.toml`

---

## [1.5.2] - 2025-09-16

### Added
- Capability to download structures from OPM and split DUM residues into a separate PDB file

## [1.5.1] - 2025-09-15

### Fixed
- Minor fixes following 1.5.0

## [1.5.0] - 2025-09-15

### Added
- Initial OPM support

## [1.4.2] - 2025-08-11

### Changed
- Updated AlphaFold interface to current API

## [1.4.1] - 2025-08-07

### Fixed
- Parsing bug in `PDBRecordList`

## [1.4.0] - 2025-07-29

### Added
- `PDBRecordList` and `PDBRecordDict` classes

## [1.3.3] - 2025-07-29

### Fixed
- Bugs where missing records were incorrectly assumed present during mmCIF parsing

## [1.3.2] - 2025-07-25

### Added
- `filepath` parameter in `PDBParser()` for transparent reading of local files

## [1.3.1] - 2025-07-25

### Fixed
- Minor fixes following 1.3.0

## [1.3.0] - 2025-07-16

### Changed
- Streamlined class attribute usage throughout
- Full API documentation published

## [1.2.3] - 2025-03-06

### Fixed
- Negative residue sequence numbers now parsed correctly

## [1.2.2] - 2025-03-04

### Fixed
- Minor fixes following 1.2.1

## [1.2.1] - 2024-10-01

### Fixed
- Hexadecimal serial number parsing issues (again)

## [1.2.0] - 2024-09-08

### Fixed
- Hexadecimal serial number parsing issues

## [1.1.9] - 2024-08-08

### Fixed
- `nan` values and `*` filler characters in numeric fields now handled gracefully

## [1.1.8] - 2024-07-15

### Added
- Unstructured REMARK records (e.g. from PACKMOL output) parsed as `REMARK.-1`

## [1.1.6] - 2024-07-11

### Fixed
- Hexadecimal atom serial detection when no `a-f` characters are present, based on value exceeding 99999

## [1.1.5] - 2024-07-11

### Fixed
- Hex-or-integer detection now restricted to atom serial number fields only

## [1.1.4] - 2024-07-11

### Added
- Hexadecimal atom serial number support for files with more than 99999 atoms

## [1.1.3] - 2024-03-21

### Added
- Ability to group records into models for multi-model PDB entries

## [1.1.2] - 2024-02-28

### Added
- Ability to fetch structures from the AlphaFold database

## [1.1.1] - 2023-09-19

### Added
- Version detection via `importlib.metadata`

## [1.0.9.1] - 2023-08-28

### Added
- Limited mmCIF parsing: `ATOM`, `HETATM`, `SSBOND`, `LINK`, `SEQADV`, `REMARK 350`, and `REMARK 465` records

## [1.0.8] - 2023-08-23

### Fixed
- Variations in how symmetry operation matrices are represented in PDB files

## [1.0.7.7] - 2023-08-22

### Changed
- Cleaned up logging throughout

## [1.0.7.6] - 2023-08-22

### Fixed
- Leading whitespace in `resName` field of `Residue10` record sometimes ignored

## [1.0.7.5] - 2023-08-18

### Added
- Support for four-letter residue names

## [1.0.7.4] - 2023-08-04

### Added
- Logging functionality

## [1.0.7.3] - 2023-08-03

### Changed
- Improved parsing of BIOMT transforms

## [1.0.7.2] - 2023-08-03

### Added
- Documentation stub on ReadTheDocs

## [1.0.7.1] - 2023-08-03

### Added
- Support for split BIOMT tables and REMARK 280, 375, 650, and 700

## [1.0.7] - 2023-08-01

### Added
- Pretty-print support for parsed records

## [1.0] - 2023-07-01

### Added
- Initial release
