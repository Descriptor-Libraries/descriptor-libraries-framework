# Changelog

Major changes in each release of the Descriptor Libraries framework: the shared
backend and frontend images that every library runs.

Versions are `vMAJOR.MINOR.PATCH`: `PATCH` for a fix, `MINOR` for a new feature
that libraries get without changing anything or can turn on, `MAJOR` for a
change that needs every library to change its database, its `names.json` or
its Compose file. Releases up to `v2026.12.2` were named `vYEAR.MONTH.PATCH`
and keep those names below.

## v1.2.0 (2026-12-23)

Also tagged `v2026.12.2`, on the same commit. The images built from it are
named `v2026.12.2` and report that name at `/version`.

### Added

- Predicted reactivity ratios of molecule pairs, an optional feature for a
  library whose database has the table `reactivity_ratio (m1, m2, ln_r)`. It
  is shown when the library's `names.json` lists `"reactivity_ratio"` under
  `features` and the backend reports the table; other libraries do not change.
  - Home page: a switch "Compare a pair: predicted reactivity ratios". With it
    on, two clicks on the plot, or two names, pick the monomers M1 and M2, and
    a panel shows both structures with `predicted_r1`, `predicted_r2` and
    their natural logarithms.
  - Molecule page: a sortable table of the molecule (M1) with every partner
    (M2), with a name filter and a CSV download.
  - API: `GET /reactivity/molecule/{id}`, `GET /reactivity/pair?m1=&m2=`,
    `GET /reactivity/export/{id}`, and `GET /features`, which lists the
    optional features the library has data for.
  - A library can show its own note under the values with `reactivity_note`
    in `names.json`.

### Changed

- Frontend: the unused packages `react-scripts` and `serve` are removed, and
  `immutable` and `minimatch` are pinned to patched versions.

## v2026.12.1 (2026-12-02)

Replaces v2026.12.0, which was never deployed to production.

### Fixed

- `GET /conformers/data/{id}` and `GET /conformers/others_id/{id}` answered 500
  for every ID on a library whose `conformer` is a view (the combined amines
  library). The type of an ID column is now read in a way that works for views
  as well as tables. Found on staging.

## v2026.12.0 (2026-12-02)

### Fixed

- API: `GET /molecules/{id}` and `GET /conformers/data/{id}` answer 404 for an
  ID that does not exist, including one that cannot be an ID of the library
  (text where the IDs are integers). They used to answer 500.
- API: `GET /conformers/others_id/{id}` answered 500 for every ID. It returns
  the IDs of all conformers of the same molecule, and 404 for a conformer that
  does not exist.
- API: `GET /molecules/umap` answered 500 on every library, because it read
  columns that only the first phosphine database had. It now finds molecules
  with DFT or xTB data through the data tables.
- API: asking for a data type the library has no table for (for example ML
  data on a library with DFT data only) answers 404 on the data and export
  endpoints. It used to answer 500.
- API: conformer export wrote SDF whatever format was asked for. `.pdb` now
  gives a PDB file and `.mol` a single MOL file; `.sdf` and `.xyz` are
  unchanged.

## v2026.11.2 (2026-11-24)

### Fixed

- Molecule page: on a library without UMAP coordinates, choosing UMAP in the
  neighbors dropdown blanked the page. The UMAP option is now shown only when
  the library has UMAP neighbors.
- API: the neighbors endpoint returns an empty list when no molecule has
  coordinates of the requested type. It used to answer 500.

## v2026.11.1 (2026-11-16)

Replaces v2026.11.0, which was never deployed to production.

### Fixed

- RDKit pinned to 2024.03.5. The SMILES API matches RDKit's canonical SMILES
  against the `canonical_smiles` column stored in each library database. With
  RDKit 2025.03, tin and iron compounds could not be found by SMILES and were
  silently left out of batch exports. Upgrading RDKit later needs
  `canonical_smiles` recomputed in every library database at the same time.
- OpenBabel pinned to 3.1.1. Version 3.2 writes some ring bonds and valences
  differently in SDF conformer exports.
- The identifiers endpoint answered 500 on a library that stores PubChem IDs
  as text like `413605.0`. They are now read as numbers.

## v2026.11.0 (2026-11-13)

First shared release: one backend image and one frontend image for every
library.

### Added

- API: query a molecule by SMILES, and SMILES in batch downloads.
- API: `/version` endpoint reporting the version, git SHA and build date.
- Frontend: the footer shows the frontend and backend versions.
- Frontend: neighbor search components can be set per library with
  `neighbor_components` in `names.json`.
- Backend API tests, run with one Docker Compose command and by GitHub Actions
  on pushes and pull requests to `main`.

### Changed

- Neighbor search chooses its default components per library: the first three
  PCA components, or the first two if the library has only two.
- Backend dependencies are locked, and the backend starts in production mode.
- The frontend base image is pinned and installs from the lock file.
- Both images take `VERSION`, `GIT_SHA` and `BUILD_DATE` build arguments.
