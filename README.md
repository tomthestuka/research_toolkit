# research_toolkit -- an ai-controlled toolkit repo.

Orientation and conventions for coding agents: see [CLAUDE.md](CLAUDE.md). Each package's
`README.md` is its briefing.

## Packages

- [`xspec_utils/`](xspec_utils/README.md) — joint spectro-polarimetric analysis tools
  (IXPE/NICER/NuSTAR) on HEASoft/XSPEC, and NICER's reduction, each step stored: `nicer_l2`, the
  level-2 reduction of an archive download (`nicerl2`), then `nicer_spect`, the spectral products with
  the SCORPEON background model (`nicerl3-spect`) made from it. *(LLM toolkit)*
- [`heasarc_utils/`](heasarc_utils/README.md) — acquire: download archive data for an ObsID
  and store it as a product in the data store. It resolves the ObsID through `astroquery.heasarc`
  and streams, file by file, only what each mission's analysis reads: IXPE `event_l2/`, `auxil/`, a
  README, the `hk/` attitude and orbit files; NICER what `nicerl2` reads, `xti/event_uf/`, `xti/hk/`,
  `auxil/` (never the archive's own reduction, which HEASARC does not redo for old data); NuSTAR `event_cl/`, `auxil/`, the `hk/` FPM and OBEB housekeeping. *(LLM toolkit)*
- [`catalog_utils/`](catalog_utils/README.md) — `data_catalog`: the products the data store holds,
  each with its record, read-only. *(LLM toolkit)*
- [`storelib/`](storelib/README.md) — the tools' one door to the data store: read a record's version,
  stage records locally, store a product once per recipe. *(support package; not an LLM tool)*

## Argument kinds

Every `args_schema` property in a `TOOL_MANIFEST` declares a `kind`, which `auto_research`'s input
validator enforces before a call runs:

- `data`: a scientific artifact another tool returned, passed by reference to that result;
- `parameter`: a number that changes the science, passed by reference or typed with its reason;
  an optional one declares its `default`, which the runtime passes and records;
- `path`: a file or folder path;
- `setting`: text, a flag, an option, an identifier or an operational number (a timeout, an
  iteration count);
- `output`: where the tool writes what it produces. It names a `shape` (`folder`, `file` or
  `prefix`) and, for a file or prefix, may name a `default` file name; the runtime places it in
  the call's own folder;
- `record`: an object in the data store, `{"store", "bucket", "key", "version_id"}` (or a list of
  them), as the data catalog lists it; the runtime pins a record given without its `version_id` to
  the current version and records the version read.

## Return roles and declared defaults

Every `TOOL_MANIFEST` entry declares `returns`: the role of each value it returns, so `auto_research`
can show every cited value in its box (measured, chosen, fixed). Keys are JSON pointers into the
returned value (a segment `*` matches any key or index; a pattern covers everything under it; the
deepest match wins); roles are `"measured"` (computed from data), `"constant"` (a value of the code)
or `{"role": "echo", "of": <argument or list of arguments>}` (a copy of arguments, or computed from them
alone). Two keys name the text outputs: `$stdout` (the printed text) and `$products` (the declared
products' text, for a tool with an `output` argument), each `"measured"` when the numbers it states are
results or `"log"` otherwise (a number quoted from a log is refused as evidence). A listing tool
declares `"returns": "navigation"` (`data_catalog`): where to look, never a value to rest on.

A code value that shapes a result is an argument with a declared `default` equal to the function's own
signature default, so a call that leaves it out records the value it ran with (`load_data`'s energy
ranges, `fit_tbfeo_hss`'s `start`).

A tool entry that stores products also declares `writes` (the stores it writes, e.g. `["db"]`) and
`algorithm_version` (text bumped whenever what it stores changes). A manifest with a property lacking
a kind, or a writer without its version, is refused at launch and at the authoring gate.

## What a tool writes

Every file a tool writes is one of three kinds:

- **a science artifact** (anything that depends on a `parameter` or on a setting outside the
  mission team's defaults): written under an `output` argument and returned under `products`
  (`{"path", "caption"}`) or, for a PNG, `figures`; the runtime receipts exactly what is returned;
- **a store product** (raw archive data and the mission team's standard reductions with their
  recommended settings): stored in the data store through `storelib.produce`, once per recipe, by a
  tool whose manifest declares `writes`; its record is returned;
- **scratch** (a program's own bookkeeping, temporary files of a reduction): in the call's working
  folder, recorded and checked by nothing.

The authoring gate checks artifacts and store products on what the tests call.

## The data store

Observation data and the products made from it live in a data store (named by `TOOLKIT_STORE`, `db` in the default configuration): bytes behind
the S3 interface, and a catalog of what was made from what. A tool reaches it only through
`storelib`, with the keys its process is given. Every object is named by a record
`{"store", "bucket", "key", "version_id"}`; a product's files sit at
`<bucket>/<kind>/<subject>/<short hash>/`, beside a `recipe.json` listing them, and its record is the
one of that `recipe.json`. In this toolkit:

- **bucket** = the mission, as HEASARC names it: `ixpe`, `nicer`, `nustar`;
- **subject** = the ObsID, in the mission's native format (`01002901`, `4690010101`, `30702017002`);
- **kind** = what the product is: `raw` (an archive download, laid out as HEASARC's ObsID folder:
  `event_l2/...`, `xti/event_uf/...`, `event_cl/...`), `pha` (IXPE Stokes I/Q/U spectra), `l2` (NICER's
  level-2 reduction of a download by `nicerl2`: the cleaned events `xti/event_cl/ni<obsid>_0mpu7_cl.evt`
  and the revised filter file `auxil/ni<obsid>.mkf`), `spect` (NICER spectral products, made from an `l2`
  product, with the SCORPEON background model, laid out as `nicerl3-spect` writes them
  below the ObsID folder: `xti/event_cl/ni<obsid>mpu7_sr.pha`, ...);
- **short hash** = the first digits of the product's recipe hash (tool, `algorithm_version`,
  settings and the records it read): the same recipe is made once, and a new one has its own folder.

Every store read and write goes through `storelib` by record and is declared in the tool's manifest
entry (`writes`, `reads`, or a `record` argument). The toolkit names the stores it is used on
(`storelib/tool_config.yaml`, `stores: [db]`), and `storelib` refuses a record naming another store than
the one the process's keys reach (`TOOLKIT_STORE`) or a store the toolkit does not name. Only `acquire`
(fetch raw data, or reuse the stored copy) and `data_catalog` (a listing) turn an identifier (an ObsID,
a source name, a date) into a record; every other tool takes records (it calls no door's function and
stores products only from input records).
`storelib/tests/test_toolkit_store_access.py` checks the declarations and these doors against the code. `catalog_utils.data_catalog` lists the products with their records; `heasarc_utils.acquire` stores a
download; `xspec_utils.load_data` takes the records of the products it loads.

## Software environments

A package names the environment its tools run in, in its `tool_config.yaml` (`env: <id>`); the
definition lives at `envs/<id>/` (`env.yaml`, `env.lock`, optional `env.pip`, `activate.sh`,
`boot.py`), and `auto_research` builds it as `ar-<id>`. `envs/xspec/` serves `xspec_utils`.
`envs/analysis/` is the toolkit's default environment (`auto_research`'s `default_env`): a derived
definition on the human `astropy` prefix with HEASoft and CALDB, where a unit's own REPL and shell
run. Its `env.yaml` `probe` is the launch smoke test. `envs/archive/` serves `heasarc_utils` and
`catalog_utils`: astroquery, astropy and the store's clients (boto3 with awscrt, s3fs, psycopg).

## Tests

`conftest.py` defines the test classes: unmarked tests are fast and deterministic; `slow` ones take
minutes (`pytest -m "not slow"` skips them); `live` ones reach the network and run only with
`--live` or `TOOLKIT_LIVE=1`; `data("<name>")` ones read a named data set from the folder
`TOOLKIT_DATA_<NAME>` names (e.g. `TOOLKIT_DATA_CYGX1_IXPE=/path/to/IXPE pytest`) and skip, with the
reason, without it. A test taking the `store` fixture reads and writes a throwaway store the host
gives (`TOOLKIT_STORE` and the store's keys) and skips, with the reason, without one; its inputs reach
the store only through the host's seed channel (the `seed` fixture, `TOOLKIT_STORE_SEED`: a synthetic
product of given files, or a data set's file), and only a manifest tool's call writes the store. A tool
reading the store without a `record` argument declares `reads: ["db"]` (`data_catalog`).

## Changelog

- 2026-11-04 — Argument kind `output` (with `shape` and `default`) and the three kinds of file a
  tool writes; `xspec_utils` migrated (its README).
- 2026-11-04 — Observation databases clone HEASARC's archive layout (`acquire` into the obs-db root,
  `obsdb_catalog.locate`).
- 2026-11-09 — `envs/analysis/`: the default environment, moved here from `auto_research`'s config
  (`analyze_env`, `analyst_env.sh`, `analyze_probe`); `env.yaml` takes a one-line `probe`.
- 2026-11-09 — Packages: `heasarc_utils` states the archive it reaches (HEASARC) and its missions
  (IXPE, NICER, NuSTAR); the roles read this file as the toolkit's domain briefing.
- 2026-11-09 — `catalog_utils/README.md` added; every package carries its briefing (checked at launch).
- 2026-11-10 — The data store (auto_research Phase 3 step 0b, S8): argument kind `record`, manifest
  `writes` + `algorithm_version`; store products replace obs-db items; `storelib` replaces
  `obsdb_catalog` (deleted; `catalog.json` is gone); the store briefing (bucket = mission, subject =
  ObsID, kind = `raw`/`pha`); `envs/archive/` for `heasarc_utils` and `catalog_utils`; the `store` test
  fixture.
- 2026-11-10 — The store's name is read from `TOOLKIT_STORE` (the runtime and the CI pipeline set it); a
  key already holding other bytes fails a production as an ordinary failure (`storelib`).
- 2026-11-10 — Tests stage store inputs through the seed channel (`seed` fixture); `data_catalog`
  declares `reads: ["db"]`; only a manifest tool writes the store (`red_ixpe.pha` writes locally).
- 2026-11-28 — Return roles (auto_research value boxes, row 2): every manifest entry declares
  `returns`; code values that shape a result are declared defaults; the XSPEC fit, status and plot tools
  take `load_data`'s result and check its session mark; `group_pha` takes a store record.
- 2026-11-28 — Store access formalised: every read and write through `storelib` by record, declared in
  the manifest (`storelib.read_range` for the catalog's header read); a test checks it.
- 2026-11-28 — The store check and one door from identifier to record (user rulings): the toolkit names
  its stores (`storelib/tool_config.yaml` `stores:`), `storelib` refuses a record of another store; only
  `acquire` and `data_catalog` turn an identifier into a record; both tested.
- 2026-11-29 — `heasarc_utils.acquire` stores of an IXPE observation only what a level-2 analysis reads
  (`event_l2/`, `auxil/`, a README, the `hk/` attitude and orbit files; 01002901: 2.85 GiB of 34.0);
  `algorithm_version` 2.
- 2026-11-30 — `heasarc_utils.acquire` stores of every mission only what its analysis reads (NICER: what
  `nicerl3` and `nicerarf` read; NuSTAR: what `nuproducts` reads) and streams each file to disk
  (astroquery's tar download held a whole NICER folder in memory); a transfer stalled for 5 min fails,
  the whole download has 4 h, the call 5 h; `algorithm_version` 3.
- 2026-11-30 — NICER's background is SCORPEON (user rulings): `xspec_utils.nicer_spect` runs
  `nicerl3-spect` (SCORPEON model script, PyXspec) on a stored NICER download and stores its outputs as
  kind `spect`; `load_data` attaches the SCORPEON model, or the archive's static background of a raw
  product's `xti/products/`; `acquire` no longer fetches the ufa events (`algorithm_version` 4).
- 2026-12-05 — NICER: download and reduction are separate steps (user ruling). `acquire` stores what
  `nicerl2` reads (`xti/event_uf/`, `xti/hk/`, `auxil/`; `algorithm_version` 5, the result's `events` key
  for every mission); the new `xspec_utils.nicer_l2` stores the level-2 reduction as kind `l2`;
  `nicer_spect` reads only that product, and `load_data` only `nicer_spect`'s.
