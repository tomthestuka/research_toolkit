# heasarc_utils

The **acquire** toolkit: fetch archive data for an ObsID and store it in the data store as a product
of kind `raw`. A `*_utils` toolkit (CLAUDE.md §5) — LLM-discoverable via `skills/TOOL_MANIFEST`,
human-half in `lib/`.

## Purpose

Given `(obsid, mission)`, download the observation from the HEASARC archive and store it, through
[`storelib`](../storelib/README.md), as the product `raw/<obsid>/<short hash>/` in the mission's bucket
of the store the process's keys reach (`storelib.store_name()`, `TOOLKIT_STORE`): the ObsID folder's files at their paths in that folder (`event_l2/...`,
`xti/event_uf/...`), beside the product's `recipe.json`. For every mission only what its analysis reads
is fetched and stored (below): IXPE `event_l2/`, `auxil/`, a README, the `hk/` attitude and orbit files;
NICER what `nicerl2` reads, `xti/event_uf/`, `xti/hk/`, `auxil/` (its reduction is `xspec_utils.nicer_l2`'s); NuSTAR `event_cl/`, `auxil/`, the `hk/` FPM and OBEB
housekeeping. Each file is streamed to disk, one block in memory at a time. The result names the
product's record, which the analysis tools take, and the record of its representative event file
(`events`: the level-2 event of IXPE and NuSTAR, MPU 0's unfiltered events of NICER).

## Architecture

The download path is resolved **authoritatively** via `astroquery.heasarc` — never by hand-built FTP
paths. This matters because, e.g., the NICER archive path component is the *observation date*
(`/FTP/nicer/data/obs/2022_03/<obsid>/`), which is not derivable from the ObsID (CLAUDE.md §4, "ground
every line — no guessing").

- **`lib/heasarc.py`** — the **mission-agnostic engine** (`resolve` → `archive_path` → `archive_state`
  → `download_obsid` = `select` (the archive's folder index, the profile's `fetch` patterns) + one
  streamed transfer per file (`_source`, `_open`, `_stream`) + `gunzip_tree`) plus the
  **`MissionProfile` registry** (`MISSIONS`).
  astroquery is imported lazily (`_heasarc()`) so the module loads without it and tests inject a fake.
- **`lib/heasarc_help.py`** — `acquire(...)`, the abstracted human/LLM entry; wires the engine to
  `storelib.produce`.
- **`skills/__init__.py`** — `TOOL_MANIFEST` (pure data; no astroquery import) wrapping `acquire`,
  declaring `writes: ["db"]`, `algorithm_version` and `returns`: `/obsid` and `/mission` echo the
  arguments, `/*/bucket` echoes `mission`, `/*/store` is constant (the store the process's keys reach),
  `/record`, `/events`, `/downloaded`, `/locked`, `/archive`, `/files`, `/days_until_public` and
  `/note` are measured, and `$stdout` is a log (it prints only with `chatter`, which the tool never
  passes). `timeout_s` shapes no result, so it declares no default.
- **`tool_config.yaml`** — the call timeout ceiling (`acquire`: 18000 s, the download's 4 h plus an hour
  to gunzip and store) and `env: archive` (`envs/archive/`: astroquery, astropy, boto3 + awscrt, s3fs,
  psycopg).

Resolution is grounded in — and **live-verified against** — the installed `astroquery.heasarc`
(v0.4.11): `query_tap("SELECT * FROM <master> WHERE obsid='…'") → locate_data(tab, catalog_name=…)`
([docs](https://astroquery.readthedocs.io/en/stable/heasarc/heasarc.html)). The download is the engine's
own (below); **failures raise and store nothing.**

Facts the live runs pinned down (don't "fix" them back):
- **Resolve uses `query_tap`, not `query_region(column_filters=…)`** — the latter silently drops the
  obsid filter for a position-less query and returns the whole catalog. `SELECT *` carries the `__row`
  column `locate_data` needs, and the row's archive state (below).
- **Fresh archive event files are gzipped** (`*.evt.gz` / `*.fits.gz`); **acquire gunzips the
  downloaded files** (`heasarc.gunzip_tree`, one block at a time), so downstream reduction operates on
  plain files and the stored event file is the decompressed file. The representative-event matchers
  (`MissionProfile.events`) stay gz-tolerant.
- **The archive's link names the mission.** `archive_path` reads the mission folder and tree from the
  first `access_url` `locate_data` returns (`.../FTP/<mission>/<tree>/<obsid>/`; checked 2026-11-04:
  `ixpe/data/obs/01/01002901/`, `nicer/data/obs/2022_02/4690010101/`,
  `nustar/data/obs/07/3/30702017002/`); a link naming an archive folder other than the mission is
  refused. Each file lands at its path below the ObsID folder in the production's temporary folder, so
  the stored paths are the ObsID folder's own.
- **IXPE fetches only what a level-2 analysis reads** (user ruling 2026-11-29, "L2 only";
  `heasarc.IXPE_FETCH`): `event_l2/*` (all three detector units), `auxil/*`, `README*`/`readme*` at the
  ObsID folder's top, and `hk/*_det[123]_att_*.fits*`, the Level-1 attitude files `ixpecalcarf` takes as
  `attfiles` (HEASoft help `ixpecalcarf.py`), and `hk/*_all_orb_*.fits*`, the orbit files `barycorr`
  takes as `orbitfiles` (main's ruling 2026-11-29; one per segment of a segmented observation). Nothing
  from `event_l1/` and no other `hk/` file. For 01002901 that is 2.85 GiB stored (event_l2 0.86,
  attitude 1.89, orbit 0.07, auxil 0.04; no README) of the 34.0 GiB the whole folder held, and ~1.5 GB
  transferred of 9.15 GB (compressed). Each detector unit's level-2 event and attitude file, and an
  orbit file, are needed (`heasarc.IXPE_NEED`; every one present in the four listings checked
  2026-11-29: 01002901, 02007899, 03005801, 01250101): an ObsID folder lacking one fails before any
  transfer.
  - **The listing** is the archive's HTTPS folder index in Apache's simple-list form (`<folder>/?F=0`,
    [mod_autoindex](https://httpd.apache.org/docs/2.4/mod/mod_autoindex.html#query); checked
    2026-11-29), read with the standard library (`heasarc.list_folder`, `heasarc._get` the test seam)
    whatever the download host; only folders a pattern can reach are listed (`select`). A pattern
    matches segment by segment (`heasarc.matches`: `event_l2/*` never matches `event_l2/sub/x`).
- **NICER fetches what its level-2 reduction reads** (user ruling 2026-12-05: download and reduction are
  separate steps; `heasarc.NICER_FETCH`): `xti/event_uf/*`, `xti/hk/*`, `auxil/*`. HEASARC does not
  reprocess old NICER data ("improvements are not regularly applied to old data in the archive ... it is
  always recommended to run nicerl2 on fresh data that you obtain from the NICER archive",
  [NICER thread](https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/nicerl2/)): an old
  processing's cleaned events lack the `FPM_SEL` extension `nicerarf` reads and its filter file the
  `SOLAR_PHI` column SCORPEON reads (1200120103, 1133010132, 2026-12-04), so `xspec_utils.nicer_l2` runs
  `nicerl2` on this download and every NICER spectrum reads its level-2 product. `nicerl2` expects
  "uncalibrated event files in $INDIR/xti/event_uf; MPU housekeeping data in $INDIR/xti/hk; and auxiliary
  files in $INDIR/auxil/" and reads `mkfile` (`$INDIR/auxil/ni$OBSID.mkf`), `orbfile`
  (`$INDIR/auxil/ni$OBSID.orb`) and `attfile` (`$INDIR/auxil/ni$OBSID.att`)
  ([help](https://heasarc.gsfc.nasa.gov/lheasoft/ftools/headas/nicerl2.html)); `nicerarf` later takes the
  attitude and `barycorr` the orbit file. The archive's own reduction, `xti/event_cl/` (cleaned and ufa
  events) and `xti/products/`, and `log/` stay in the archive. Needed (`NICER_NEED`): an unfiltered event
  file, a housekeeping file, the filter, attitude and orbit files. 2587020105 (the longest NICER exposure)
  selects 3.27 GB (3.16 of unfiltered events), 6643010101 1.64 GB (compressed, 2026-12-04).
- **NuSTAR fetches what `nuproducts` reads** (user ruling 2026-11-30; `heasarc.NUSTAR_FETCH`):
  `event_cl/*`, `auxil/*`, `hk/*_fpm.hk*`, `hk/*_obeb.hk*`. By default `nuproducts` reads from its input
  directory the cleaned event `<stem><A|B>01_cl.evt`, `hkfile` `<stem><A|B>_fpm.hk`, `optaxisfile`
  `<stem><A|B>_oa.fits`, `det1reffile` `<stem><A|B>_det1.fits`, `mastaspectfile` `<stem>_mast.fits`,
  `attfile` `<stem>_att.fits`, `obebhkfile` `<stem>_obeb.hk` (`arfmlicorr=yes`) and `orbitfile`
  `<stem>_orb.fits` (`barycorr=yes`; its example passes `<stem>A.attorb`)
  ([help](https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/help/nuproducts.html); stems from HEASoft
  6.37.1's `nuproducts` `%InFilesExt` and `libnustarperl.pl`). The archive keeps the event-derived files in
  `event_cl/`, attitude and orbit in `auxil/`, housekeeping in `hk/`. `event_uf/` (what `nupipeline`
  re-screens), the other `hk/` files, `pipe.log` and the top-level catalogue stay in the archive. Needed
  (`NUSTAR_NEED`): both modules' 01 cleaned events, FPM housekeeping, optical-axis and DET1 files, the
  mast aspect and the attitude file (present in 10002008001, 30702017002, 80902318002).
- **Selected vs whole folder** (compressed, as the archive serves it; listings of 2026-11-30): IXPE
  01002901 1.58 of 9.15 GB; NICER (until `algorithm_version` 5, the cleaned events: 4690010101 0.11 of 0.41,
  6643010101 3.56 of 5.19, 1.41 without the ufa events, 2587020105 8.04 of 11.22; since 5, what `nicerl2`
  reads: 6643010101 1.64, 2587020105 3.27, 2026-12-04); NuSTAR 30702017002 2.03 of 4.31, 80902318002 1.92 of 4.09,
  10002008001 0.41 of 1.06.
- **The download** streams each selected file from the host asked for, one 1 MiB block in memory at a
  time, to `<path>.part`, renamed once complete: an HTTP answer must state its `Content-Length` and
  meet it, or come chunked (http.client checks the framing); the folder index pages are read the same
  way (at most 4 MiB each). A file cut off after its answer began (short of its length, a broken
  connection, a stall) is resumed once from the bytes written, by `Range: bytes=<n>-`, which must answer
  `206` with a `Content-Range` starting at byte n (RFC 9110 §14.2, §14.4; both hosts answer
  `Accept-Ranges: bytes`), within the same deadline; a second cut fails the call (main's ruling
  2026-11-30). Hosts: `heasarc` (the default,
  `https://heasarc.gsfc.nasa.gov/FTP/<path>`), `aws` (the S3 bucket `nasa-heasarc` over HTTPS, "Simply
  replace the beginning of the traditional access URL with the AWS S3 bucket address",
  [HEASARC](https://heasarc.gsfc.nasa.gov/docs/archive/cloud.html)) or `sciserver` (the archive
  mounted at `/FTP/`). astroquery's `download_data` is not used: on the HEASARC host it asks one tar of
  every link and reads the whole answer into memory before writing it (astroquery 0.4.11
  `_download_heasarc` → `_download_file(..., verbose=False)` → `f.write(response.content)`), which
  held a whole NICER folder in memory (20 GB RSS, 2026-11-30).
- **Time limits:** a read that waits `heasarc.STALL_S` (300 s) for a byte fails the call naming the
  file ("stalled"); the whole download has `timeout_s` (`heasarc.TIMEOUT_S`, 14400 s: the largest
  selection seen, 8.0 GB, at 1 MB/s takes ~8,000 s, and 10 GiB ~10,700 s; this host fetched at 1.06 MB/s
  from HEASARC and 1.8 MB/s from S3 on 2026-11-30), listing included, checked as each block arrives; the
  call ceiling
  (18000 s) adds an hour to gunzip and store; the claim's lease (6 h) outlives the call.
- **Known issues** (accepted 2026-11-29): IXPE component event files (`event_l2/..._evt2_vNN_cNN.fits`,
  e.g. 02007899) fail the level-2 matcher (`_IXPE_BASE_EVT`), and `xspec_utils`' `red_ixpe` globs miss
  them too; the listing always reads HEASARC's HTTPS index whatever the download host, so a HEASARC
  outage, or a reprocessing between listing and download, fails the call loudly. Accepted 2026-11-30
  (stateless review): a connection refused before an answer begins is not retried, and a file cut twice
  fails the call (the next call downloads every file again); a DNS lookup, a
  second address tried after a dead first one (HEASARC has an IPv6 and an IPv4 address, each given the
  stall bound) and a read on a hung SciServer mount are bounded only by the call ceiling; with
  `host="aws"` the list comes from HEASARC and the bytes from S3, whose copy can lag a reprocessing that
  keeps file names (only the level-2 header's processing is checked); a non-gzip file answered with
  another body (an HTML page) is stored as served (a gzip one fails its gunzip).

## Interfaces / Usage

```python
from heasarc_utils.lib.heasarc_help import acquire

acquire("01002901", "ixpe")
# -> {"obsid", "mission", "record": {"store": "db", "bucket": "ixpe",
#     "key": "raw/01002901/<short hash>/recipe.json", "version_id": ...},
#     "events": {... "key": "raw/01002901/<short hash>/event_l2/ixpe01002901_det1_evt2_v01.fits"},
#     "downloaded": True, "locked": False, "archive": {...}, "files": <n>}

acquire("2587020105", "nicer", host="aws")   # the S3 copy, over HTTPS
```

Signature: `acquire(obsid, mission, *, host=None, chatter=False, timeout_s=heasarc.TIMEOUT_S)`. The
process holds the unit's store keys (the runtime sets them); `TOOL`, `ALGORITHM_VERSION` (`"5"`: NICER what `nicerl2` reads, the result's `events` key;
`"4"`: NICER without the ufa events; `"3"`: every
mission stores its analysis selection; `"2"` was IXPE's alone), `KIND` (`"raw"`) are the recipe's names.
The version is the tool's, so the bump makes a new recipe for every mission: an observation stored under
an earlier version is downloaded once more (an IXPE one: the same files).

- **One download per archive state.** The recipe's settings are the mission and the master-table row's
  `processing_date`, `software_version`, `caldb_version` (the archive replaces files in place when it
  reprocesses an observation, and these columns change then; all three registered master tables carry
  them, HEASARC TAP schema checked 2026-11-10) and whether the observation is public yet
  (`public_date`). A repeat acquire of the same state is answered from the store
  (`downloaded: False`, no transfer); a reprocessed observation, or one that has become public, is a
  new recipe and a fresh download. `host` and `timeout_s` change no bytes and are not in the recipe.
- **Encrypted (proprietary) observations** — HEASARC serves an observation still inside its
  proprietary period GPG-encrypted (`…fits.gz.gpg`). That download is complete and correct; it is
  stored, and the summary carries `locked: True`, `days_until_public` and a `note`. Asking again while
  it is still proprietary is the same recipe, so the stored copy answers without a transfer; once it
  is public the recipe changes and the readable copy is downloaded.
- **Fails loudly** — unknown mission, ObsID not in the master table, a row stating no
  `processing_date` (the archive state identifies a download), an archive folder other than the
  mission's, an archive folder lacking a file the mission's analysis needs (before any transfer), a
  transfer that fails, stops short of its length, stalls or outlasts `timeout_s`, a download that does
  not yield the expected representative event file, a download whose representative event file's
  header states another processing than the row (its `SOFTVER` differs from `software_version`, or its
  `CALDBVER` from a named `caldb_version`: the archive lags its catalog, seen for IXPE 01250101, row 1.11
  and files 1.5; `heasarc.state_mismatch`), or a public observation the
  archive still serves encrypted (a lag; storing it would answer every later acquire of that state
  with the locked copy) all raise
  `heasarc.HeasarcError`; the claim is given up with the reason (`catalog.fail`) and nothing is
  committed. `storelib.ProductBusy` while another unit downloads the same recipe.
- `host` (`heasarc`, the default; `aws`; `sciserver`) is where the files come from.
- `timeout_s` — the whole download's budget in seconds (default `heasarc.TIMEOUT_S`, 14400); a transfer
  with no byte for `heasarc.STALL_S` (300 s) fails sooner. The call ceiling is 18000 s, so a value above
  ~16000 is cut short by it.

Shipped missions and the representative event file each checks (`MissionProfile.events`; a path below the
ObsID folder):

| mission (HEASARC's folder = bucket) | master table | representative event file | fetched |
|---|---|---|---|
| ixpe | `ixmaster` | `event_l2/ixpe<obsid>_det1_evt2_v0N.fits` | `IXPE_FETCH` (needs `IXPE_NEED`) |
| nicer | `nicermastr` | `xti/event_uf/ni<obsid>_0mpu0_uf.evt` (the lowest MPU) | `NICER_FETCH` (needs `NICER_NEED`) |
| nustar | `numaster` | `event_cl/nu<obsid>A01_cl.evt` | `NUSTAR_FETCH` (needs `NUSTAR_NEED`) |

## Adding a mission

The engine is mission-agnostic: the mission folder comes from HEASARC's own link. A mission HEASARC's
`locate_data` serves needs:

1. Its master table: `heasarc.discover_master("<mission>")` (`list_catalogs(master=True, keywords=…)`),
   with `processing_date`, `software_version`, `caldb_version` and `public_date` columns (check its TAP
   schema; a column it lacks reads as `None`).
2. A `MissionProfile` in `MISSIONS` in `lib/heasarc.py`, keyed by HEASARC's name for the mission (its
   `FTP/<name>/` folder, and the store bucket): the master `catalog` name and a
   `level2(paths, obsid) -> path` deriver that picks the representative cleaned-event file among the
   ObsID folder's relative paths (grounded in that mission's archive layout docs) and **raises if
   absent**; `fetch`, the patterns of the paths its analysis reads (each grounded in the reduction
   tools' docs); and `need`, the patterns each of which must match a fetched file.
3. The mission in the manifest (`heasarc_utils/skills/__init__.py`: the `mission` enum and the
   description's mission list), a bucket of that name in the store, and readers for its data where a
   toolkit analyses it.

Chandra is on HEASARC (`chanmaster`; `chandra/data/byobsid/<last digit>/<obsid>/`): it needs step 2.
MAXI is on HEASARC (`maximaster`), but `locate_data` returns no link for its rows (checked
2026-11-04), so it needs a locator of its own before this engine can fetch it.

`acquire` on an unregistered mission raises a clear, actionable error.

## Dependencies

- `astroquery` (≥ 0.4.x; pulls `pyvo`) + `astropy` — imported lazily, only to resolve an ObsID and
  read an event file's header; the transfers use the standard library (`urllib`).
- `storelib` (same repo) — the store; `envs/archive/` holds its clients.
- Used by `catalog_utils` (the mission profiles find a raw product's representative event file).
- Does **not** import `auto_research`.

## Tests

```bash
python3 -m pytest heasarc_utils/tests/
```
Offline: a fake `Heasarc` (injected via the `_heasarc` seam) answers the master-table row and link, a
fake folder index (the `_get` seam) lists the served files as HEASARC's index does, and a fake opener
(the `_open` seam) serves each file's gzipped bytes on each host's address (404, short, stalled or slow
on request), so the resolve/select/stream/gunzip/store/reuse/reprocessing/encryption paths run without
network or astroquery, against a throwaway store (the root conftest's `store` fixture; skipped with its
reason without one). Each mission's selection is tested on a real ObsID folder's file names (IXPE
01002901, NICER 6643010101, NuSTAR 30702017002) on all three hosts: what is opened and stored, which
folders are never listed; every needed file's absence fails before any transfer; a 404, an answer short of
its length, a stall and an exhausted `timeout_s` store nothing; a 200 MB file and a gzip file unpacking to
200 MB pass with a tracemalloc peak under 32 MB; the timeouts fit each other. `live` tests (listing
only) check the selection of 01002901, 6643010101 and 30702017002 on the real archive and stream one
8.9 kB file from the `heasarc` and `aws` hosts.

## Changelog

- 2026-06-17 — Initial build: mission-agnostic astroquery acquire engine + `MissionProfile`
  registry (ixpe/nicer/nustar), `acquire` recording level-2 events via `obsdb_catalog.neutral`,
  pure-data `TOOL_MANIFEST`, offline tests.
- 2026-06-17 — Live-verified against installed astroquery; two corrections: resolve via
  `query_tap` (not `query_region(column_filters=…)`, which drops the obsid filter), and
  gz-tolerant level-2 globs (fresh downloads are `.gz`). Layout confirmed obsid-rooted.
- 2026-06-22 — `timeout_s` parameter added (default 1800 s). Threaded from
  `heasarc_help.acquire` → `heasarc.acquire_obsid` → `heasarc.download`, where it is
  applied as `h.timeout = timeout_s` on the astroquery singleton before `download_data`.
  Fixes IXPE acquisition timeouts on large (> 1 GB) observations (03005801, 02001901,
  01250401) that aborted under the astroquery factory default of 30 s. Surfaced in
  `TOOL_MANIFEST` args_schema. Three new tests: differential wiring, error-contract
  regression, default-in-all-layers guard.
- 2026-06-25 — `acquire` now **gunzips the downloaded ObsID tree** before deriving the
  level-2 product (`heasarc.gunzip_tree`, called in `acquire_obsid` after `normalize_layout`).
  Fresh archive downloads are gzipped; decompressing at acquire time means reduction and the
  level-2 derivers see plain `.fits`/`.evt` files and the recorded level-2 path is the
  decompressed file. Decompression writes a `.part` sidecar then renames, so an interrupted
  gunzip leaves the `.gz` intact. Tests: `test_acquire_gunzips_download` (3 missions); the
  offline fakes now write valid gzip content and the level-2 path assertion expects the plain
  file. The level-2 globs remain gz-tolerant.
- 2026-08-03 — **An encrypted download is data, not an error.** HEASARC serves a still-
  proprietary observation GPG-encrypted; `_ixpe_level2` matched the name through
  `_IXPE_BASE_EVT`, which the `.gpg` suffix failed, so it **raised before `acquire` ever
  reached `neutral.new`** — a completed multi-GB download recorded nothing, the catalog could
  never learn the ObsID existed, and each later request re-downloaded it (observed live: SS 433
  `04004001`, 46 encrypted files, re-fetched for ~25 min to no effect). Now the level-2
  matchers run against the name with its wrapper split off (`neutral.split_lock`, the one
  shared rule), `_pick` prefers a readable copy over an encrypted twin, and the encrypted
  product is recorded at its honest level with `locked: True`. New `heasarc.availability(catalog,
  obsid)` reads `public_date` from the mission master table (present in all three), so a repeat
  request for a locked ObsID is answered from metadata instead of a re-transfer: skip while
  proprietary, download once public. `acquire`'s summary gains `downloaded`/`locked` (+
  `public_date_mjd`/`days_until_public`/`note` on a skip); `TOOL_MANIFEST` states the behavior.
  Five offline tests (`test_acquire.py`), no network.
- 2026-11-04 — **The local obs-db clones HEASARC's archive.** `acquire(obsid, mission, <obs-db root>)`
  (was the mission folder) downloads into `<obs-db root>/<mission>/<tree>/<obsid>/`, mission folder and
  tree read from the archive link (`heasarc.archive_path`), and records in
  `<obs-db root>/<mission>/catalog.json` (created on the first acquire); catalog paths stay
  relative to the mission folder. `normalize_layout` is gone (nothing is moved); `gunzip_tree` and
  the level-2 derivers take the ObsID folder. The result names `mission_dir` and `obsid_dir`.
  Manifest: the obs-db root (kind `path`) replaces the mission folder. Tests: an acquire into an empty
  root creates HEASARC's tree and a healthy catalog, per mission; a link naming another archive
  folder is refused.
- 2026-11-04 — A flat mission folder (`<mission>/<obsid>/`) is refused as an acquire target, the
  refusal naming both layouts (ruling: the obs-db is HEASARC's tree only).
- 2026-11-10 — **Downloads are store products** (auto_research Phase 3 step 0b, S8).
  `acquire(obsid, mission)` stores the observation through `storelib.produce` (bucket = mission,
  kind `raw`, subject = ObsID; files at their ObsID-folder paths) and returns its record and its
  level-2 event's record; the recipe holds the archive state (processing date, software and CALDB
  versions, public or not), so a repeat is answered from the store and a reprocessing or a lapsed
  proprietary period downloads afresh (`availability` and the locked-copy check retired). Engine:
  `resolve` returns the row with the links, `archive_state`, `download_obsid`, `profile`, `mjd_now`;
  level-2 derivers pick among relative paths; `split_lock`/`is_locked`/`LOCK_SUFFIX` moved here from
  `obsdb_catalog`. Manifest: no store location argument; `writes: ["db"]`, `algorithm_version: "1"`.
  `tool_config.yaml`: `env: archive`. Tests against a throwaway store.
- 2026-11-10 — Stateless review fixes: a row with no `processing_date` is refused before any claim; a
  public observation still served encrypted fails its production (nothing stored; a later acquire
  retries); manifest text says when to acquire again and what a busy answer names.
- 2026-11-10 — `acquire` stores into the store `TOOLKIT_STORE` names (`storelib.store_name()`).
- 2026-11-11 — Before anything is stored, the level-2 event's own `SOFTVER` (and `CALDBVER` when the
  row names one) must equal the row's `software_version`/`caldb_version` (`heasarc.file_state`,
  `state_mismatch`); a lagging archive fails the production naming both values. The keyword match was
  checked on IXPE 01250101, NuSTAR 30702017002 and NICER 4690010101 (its archive header, 2026-11-11); the processing date has no header keyword and is
  not compared. Fixture events are FITS headers stating the row's versions.
- 2026-11-28 — The manifest declares `returns` (auto_research value boxes, row 2; roles above); the
  store tests check that every key `acquire` returns has a declared role.
- 2026-11-29 — **IXPE stores only what a level-2 analysis reads** (user ruling "L2 only"): `event_l2/`,
  `auxil/`, a README, and the `hk/` attitude files `*_det{1,2,3}_att_*` (ixpecalcarf's `attfiles`),
  each downloaded by its own link from the archive's folder index (`heasarc.select`, `list_folder`,
  `matches`; `MissionProfile.fetch`/`need`, `IXPE_FETCH`/`IXPE_NEED`); an ObsID folder lacking a detector
  unit's attitude file fails before any transfer. 01002901: 2.79 GiB stored of 34.0. NICER and NuSTAR
  unchanged (whole folder). `ALGORITHM_VERSION` and the manifest's `algorithm_version` "2"; manifest
  text names what is stored; `returns` unchanged (same keys). Tests: the selection on 01002901's names
  for both host layouts, a missing attitude file, an undelivered file, whole-folder missions, the index
  parse, and a `live` listing of 01002901.
- 2026-11-29 — Stateless review fixes: `IXPE_NEED` also asks each detector unit's level-2 event (all
  three, before any transfer); a link naming a scheme is no index entry; the fake archive reads each
  host's own link column, and a store-free test runs `download_obsid` on all three hosts.
- 2026-11-29 — Main's rulings: the IXPE selection and `IXPE_NEED` add the orbit files
  `hk/*_all_orb_*` (barycorr's `orbitfiles`; 01002901: 2.85 GiB stored); known issues recorded
  (component event files, the HTTPS listing).
- 2026-11-30 — **Every mission stores only what its analysis reads, streamed file by file** (user ruling
  after a live NICER acquire held 20 GB in memory for 2 h): astroquery's `download_data` (one tar, read
  whole into memory) replaced by `download_obsid`'s own per-file streamed transfers from the `heasarc`,
  `aws` (HTTPS) or `sciserver` host (`_source`, `_open`, `_stream`; `download`, `_fetch`, `_file_links`
  and the whole-folder path removed; `MissionProfile.fetch` required). NICER: `xti/event_cl/`, `auxil/`,
  `xti/products/` (`NICER_FETCH`, needs `NICER_NEED`); NuSTAR: `event_cl/`, `auxil/`, the `hk/` FPM and
  OBEB housekeeping (`NUSTAR_FETCH`, needs `NUSTAR_NEED`). A read waiting 300 s for a byte fails
  (`STALL_S`); `timeout_s` is the whole download's budget, default 14400 s (`TIMEOUT_S`); call ceiling
  18000 s, lease 6 h. `ALGORITHM_VERSION` and the manifest's `algorithm_version` "3"; manifest text
  names each mission's selection and the timeouts; `returns` unchanged. Tests: the selection per mission
  and host on real file names, every needed file, 404, short answer, stall, budget, memory bound, the
  timeouts' fit; `live` listings of NICER 6643010101 and NuSTAR 30702017002 and a small file streamed
  from two hosts.
- 2026-11-30 — Stateless review fixes: the folder index is read block by block under the download's
  deadline (it could trickle past `timeout_s`); an HTTP answer stating no length and not chunked is
  refused (a cut one could be stored whole); a file that does not gunzip, a malformed length, an
  oversized index page fail as `HeasarcError` naming the file. Tests: a local HTTP server drives the real
  opener (short, length-less, stalled, cut-chunked, non-gzip answers, a trickling index). Residuals in
  Known issues.
- 2026-11-30 — Main's ruling: a file cut off mid-transfer is resumed once by a range request from the
  bytes written (`_open(start=)`, `_resumed`, `_stream`), within the deadline; a second cut or a range
  the archive does not honour fails. Tests on the local server: a resumed file stored whole, a second cut,
  a refused range.
- 2026-11-30 — User rulings (SCORPEON is the toolkit's NICER background): `NICER_FETCH` takes only the
  cleaned events of `xti/event_cl/` (`*_cl.evt*`), not the ufa events only 3C50 reads (`nicerl3-spect`
  help); `ALGORITHM_VERSION` and the manifest's `algorithm_version` "4" (main's ruling: every mission's
  download is a new recipe once). Tests: the NICER fixture holds 6643010101's whole `xti/products/`
  listing, the selection 14 files, no ufa; the live listing asserts the cleaned event alone.
- 2026-12-05 — User ruling (download and reduction are separate steps): `NICER_FETCH` takes what `nicerl2`
  reads, `xti/event_uf/*`, `xti/hk/*`, `auxil/*`, never the archive's cleaned events or `xti/products/`
  (HEASARC does not reprocess old NICER data; `xspec_utils.nicer_l2` reduces the download); `NICER_NEED` an
  unfiltered event, a housekeeping file, the filter, attitude and orbit files. Main's ruling 4: the
  representative is `MissionProfile.events` and the result's key `events` for every mission (`level2_evt`
  retired; NICER's is MPU 0's unfiltered events, whose header carries the archive's `SOFTVER`/`CALDBVER`);
  `ALGORITHM_VERSION` "5" once for both. Tests: the NICER fixture's selection is 18 files (7 unfiltered
  events, 7 housekeeping, 4 auxil), a fast test of the selection on 6643010101's listing, the live
  listing asserts every MPU's unfiltered events and housekeeping.
