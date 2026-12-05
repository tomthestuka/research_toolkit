"""NICER's reduction tools: the level-2 reduction of an archive download, and the spectral products made from it.

The archive's own reduction of an observation is of the processing it ran when the data arrived, and HEASARC
does not reprocess old NICER data: "improvements are not regularly applied to old data in the archive ... it
is always recommended to run nicerl2 on fresh data that you obtain from the NICER archive"
(https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/nicerl2/). An old processing's cleaned events lack
the ``FPM_SEL`` extension ``nicerarf`` reads (``nicerl3-spect`` then fails with "column INDEF not found") and
its filter file the ``SOLAR_PHI`` column SCORPEON reads (1200120103 and 1133010132, 2026-12-04). So (user
ruling 2026-12-05) download and reduction are separate steps: ``heasarc_utils.acquire`` downloads what
``nicerl2`` reads; :func:`nicer_l2` runs ``nicerl2`` on it and stores the level-2 product (the cleaned events
and the revised filter file); :func:`nicer_spect` makes the spectral products from that product only.

``nicerl2`` (HEASoft help ``nicerl2``, https://heasarc.gsfc.nasa.gov/lheasoft/ftools/headas/nicerl2.html)
reads "the standard NICER directory layout: uncalibrated event files in $INDIR/xti/event_uf; MPU housekeeping
data in $INDIR/xti/hk; and auxiliary files in $INDIR/auxil/" and writes into ``cldir``: each MPU's ufa events,
the master ufa events, the master cl events ``ni<obsid>_0mpu7_cl.evt`` (its GTI, per-MPU GTI and ``FPM_SEL``
extensions inside) and, in place, the revised filter file ``mkfile``. For read-only archive data its help
gives the recipe this module follows: a writable output folder, a working copy of the filter file in it, and
``nicerl2 indir=... cldir=... mkfile=...``.

``nicerl3-spect`` (HEASoft help ``nicerl3-spect``,
https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/help/nicerl3-spect.html) writes every output
beside the cleaned event file, ``$INDIR/xti/event_cl/`` by default ("By default, all outputs are placed
in the same directory as the cleaned events"; its example: "The output products will be placed in
1234567890/xti/event_cl"), each named after the cleaned event's root ``ni<obsid>`` (``$INROOT``):
``ni<obsid>mpu7_sr.pha`` (``phafile``), ``ni<obsid>mpu7.rmf`` (``rmffile``), ``ni<obsid>mpu7.arf``
(``arffile``), ``ni<obsid>mpu7_sk.arf`` (``skyarffile``), ``ni<obsid>mpu7_bg.rmf`` (``bkgrmffile``: the
installed parameter file's default ``$INROOTmpu7_bg$SUFFIX.rmf``, as the SCORPEON thread lists it; the online
help's ``_bk`` is not what HEASoft 6.37.1 writes) and the SCORPEON model script ``ni<obsid>mpu7_bg.py``
(``bkgscript``, ``bkgformat=script outlang=python``). :func:`products` finds them in a product's folder.
"""

from __future__ import annotations

import hashlib
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

#: Where ``nicerl3-spect`` writes its outputs by default (``cldir`` ``$INDIR/xti/event_cl``), and where the
#: level-2 product keeps the cleaned events (as ``nicerl2``'s default ``cldir`` does).
REDUCED = "xti/event_cl"

#: The manifest key of :func:`nicer_l2`: the recipe names it.
L2_TOOL = "research_toolkit.xspec_utils.nicer_l2"
#: Bumped whenever what :func:`nicer_l2` stores changes (the manifest's ``algorithm_version``).
L2_ALGORITHM_VERSION = "1"
#: The product kind of :func:`nicer_l2`'s outputs.
L2_KIND = "l2"
#: The geomagnetic files ``nicerl2``'s default ``filtcolumns=NICERV6`` reads from ``$GEOMAG_PATH`` ("geomag_columns=
#: kp_potsdam.fits(KP),solarphi_oulu.fits(SOLAR_PHI),COR_NYM", HEASoft help ``nicerl2``); their bytes decide the
#: revised filter file's KP and SOLAR_PHI, so the recipe holds their SHA-256.
GEOMAG_FILES = ("kp_potsdam.fits", "solarphi_oulu.fits")
#: How long one ``nicerl2`` run may take (seconds), below the tool's call timeout (tool_config.yaml): 65 s for
#: 1133010132 (68 MB of compressed unfiltered events), 224 s for 1200120103 (1.2 GB); the largest seen,
#: 2587020105, holds 3.2 GB.
NICERL2_TIMEOUT_S = 3600

#: The manifest key of :func:`nicer_spect`: the recipe names it.
TOOL = "research_toolkit.xspec_utils.nicer_spect"
#: Bumped whenever what :func:`nicer_spect` stores changes (the manifest's ``algorithm_version``): "2" reads
#: the level-2 product :func:`nicer_l2` stores, never an archive download.
ALGORITHM_VERSION = "2"
#: The product kind of :func:`nicer_spect`'s outputs.
KIND = "spect"
#: The ``nicerl3-spect`` settings :func:`nicer_spect` passes; everything else is the task's default.
#: ``bkgmodeltype=scorpeon`` (the task's default, named as the SCORPEON threads do),
#: ``bkgformat=script`` with ``outlang=python``: the SCORPEON background as a PyXspec model script
#: (help: "To produce a background model to be used within XSPEC, use bkgformat=script"; "nicerl3-spect
#: also supports PyXSPEC, by setting outlang=python"); ``ufafile=NONE``: the ufa events are read only by
#: the 3C50 model ("You may set ufafile=NONE if you are not using the 3C50 background model").
SETTINGS = {"bkgmodeltype": "scorpeon", "bkgformat": "script", "outlang": "python", "ufafile": "NONE"}
#: A HEASoft task run with no console: "The HEADASNOQUERY variable prevents tasks from querying any missing
#: parameter values. Setting the HEADASPROMPT variable to "/dev/null" redirects prompts to the null stream
#: and prevents tasks from trying to open the console terminal" (HEASoft, "Good Scripting Practices For
#: Batch Processing", https://heasarc.gsfc.nasa.gov/lheasoft/scripting.html).
BATCH = {"HEADASNOQUERY": "", "HEADASPROMPT": "/dev/null"}
#: How long one ``nicerl3-spect`` run may take (seconds), below the tool's call timeout (tool_config.yaml).
SPECT_TIMEOUT_S = 3000
#: How long a production of :func:`nicer_l2` or :func:`nicer_spect` may hold its claim (seconds): above both
#: tools' call timeout ceilings (``tool_config.yaml``: 7200 s, 3600 s), so a claim never lapses while its call
#: can still be running (a lapsed claim is taken over by another unit, and this call's commit refused).
LEASE_S = 3 * 3600


#: The energies (keV) of the channels ``nicerl3-spect`` marks good: its default ``noticerange`` 22:1500
#: (0.22-15.01 keV); every other channel has QUALITY bad (help ``nicerl3-spect``, "Valid Energy Range").
BAND = (0.22, 15.01)


def names(obs: str) -> dict:
    """The default names ``nicerl3-spect`` gives its outputs for ObsID ``obs`` (``$INROOT`` = ``ni<obs>``)."""
    root = f"ni{obs}mpu7"
    return {"pha": f"{root}_sr.pha", "rmf": f"{root}.rmf", "arf": f"{root}.arf", "sky_arf": f"{root}_sk.arf",
            "bkg_rmf": f"{root}_bg.rmf", "bkg_script": f"{root}_bg.py"}


def products(obs: str, obs_dir: str) -> dict:
    """The spectral products of ObsID ``obs`` in its folder ``obs_dir`` (a :func:`nicer_spect` product staged
    from the store, laid out as ``nicerl3-spect`` wrote it): those in ``xti/event_cl/``.

    Returns ``{"folder", "pha", "rmf", "arf", "background"}``, paths as text, ``background`` the SCORPEON
    model script ``ni<obs>mpu7_bg.py`` (its sky ARF and background RMF beside it). Raises
    :class:`ValueError` naming where it looked when the folder holds no spectrum or lacks a response or a
    file of the SCORPEON model."""
    n = names(obs)
    folder = Path(obs_dir) / REDUCED
    if not (folder / n["pha"]).is_file():
        raise ValueError(f"NICER {obs}: no spectrum {n['pha']} in {folder} (nicerl3-spect's outputs, as "
                         "nicer_spect stores them)")
    missing = [n[k] for k in ("rmf", "arf", "sky_arf", "bkg_rmf", "bkg_script") if not (folder / n[k]).is_file()]
    if missing:
        raise ValueError(f"NICER {obs}: {folder} lacks {', '.join(missing)}")
    return {"folder": str(folder), "pha": str(folder / n["pha"]), "rmf": str(folder / n["rmf"]),
            "arf": str(folder / n["arf"]), "background": str(folder / n["bkg_script"])}


def _listed_obsid(record, pattern: str, what: str, wanted: str) -> str:
    """The one ObsID the files of the product ``record`` name through ``pattern`` (a regular expression over
    a path below the product's folder, its group 1 the ObsID), read from its ``recipe.json`` by one ranged
    read. Raises :class:`ValueError` for a record of another bucket than ``nicer``, a record of no product, or
    a product listing no such file (``what``) or several ObsIDs; ``wanted`` names the product to pass."""
    import json
    import re

    import storelib

    record = storelib.check_record(record)
    if record["bucket"] != "nicer" or not storelib.is_product(record):
        raise ValueError(f"pass the record of {wanted}, not {record['bucket']}/{record['key']}")
    listing = json.loads(storelib.read_range(record, storelib.resolve(record)["size"]))
    files = re.compile(re.escape(storelib.product_folder(record) + "/") + pattern)
    found = sorted({m.group(1) for o in listing["objects"] if (m := files.fullmatch(o["key"]))})
    if not found:
        raise ValueError(f"the product {record['key']} holds no {what}; pass the record of {wanted}")
    if len(found) > 1:
        raise ValueError(f"the product {record['key']} holds {what}s of {len(found)} ObsIDs ({', '.join(found)}); "
                         f"pass the record of {wanted}")
    return found[0]


def download_observation(record) -> str:
    r"""The ObsID of the NICER archive download ``record`` (``heasarc_utils.acquire``'s ``record``): the one its
    unfiltered event files ``xti/event_uf/ni<obsid>_0mpu<n>_uf.evt`` name. Raises :class:`ValueError` as
    :func:`_listed_obsid` does."""
    return _listed_obsid(record, r"xti/event_uf/ni(\d+)_0mpu\d_uf\.evt", "unfiltered event file",
                         "a NICER archive download (bucket nicer, its key raw/<obsid>/.../recipe.json, as "
                         "acquire returns it)")


def observation(record) -> str:
    """The ObsID of the NICER level-2 product ``record`` (:func:`nicer_l2`'s ``record``): the one its cleaned
    event file ``xti/event_cl/ni<obsid>_0mpu7_cl.evt`` names. An archive download is refused naming
    :func:`nicer_l2` (its archive cleaned events, which an earlier acquire stored, may be of an old
    processing); otherwise raises :class:`ValueError` as :func:`_listed_obsid` does."""
    import storelib

    record = storelib.check_record(record)
    wanted = ("a NICER level-2 product (bucket nicer, its key l2/<obsid>/.../recipe.json, as nicer_l2 "
              "returns it)")
    if record["bucket"] == "nicer" and storelib.is_product(record) and record["key"].split("/")[0] == "raw":
        raise ValueError(f"{record['key']} is an archive download: reduce it with nicer_l2 first and pass the "
                         f"level-2 product it returns; pass the record of {wanted}")
    return _listed_obsid(record, r"xti/event_cl/ni(\d+)_0mpu7_cl\.evt", "cleaned event file", wanted)


def check_spect(record) -> None:
    """Raise :class:`ValueError` unless ``record`` names a product :func:`nicer_spect` made from a level-2
    product: its ``recipe.json`` (one ranged read) names the tool :data:`TOOL` at an ``algorithm_version`` of
    at least 2 (version 1 read an archive download's cleaned events, which may be of an old processing)."""
    import json

    import storelib

    record = storelib.check_record(record)
    body = json.loads(storelib.read_range(record, storelib.resolve(record)["size"]))
    recipe = body.get("recipe") or {}
    version = str(recipe.get("algorithm_version", ""))
    if recipe.get("tool") != TOOL or not version.isdigit() or int(version) < 2:
        raise ValueError(f"{record['key']} is no spectrum nicer_spect made from a level-2 product (its recipe "
                         f"names {recipe.get('tool')!r} version {version!r}); reduce the download with nicer_l2, "
                         "then make the spectrum with nicer_spect, and pass that product")


def _versions() -> dict:
    """What, besides the tool and its settings, decides ``nicerl2``'s and ``nicerl3-spect``'s bytes: the HEASoft release
    (``fversion``) and the NICER calibration index of the CALDB it reads (``$CALDB/data/nicer/xti/
    caldb.indx``, which names every current calibration file), by its SHA-256."""
    heasoft = subprocess.run(["fversion"], capture_output=True, text=True, check=True,
                             env={**os.environ, **BATCH}).stdout.strip()
    index = Path(os.environ["CALDB"]) / "data/nicer/xti/caldb.indx"
    return {"heasoft": heasoft, "nicer_caldb_index_sha256": hashlib.sha256(index.read_bytes()).hexdigest()}


def _run(args: list[str], cwd: Path, timeout_s: int):
    """Run the HEASoft task ``args`` from ``cwd`` with no console (:data:`BATCH`), in a session of its own,
    and return the finished process (``returncode``, ``stdout``, ``stderr``). A Perl task such as
    ``nicerl2`` runs its subtasks as child processes, so a task still running after ``timeout_s`` seconds is
    ended with its whole process group, and :class:`RuntimeError` names the bound and its output's tail."""
    import signal

    with subprocess.Popen(args, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                          env={**os.environ, **BATCH}, start_new_session=True) as proc:
        try:
            out, err = proc.communicate(timeout=timeout_s)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            out, err = proc.communicate()
            raise RuntimeError(f"{args[0]} did not finish within {timeout_s} s and was ended with its "
                               f"subtasks:\n{(out + err)[-4000:]}") from None
    return subprocess.CompletedProcess(args, proc.returncode, out, err)


def _geomag() -> dict:
    """The SHA-256 of each geomagnetic file ``nicerl2`` reads (:data:`GEOMAG_FILES` in ``$GEOMAG_PATH``).
    Raises :class:`RuntimeError` when ``GEOMAG_PATH`` is unset and :class:`FileNotFoundError` naming a
    file it lacks."""
    folder = os.environ.get("GEOMAG_PATH")
    if not folder:
        raise RuntimeError("GEOMAG_PATH is unset: nicerl2 reads the geomagnetic files there (the environment's "
                           "activation sets it)")
    out = {}
    for name in GEOMAG_FILES:
        path = Path(folder) / name
        if not path.is_file():
            raise FileNotFoundError(f"nicerl2 reads {path} (filtcolumns=NICERV6), which is absent")
        out[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return out


def nicer_l2(raw: dict) -> dict:
    """Reduce a stored NICER archive download to level 2 with ``nicerl2``, every setting at the NICER team's
    default, and store the cleaned events and the revised filter file.

    ``raw`` is the record of the observation's archive download (``heasarc_utils.acquire``'s ``record``;
    its ObsID is the one its unfiltered events name, :func:`download_observation`). The download is staged
    read-only into a temporary folder (``storelib.stage_in``, each file checked against its recorded hash;
    the folder is removed afterwards) and linked as ``<obsid>`` in the folder ``nicerl2`` runs from; as
    ``nicerl2``'s help does for read-only archive data, its output folder ``cldir`` is the production's
    ``xti/event_cl/`` and its filter file a writable copy of the archive's at ``auxil/ni<obsid>.mkf``
    (``nicerl2 indir=<obsid folder> cldir=... mkfile=... clobber=YES``). The cleaned events
    ``xti/event_cl/ni<obsid>_0mpu7_cl.evt`` (their GTI, per-MPU GTI and ``FPM_SEL`` extensions inside) and the
    revised filter file ``auxil/ni<obsid>.mkf`` are stored as the product ``l2/<obsid>/<short hash>/`` in the
    ``nicer`` bucket; the ufa event files, which only the 3C50 background model reads, are left out. The
    recipe holds the HEASoft release, the NICER CALDB index (:func:`_versions`) and the geomagnetic files
    (:func:`_geomag`), so a new release, calibration or geomagnetic update makes a new product; the same
    recipe is answered from the store.

    Returns ``{"obsid", "record", "made", "files", "stdout", "exit_code"}``: ``record`` the product's
    record (pass it to ``nicer_spect``), ``made`` false when the store already held it, ``files`` the
    product's file names, ``stdout`` ``nicerl2``'s own output (none when the product was reused) and a last
    line naming the product's record. Raises :class:`ValueError` for a record that names no NICER archive
    download, :class:`RuntimeError` naming ``nicerl2``'s exit status and output when it fails or writes no
    cleaned event file, and the errors of :func:`_geomag`; nothing is stored then.
    """
    import storelib

    record = storelib.check_record(raw)
    obs = download_observation(record)
    settings = {**_versions(), "geomag_sha256": _geomag()}
    cl, mkf = f"{REDUCED}/ni{obs}_0mpu7_cl.evt", f"auxil/ni{obs}.mkf"
    log = []

    def make(work: Path):
        # Scratch in the temporary area (the staged download, the folder nicerl2 runs from); nicerl2's
        # outputs lie in ``work``, of which storelib stores the two files returned and removes the rest.
        with tempfile.TemporaryDirectory(prefix="nicer_l2-") as scratch:
            folder = storelib.stage_in(record, Path(scratch) / "staged")[0]
            if not (folder / mkf).is_file():
                raise ValueError(f"NICER {obs}: the download {record['key']} holds no {mkf}")
            (work / REDUCED).mkdir(parents=True)
            (work / mkf).parent.mkdir(parents=True)
            shutil.copyfile(folder / mkf, work / mkf)   # a writable working copy; the staged file stays as read
            run_dir = Path(scratch) / "run"
            run_dir.mkdir()
            (run_dir / obs).symlink_to(folder, target_is_directory=True)
            args = ["nicerl2", f"indir={run_dir / obs}", f"cldir={work / REDUCED}", f"mkfile={work / mkf}",
                    "clobber=YES"]
            done = _run(args, run_dir, NICERL2_TIMEOUT_S)
        log.append(done.stdout + done.stderr)
        if done.returncode != 0:
            raise RuntimeError(f"nicerl2 {obs} ended with status {done.returncode}:\n"
                               f"{(done.stdout + done.stderr)[-4000:]}")
        if not (work / cl).is_file():
            raise RuntimeError(f"nicerl2 {obs} wrote no cleaned event file ni{obs}_0mpu7_cl.evt:\n"
                               f"{(done.stdout + done.stderr)[-4000:]}")
        return [work / cl, work / mkf]

    out = storelib.produce(bucket="nicer", kind=L2_KIND, subject=obs, tool=L2_TOOL,
                           algorithm_version=L2_ALGORITHM_VERSION, settings=settings, inputs=[record], make=make,
                           lease_s=LEASE_S)
    return _summary(obs, out, log)


def _summary(obs: str, out: dict, log: list[str]) -> dict:
    """A production's result: ``{"obsid", "record", "made", "files", "stdout", "exit_code"}``."""
    import storelib

    prefix = storelib.product_folder(out["record"]) + "/"
    files = sorted(o["key"][len(prefix):] for o in out["objects"] if o["key"] != out["record"]["key"])
    r = out["record"]
    stored = (f"{'Stored' if out['status'] == 'stored' else 'The store already held'} the product "
              f"{r['store']}/{r['bucket']}/{r['key']} version {r['version_id']}, {len(files)} files.")
    return {"obsid": obs, "record": r, "made": out["status"] == "stored", "files": files,
            "stdout": "\n".join([*log, stored]), "exit_code": 0}


def nicer_spect(l2: dict) -> dict:
    """Make the NICER team's standard spectral products of a stored NICER observation with the SCORPEON
    background model, and store them.

    ``l2`` is the record of the observation's level-2 product (:func:`nicer_l2`'s ``record``; its ObsID is
    the one its cleaned events name, :func:`observation`); an archive download is refused, naming
    :func:`nicer_l2`. The product is staged into a temporary folder (``storelib.stage_in``, each file
    checked against its recorded hash; the folder is removed afterwards), its cleaned event file
    ``xti/event_cl/ni<obsid>_0mpu7_cl.evt`` and filter file ``auxil/ni<obsid>.mkf`` are linked into the
    production's ObsID folder, and
    ``nicerl3-spect <obsid>`` runs as the SCORPEON threads run it, from the folder holding the ObsID
    folder (https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/scorpeon-xspec/), with
    :data:`SETTINGS` and every other parameter at its default. Its outputs (spectrum, responses, sky ARF,
    background RMF, the SCORPEON background model script and the load script) are stored as
    the product ``spect/<obsid>/<short hash>/`` in the ``nicer`` bucket, at the paths ``nicerl3-spect``
    gave them below the ObsID folder (``xti/event_cl/ni<obsid>mpu7_sr.pha``, ...). The scripts name
    files as ``<obsid>/xti/event_cl/...``, relative to the folder it ran from. The recipe holds the
    settings, the HEASoft release and the NICER CALDB index (:func:`_versions`), so a new release or
    calibration makes a new product; the same recipe is answered from the store.

    Returns ``{"obsid", "record", "made", "files", "stdout", "exit_code"}``: ``record`` the product's
    record (pass it to ``load_data`` as ``nicer``), ``made`` false when the store already held it,
    ``files`` the product's file names, ``stdout`` ``nicerl3-spect``'s own output (none when the product
    was reused) and a last line naming the product's record. Raises :class:`ValueError` for a record that
    names no NICER level-2 product, and :class:`RuntimeError` naming ``nicerl3-spect``'s exit status and output
    when it fails (status 218: it made no usable spectrum or response, e.g. no good exposure); nothing is
    stored then.
    """
    import storelib

    record = storelib.check_record(l2)
    obs = observation(record)
    settings = {**SETTINGS, **_versions()}
    log = []

    def make(work: Path):
        # Scratch in the temporary area (the staged download, the folder nicerl3-spect runs from); only
        # nicerl3-spect's outputs lie in ``work``, which storelib stores and removes.
        with tempfile.TemporaryDirectory(prefix="nicer_spect-") as scratch:
            folder = storelib.stage_in(record, Path(scratch) / "staged")[0]
            for rel in (f"xti/event_cl/ni{obs}_0mpu7_cl.evt", f"auxil/ni{obs}.mkf"):
                if not (folder / rel).is_file():
                    raise ValueError(f"NICER {obs}: the level-2 product {record['key']} holds no {rel}")
                (work / rel).parent.mkdir(parents=True, exist_ok=True)
                (work / rel).symlink_to(folder / rel)   # links are not stored (storelib.produce)
            run_dir = Path(scratch) / "run"
            run_dir.mkdir()
            (run_dir / obs).symlink_to(work, target_is_directory=True)
            args = ["nicerl3-spect", obs, *(f"{k}={v}" for k, v in SETTINGS.items()), "clobber=YES"]
            done = _run(args, run_dir, SPECT_TIMEOUT_S)
        log.append(done.stdout + done.stderr)
        if done.returncode != 0:
            raise RuntimeError(f"nicerl3-spect {obs} ended with status {done.returncode}:\n"
                               f"{(done.stdout + done.stderr)[-4000:]}")
        products(obs, str(work))   # the spectrum, responses and SCORPEON model are there, or it raises
        return None

    out = storelib.produce(bucket="nicer", kind=KIND, subject=obs, tool=TOOL, algorithm_version=ALGORITHM_VERSION,
                           settings=settings, inputs=[record], make=make, lease_s=LEASE_S)
    return _summary(obs, out, log)
