"""NICER spectral products: where ``nicerl3-spect`` and the archive put them, and the tool that makes them.

``nicerl3-spect`` (HEASoft help ``nicerl3-spect``,
https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/help/nicerl3-spect.html) writes every output
beside the cleaned event file, ``$INDIR/xti/event_cl/`` by default ("By default, all outputs are placed
in the same directory as the cleaned events"; its example: "The output products will be placed in
1234567890/xti/event_cl"), each named after the cleaned event's root ``ni<obsid>`` (``$INROOT``):
``ni<obsid>mpu7_sr.pha`` (``phafile``), ``ni<obsid>mpu7.rmf`` (``rmffile``), ``ni<obsid>mpu7.arf``
(``arffile``), ``ni<obsid>mpu7_sk.arf`` (``skyarffile``), ``ni<obsid>mpu7_bg.rmf`` (``bkgrmffile``: the
installed parameter file's default ``$INROOTmpu7_bg$SUFFIX.rmf``, as the SCORPEON thread lists it; the online
help's ``_bk`` is not what HEASoft 6.37.1 writes) and
the background: ``ni<obsid>mpu7_bg.pha`` (``bkgfile``, ``bkgformat=file``) or the SCORPEON model script
``ni<obsid>mpu7_bg.py`` (``bkgscript``, ``bkgformat=script outlang=python``). The archive keeps its own
``nicerl3-spect`` products of an observation, when it has them, in ``xti/products/`` under the same names
(HEASARC's folder of 6643010101, checked 2026-11-30: spectrum, responses, sky ARF and a static SCORPEON
background file). :func:`products` finds either set in an observation's folder; :func:`nicer_spect` is
the tool that runs ``nicerl3-spect`` with the NICER team's SCORPEON background model on a stored
observation and stores its outputs.
"""

from __future__ import annotations

import hashlib
import os
import subprocess
import tempfile
from pathlib import Path

#: Where ``nicerl3-spect`` writes its outputs by default (``cldir`` ``$INDIR/xti/event_cl``).
REDUCED = "xti/event_cl"
#: Where the archive keeps its own ``nicerl3-spect`` products.
ARCHIVE = "xti/products"

#: The manifest key of :func:`nicer_spect`: the recipe names it.
TOOL = "research_toolkit.xspec_utils.nicer_spect"
#: Bumped whenever what :func:`nicer_spect` stores changes (the manifest's ``algorithm_version``).
ALGORITHM_VERSION = "1"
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


#: The energies (keV) of the channels ``nicerl3-spect`` marks good: its default ``noticerange`` 22:1500
#: (0.22-15.01 keV); every other channel has QUALITY bad (help ``nicerl3-spect``, "Valid Energy Range").
BAND = (0.22, 15.01)


def check_scorpeon_file(path: str) -> None:
    """Raise :class:`ValueError` unless the static background spectrum at *path* is a SCORPEON one: XSPEC's
    ``fakeit`` of the SCORPEON models, whose header names them (``FKSRC<nnn>`` = ``niscorpv<NN>_...``, as
    the archive's ``nicerl3-spect`` products of 6643010101 carry); the message names what it holds."""
    from astropy.io import fits

    header = fits.getheader(path, 'SPECTRUM')
    models = {k: str(v) for k, v in header.items() if k.startswith('FKSRC')}
    if not any('niscorp' in v for v in models.values()):
        held = ', '.join(f'{k}={v!r}' for k, v in models.items()) or 'no FKSRC keyword (no fakeit of a model)'
        raise ValueError(f'{path} is no SCORPEON background spectrum: its header names {held}; NICER\'s '
                         'background here is SCORPEON (nicer_spect makes its model)')


def names(obs: str) -> dict:
    """The default names ``nicerl3-spect`` gives its outputs for ObsID ``obs`` (``$INROOT`` = ``ni<obs>``)."""
    root = f"ni{obs}mpu7"
    return {"pha": f"{root}_sr.pha", "rmf": f"{root}.rmf", "arf": f"{root}.arf", "sky_arf": f"{root}_sk.arf",
            "bkg_rmf": f"{root}_bg.rmf", "bkg_file": f"{root}_bg.pha", "bkg_script": f"{root}_bg.py"}


def products(obs: str, obs_dir: str) -> dict:
    """The spectral products of ObsID ``obs`` in its folder ``obs_dir`` (laid out as HEASARC's ObsID
    folder; a product staged from the store): those ``nicerl3-spect`` wrote in ``xti/event_cl/``, or the
    archive's own in ``xti/products/``.

    Returns ``{"folder", "pha", "rmf", "arf", "background"}``, paths as text: ``background`` is
    ``{"script": <ni..._bg.py>}`` for the SCORPEON model (its sky ARF and background RMF beside it) or
    ``{"file": <ni..._bg.pha>}`` for a static background spectrum. Raises :class:`ValueError` naming
    where it looked when neither folder holds the spectrum, both do, a response is missing, or the
    folder holds both background forms or neither."""
    n = names(obs)
    base = Path(obs_dir)
    held = [sub for sub in (REDUCED, ARCHIVE) if (base / sub / n["pha"]).is_file()]
    if not held:
        raise ValueError(f"NICER {obs}: no spectrum {n['pha']} in {base / REDUCED} (nicerl3-spect's outputs) "
                         f"or {base / ARCHIVE} (the archive's products)")
    if len(held) > 1:
        raise ValueError(f"NICER {obs}: both {base / REDUCED} and {base / ARCHIVE} hold a spectrum {n['pha']}; "
                         "pass a product holding one set")
    folder = base / held[0]
    missing = [n[k] for k in ("rmf", "arf") if not (folder / n[k]).is_file()]
    script, file = (folder / n["bkg_script"]).is_file(), (folder / n["bkg_file"]).is_file()
    if script:
        missing += [n[k] for k in ("sky_arf", "bkg_rmf") if not (folder / n[k]).is_file()]
    if missing:
        raise ValueError(f"NICER {obs}: {folder} lacks {', '.join(missing)}")
    if script == file:
        raise ValueError(f"NICER {obs}: {folder} holds {'both' if script else 'neither of'} the SCORPEON model "
                         f"{n['bkg_script']} and the background file {n['bkg_file']}; pass a product holding one")
    background = {"script": str(folder / n["bkg_script"])} if script else {"file": str(folder / n["bkg_file"])}
    return {"folder": str(folder), "pha": str(folder / n["pha"]), "rmf": str(folder / n["rmf"]),
            "arf": str(folder / n["arf"]), "background": background}


def observation(record) -> str:
    """The ObsID of the NICER observation whose cleaned events the product ``record`` holds: the one
    ``xti/event_cl/ni<obsid>_0mpu7_cl.evt`` its ``recipe.json`` lists (read by one ranged read of that
    file), as ``heasarc_utils.acquire`` stores a download. Raises :class:`ValueError` for a record of
    another bucket than ``nicer``, a record of no product, or a product listing no cleaned events or
    several."""
    import json
    import re

    import storelib

    record = storelib.check_record(record)
    if record["bucket"] != "nicer" or not storelib.is_product(record):
        raise ValueError(f"raw: pass the record of a NICER archive download (bucket nicer, its key ending in "
                         f"recipe.json, as acquire returns it), not {record['bucket']}/{record['key']}")
    listing = json.loads(storelib.read_range(record, storelib.resolve(record)["size"]))
    cleaned = re.compile(re.escape(storelib.product_folder(record) + "/") + r"xti/event_cl/ni(\d+)_0mpu7_cl\.evt")
    found = sorted({m.group(1) for o in listing["objects"] if (m := cleaned.fullmatch(o["key"]))})
    if len(found) != 1:
        raise ValueError(f"raw: the product {record['key']} holds {len(found) or 'no'} cleaned event file"
                         f"{'s' if found else ''} xti/event_cl/ni<obsid>_0mpu7_cl.evt{': ' + ', '.join(found) if found else ''}; "
                         "pass the record of one NICER archive download")
    return found[0]


def _versions() -> dict:
    """What, besides the tool and its settings, decides ``nicerl3-spect``'s bytes: the HEASoft release
    (``fversion``) and the NICER calibration index of the CALDB it reads (``$CALDB/data/nicer/xti/
    caldb.indx``, which names every current calibration file), by its SHA-256."""
    heasoft = subprocess.run(["fversion"], capture_output=True, text=True, check=True,
                             env={**os.environ, **BATCH}).stdout.strip()
    index = Path(os.environ["CALDB"]) / "data/nicer/xti/caldb.indx"
    return {"heasoft": heasoft, "nicer_caldb_index_sha256": hashlib.sha256(index.read_bytes()).hexdigest()}


def nicer_spect(raw: dict) -> dict:
    """Make the NICER team's standard spectral products of a stored NICER observation with the SCORPEON
    background model, and store them.

    ``raw`` is the record of the observation's archive download (``heasarc_utils.acquire``'s
    ``record``; its ObsID is the one its cleaned events name, :func:`observation`). The download is
    staged into a temporary folder (``storelib.stage_in``, each file checked against its recorded hash;
    the folder is removed afterwards), its cleaned event file ``xti/event_cl/ni<obsid>_0mpu7_cl.evt``
    and filter file ``auxil/ni<obsid>.mkf`` are linked into the production's ObsID folder, and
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
    names no NICER download, and :class:`RuntimeError` naming ``nicerl3-spect``'s exit status and output
    when it fails (status 218: it made no usable spectrum or response, e.g. no good exposure); nothing is
    stored then.
    """
    import storelib

    record = storelib.check_record(raw)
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
                    raise ValueError(f"NICER {obs}: the download {record['key']} holds no {rel}")
                (work / rel).parent.mkdir(parents=True, exist_ok=True)
                (work / rel).symlink_to(folder / rel)   # links are not stored (storelib.produce)
            run_dir = Path(scratch) / "run"
            run_dir.mkdir()
            (run_dir / obs).symlink_to(work, target_is_directory=True)
            args = ["nicerl3-spect", obs, *(f"{k}={v}" for k, v in SETTINGS.items()), "clobber=YES"]
            done = subprocess.run(args, cwd=run_dir, capture_output=True, text=True, timeout=SPECT_TIMEOUT_S,
                                  env={**os.environ, **BATCH})
        log.append(done.stdout + done.stderr)
        if done.returncode != 0:
            raise RuntimeError(f"nicerl3-spect {obs} ended with status {done.returncode}:\n"
                               f"{(done.stdout + done.stderr)[-4000:]}")
        products(obs, str(work))   # the spectrum, responses and SCORPEON model are there, or it raises
        return None

    out = storelib.produce(bucket="nicer", kind=KIND, subject=obs, tool=TOOL, algorithm_version=ALGORITHM_VERSION,
                           settings=settings, inputs=[record], make=make)
    prefix = storelib.product_folder(out["record"]) + "/"
    files = sorted(o["key"][len(prefix):] for o in out["objects"] if o["key"] != out["record"]["key"])
    r = out["record"]
    stored = (f"{'Stored' if out['status'] == 'stored' else 'The store already held'} the product "
              f"{r['store']}/{r['bucket']}/{r['key']} version {r['version_id']}, {len(files)} files.")
    return {"obsid": obs, "record": r, "made": out["status"] == "stored", "files": files,
            "stdout": "\n".join([*log, stored]), "exit_code": 0}
