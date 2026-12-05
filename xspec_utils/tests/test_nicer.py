"""NICER's two reduction tools, each storing its outputs once per recipe:

* nicer_l2 stages a stored NICER archive download (read-only), runs nicerl2 on it as the NICER thread runs
  it on read-only archive data (a writable output folder and a writable copy of the filter file) and stores
  the cleaned events and the revised filter file as the level-2 product;
* nicer_spect stages that level-2 product, runs nicerl3-spect as the SCORPEON threads run it (from the
  folder holding the ObsID folder, with the SCORPEON model script in PyXspec form) and stores its outputs
  at the paths nicerl3-spect gave them.

``nicerl2`` and ``nicerl3-spect`` are HEASoft's programs, outside the code under test: these tests put
stand-ins of them on ``PATH`` that check what they are given and write their outputs under their
documented default names (HEASoft help ``nicerl2``, ``nicerl3-spect``). The real programs run in the slow
data tests.
"""

from __future__ import annotations

import base64
import json
import os
import shutil
import stat
import sys
import tempfile
from pathlib import Path

import pytest

from xspec_utils.lib import NICER

#: The stand-in: records its arguments and working folder, checks the ObsID folder holds the cleaned
#: events and the filter file, and writes nicerl3-spect's outputs beside the cleaned events, the scripts
#: naming files relative to its working folder, as the real program's do.
STAND_IN = r'''#!/usr/bin/env python3
import json, os, sys
from pathlib import Path
obs = sys.argv[1]
with open(os.environ["STAND_IN_LOG"], "a") as log:
    log.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd(), "batch": [os.environ.get("HEADASNOQUERY"),
                                                                           os.environ.get("HEADASPROMPT")]}) + "\n")
if os.environ.get("STAND_IN_STATUS"):
    print("no good exposure")
    sys.exit(int(os.environ["STAND_IN_STATUS"]))
cl = Path(obs, "xti/event_cl")
assert (cl / f"ni{obs}_0mpu7_cl.evt").read_bytes().startswith(b"cleaned events")
assert Path(obs, "auxil", f"ni{obs}.mkf").read_bytes().startswith(b"filter file")
root = cl / f"ni{obs}mpu7"
for suffix in ("_sr.pha", ".rmf", ".arf", "_sk.arf", "_bg.rmf"):
    Path(f"{root}{suffix}").write_text(suffix)
Path(f"{root}_bg.py").write_text(f'nicer_diagrmf = "{root}_bg.rmf"\n')
Path(f"{root}_load.py").write_text(f'AllData("1:1 {root}_sr.pha")\n')
print("   Create PHA", f"{root}_sr.pha")
'''


@pytest.fixture
def nicerl3_spect(tmp_path, monkeypatch):
    """The stand-in on PATH; its log of calls; a CALDB holding a NICER calibration index."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    program = bin_dir / "nicerl3-spect"
    program.write_text(STAND_IN)
    program.chmod(program.stat().st_mode | stat.S_IXUSR)
    scratch = Path(tempfile.mkdtemp(prefix="stand-in-"))   # the temp area, apart from the test's own folder
    log = scratch / "calls.jsonl"
    caldb = tmp_path / "caldb"
    (caldb / "data/nicer/xti").mkdir(parents=True)
    (caldb / "data/nicer/xti/caldb.indx").write_bytes(b"index")
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("STAND_IN_LOG", str(log))
    monkeypatch.setenv("CALDB", str(caldb))
    monkeypatch.chdir(tmp_path)
    yield lambda: [json.loads(line) for line in log.read_text().splitlines()] if log.exists() else []
    shutil.rmtree(scratch, ignore_errors=True)


#: The nicerl2 stand-in: records its arguments, working folder and console settings; checks that the
#: observation folder holds the standard layout read-only, that the filter file it is given is a writable copy
#: of the archive's outside that folder and that its output folder is writable; then writes nicerl2's outputs
#: (each MPU's ufa events, the master ufa and cl events) into the output folder and revises the filter file.
NICERL2 = r"""#!/usr/bin/env python3
import json, os, sys
from pathlib import Path
args = dict(a.split("=", 1) for a in sys.argv[1:])
with open(os.environ["STAND_IN_LOG"], "a") as log:
    log.write(json.dumps({"program": "nicerl2", "argv": sys.argv[1:], "cwd": os.getcwd(),
                          "batch": [os.environ.get("HEADASNOQUERY"), os.environ.get("HEADASPROMPT")]}) + "\n")
indir, cldir, mkfile = Path(args["indir"]), Path(args["cldir"]), Path(args["mkfile"])
obs = indir.name
for rel in [f"xti/event_uf/ni{obs}_0mpu0_uf.evt", f"xti/hk/ni{obs}_0mpu0.hk", f"auxil/ni{obs}.mkf",
            f"auxil/ni{obs}.att", f"auxil/ni{obs}.orb"]:
    assert (indir / rel).is_file(), rel
    assert not os.access(indir / rel, os.W_OK), f"{rel}: the archive data is read-only"
assert (indir / f"xti/event_uf/ni{obs}_0mpu0_uf.evt").read_bytes() == b"unfiltered 0"
assert mkfile.read_bytes() == b"filter file" and os.access(mkfile, os.W_OK), "a writable copy of the mkf"
assert not mkfile.resolve().is_relative_to(indir.resolve()), "the copy lies outside the observation"
if os.environ.get("STAND_IN_HANG"):
    import subprocess, time
    child = subprocess.Popen(["sleep", "60"])   # a subtask, as nicerl2's Perl runs its tasks
    Path(os.environ["STAND_IN_HANG"]).write_text(str(child.pid))
    print("nicercal running", flush=True)
    time.sleep(60)
if os.environ.get("STAND_IN_STATUS"):
    print("nicerl2: no good time")
    sys.exit(int(os.environ["STAND_IN_STATUS"]))
for m in range(8):
    (cldir / f"ni{obs}_0mpu{m}_ufa.evt").write_text(f"ufa {m}")
if not os.environ.get("STAND_IN_NO_CL"):
    (cldir / f"ni{obs}_0mpu7_cl.evt").write_bytes(b"cleaned events v15")
with open(mkfile, "ab") as f:
    f.write(b" +SOLAR_PHI")
print("Event files written")
"""


@pytest.fixture
def nicerl2(nicerl3_spect, tmp_path, monkeypatch):
    """The nicerl2 stand-in beside nicerl3-spect's on PATH, a GEOMAG_PATH holding the geomagnetic files
    filtcolumns=NICERV6 reads; the shared log of calls."""
    program = tmp_path / "bin" / "nicerl2"
    program.write_text(NICERL2)
    program.chmod(program.stat().st_mode | stat.S_IXUSR)
    geomag = tmp_path / "geomag"
    geomag.mkdir()
    (geomag / "kp_potsdam.fits").write_bytes(b"kp")
    (geomag / "solarphi_oulu.fits").write_bytes(b"solar phi")
    monkeypatch.setenv("GEOMAG_PATH", str(geomag))
    return nicerl3_spect


def test_nicer_l2_stores_the_cleaned_events_and_the_revised_filter_file(seed, store, nicerl2, tmp_path,
                                                                       monkeypatch):
    import hashlib

    import storelib

    leases, produce = [], storelib.produce

    def claimed(**kwargs):   # the real production, its lease noted
        leases.append(kwargs.get("lease_s"))
        return produce(**kwargs)
    monkeypatch.setattr(storelib, "produce", claimed)
    obs, raw = _raw(seed, store, 5)
    result = NICER.nicer_l2(raw)

    [call] = nicerl2()
    assert call["program"] == "nicerl2" and call["batch"] == ["", "/dev/null"], "no console"
    indir, cldir, mkfile = (a.split("=", 1)[1] for a in call["argv"][:3])
    assert [a.split("=", 1)[0] for a in call["argv"]] == ["indir", "cldir", "mkfile", "clobber"]
    assert call["argv"][3] == "clobber=YES" and Path(indir).name == obs
    assert not Path(call["cwd"]).exists() and not Path(call["cwd"]).is_relative_to(tmp_path), "scratch, removed"
    assert result["made"] is True and result["obsid"] == obs and result["exit_code"] == 0
    cl, mkf = f"xti/event_cl/ni{obs}_0mpu7_cl.evt", f"auxil/ni{obs}.mkf"
    assert result["files"] == sorted([cl, mkf]), "the ufa events (3C50's input) are not stored"
    record = result["record"]
    assert record["bucket"] == "nicer" and record["key"].startswith(f"l2/{obs}/")
    assert "Event files written" in result["stdout"] and result["stdout"].splitlines()[-1] == (
        f"Stored the product db/nicer/{record['key']} version {record['version_id']}, 2 files.")
    [folder] = storelib.stage_in(record, tmp_path / "out")
    assert (folder / cl).read_bytes() == b"cleaned events v15"
    assert (folder / mkf).read_bytes() == b"filter file +SOLAR_PHI", "the filter file nicerl2 revised"
    [archive] = storelib.stage_in(raw, tmp_path / "raw")
    assert (archive / mkf).read_bytes() == b"filter file", "the download itself is untouched"
    recipe = json.loads((folder / "recipe.json").read_text())["recipe"]
    assert recipe["kind"] == "l2" and recipe["tool"] == NICER.L2_TOOL
    assert recipe["inputs"] == [{k: raw[k] for k in ("store", "bucket", "key", "version_id")}]
    settings = recipe["settings"]
    assert settings["heasoft"] and settings["nicer_caldb_index_sha256"] == hashlib.sha256(b"index").hexdigest()
    assert settings["geomag_sha256"] == {"kp_potsdam.fits": hashlib.sha256(b"kp").hexdigest(),
                                         "solarphi_oulu.fits": hashlib.sha256(b"solar phi").hexdigest()}

    again = NICER.nicer_l2(raw)
    assert again["made"] is False and again["record"] == record and again["files"] == result["files"]
    assert len(nicerl2()) == 1, "the same recipe is answered from the store"

    spect = NICER.nicer_spect(record)
    assert spect["made"] is True and spect["record"]["key"].startswith(f"spect/{obs}/")
    assert leases == [NICER.LEASE_S] * 3, "each claim outlasts its call (test_manifest)"
    assert [c["argv"][0] for c in nicerl2()][1:] == [obs], "nicer_spect reads the level-2 product"


def test_a_failed_nicerl2_names_its_status_and_stores_nothing(seed, store, nicerl2, monkeypatch):
    obs, raw = _raw(seed, store, 6)
    monkeypatch.setenv("STAND_IN_STATUS", "1")
    with pytest.raises(RuntimeError, match=f"nicerl2 {obs} ended with status 1:\\nnicerl2: no good time"):
        NICER.nicer_l2(raw)
    monkeypatch.delenv("STAND_IN_STATUS")
    monkeypatch.setenv("STAND_IN_NO_CL", "1")
    with pytest.raises(RuntimeError, match=f"nicerl2 {obs} wrote no cleaned event file ni{obs}_0mpu7_cl.evt"):
        NICER.nicer_l2(raw)
    monkeypatch.delenv("STAND_IN_NO_CL")
    assert NICER.nicer_l2(raw)["made"] is True, "the failed runs stored nothing the next one could reuse"
    assert len(nicerl2()) == 3


def test_a_nicerl2_past_its_bound_is_ended_with_its_subtasks_and_stores_nothing(seed, store, nicerl2, monkeypatch,
                                                                                  tmp_path):
    import time

    obs, raw = _raw(seed, store, 9)
    pid_file = tmp_path / "child.pid"
    monkeypatch.setenv("STAND_IN_HANG", str(pid_file))
    monkeypatch.setattr(NICER, "NICERL2_TIMEOUT_S", 3)
    started = time.monotonic()
    with pytest.raises(RuntimeError, match="nicerl2 did not finish within 3 s and was ended with its subtasks"
                                           ":\nnicercal running"):
        NICER.nicer_l2(raw)
    assert time.monotonic() - started < 30, "the bound holds"
    child = int(pid_file.read_text())
    time.sleep(0.5)
    with pytest.raises(ProcessLookupError):
        os.kill(child, 0)   # the subtask was ended too (reaped by init once killed)
    monkeypatch.delenv("STAND_IN_HANG")
    assert NICER.nicer_l2(raw)["made"] is True, "the ended run stored nothing the next one could reuse"


def test_load_data_takes_only_a_spectrum_nicer_spect_made_from_a_level2_product(seed, store, nicerl2, tmp_path):
    """A spect product nicer_spect version 2 made passes; one any other producer made (here the seed
    channel; in the store, nicer_spect version 1, which read the archive's cleaned events) is refused before
    anything is staged."""
    from xspec_utils.lib import xspec_help

    obs, l2 = _level2(seed, store, 10)
    NICER.check_spect(NICER.nicer_spect(l2)["record"])
    other = seed(kind="spect", subject=obs, bucket="nicer",
                 files={f"xti/event_cl/ni{obs}mpu7_sr.pha": base64.b64encode(b"spectrum").decode("ascii")})["record"]
    with pytest.raises(ValueError, match="is no spectrum nicer_spect made from a level-2 product"):
        NICER.check_spect(other)
    staged = tmp_path / "staged"
    staged.mkdir()
    with pytest.raises(ValueError, match="reduce the download with nicer_l2, then make the spectrum"):
        xspec_help.load_data({"NICER": [obs], "STATE": "test"}, nicer=[other], staged=str(staged))
    assert not any(staged.iterdir()), "refused before staging"


def test_nicer_l2_refuses_a_product_holding_no_unfiltered_events_before_running(seed, store, nicerl2):
    obs, l2 = _level2(seed, store, 7)
    with pytest.raises(ValueError, match=f"{l2['key']} holds no unfiltered event file"):
        NICER.nicer_l2(l2)
    with pytest.raises(ValueError, match="pass the record of a NICER archive download"):
        NICER.nicer_l2({**l2, "bucket": "ixpe"})
    assert nicerl2() == []


def test_nicer_l2_needs_the_geomagnetic_files_its_filter_file_reads(seed, store, nicerl2, monkeypatch, tmp_path):
    obs, raw = _raw(seed, store, 8)
    (Path(os.environ["GEOMAG_PATH"]) / "solarphi_oulu.fits").unlink()
    with pytest.raises(FileNotFoundError, match="solarphi_oulu.fits"):
        NICER.nicer_l2(raw)
    monkeypatch.delenv("GEOMAG_PATH")
    with pytest.raises(RuntimeError, match="GEOMAG_PATH is unset"):
        NICER.nicer_l2(raw)
    assert nicerl2() == []


def _obsid(store, n: int) -> str:
    """A test ObsID of this test alone."""
    return str(int(store["tag"], 16))[-9:].rjust(9, "0") + str(n)


def _level2(seed, store, n: int) -> tuple[str, dict]:
    """A NICER level-2 product of a test ObsID (its cleaned events and revised filter file, as nicer_l2
    stores them), seeded as a product of kind l2 in the nicer bucket; ``(obsid, record)``."""
    obs = _obsid(store, n)
    files = {f"xti/event_cl/ni{obs}_0mpu7_cl.evt": b"cleaned events", f"auxil/ni{obs}.mkf": b"filter file"}
    record = seed(kind="l2", subject=obs, bucket="nicer",
                  files={k: base64.b64encode(v).decode("ascii") for k, v in files.items()})["record"]
    return obs, record


def _raw(seed, store, n: int, *, cleaned: bool = False) -> tuple[str, dict]:
    """A NICER archive download of a test ObsID as acquire stores it (every MPU's unfiltered events and
    housekeeping, the auxil/ files), seeded as a product of kind raw in the nicer bucket; ``cleaned`` adds
    the archive's cleaned events too (a download of an earlier acquire version). ``(obsid, record)``."""
    obs = _obsid(store, n)
    files = {**{f"xti/event_uf/ni{obs}_0mpu{m}_uf.evt": f"unfiltered {m}".encode() for m in range(7)},
             **{f"xti/hk/ni{obs}_0mpu{m}.hk": f"housekeeping {m}".encode() for m in range(7)},
             f"auxil/ni{obs}.mkf": b"filter file", f"auxil/ni{obs}.att": b"attitude",
             f"auxil/ni{obs}.orb": b"orbit", f"auxil/ni{obs}.cat": b"catalog"}
    if cleaned:
        files[f"xti/event_cl/ni{obs}_0mpu7_cl.evt"] = b"cleaned events"
    record = seed(kind="raw", subject=obs, bucket="nicer",
                  files={k: base64.b64encode(v).decode("ascii") for k, v in files.items()})["record"]
    return obs, record


def test_nicer_spect_stores_what_nicerl3_spect_wrote_beside_the_cleaned_events(seed, store, nicerl3_spect,
                                                                               tmp_path):
    import storelib

    obs, l2 = _level2(seed, store, 1)
    result = NICER.nicer_spect(l2)

    [call] = nicerl3_spect()
    assert call["argv"] == [obs, "bkgmodeltype=scorpeon", "bkgformat=script", "outlang=python", "ufafile=NONE",
                            "clobber=YES"]
    assert call["batch"] == ["", "/dev/null"], "no console: HEASoft's batch settings"
    assert Path(call["cwd"]).name == "run" and not Path(call["cwd"]).exists(), "its own folder, removed"
    assert not Path(call["cwd"]).is_relative_to(tmp_path), "scratch lies in the temporary area"
    root = f"xti/event_cl/ni{obs}mpu7"
    assert result["made"] is True and result["obsid"] == obs and result["exit_code"] == 0
    assert result["files"] == sorted(f"{root}{s}" for s in ("_sr.pha", ".rmf", ".arf", "_sk.arf", "_bg.rmf",
                                                            "_bg.py", "_load.py"))
    record = result["record"]
    assert "Create PHA" in result["stdout"] and result["stdout"].splitlines()[-1] == (
        f"Stored the product db/nicer/{record['key']} version {record['version_id']}, 7 files.")
    assert record["bucket"] == "nicer" and record["key"].startswith(f"spect/{obs}/")
    [folder] = storelib.stage_in(record, tmp_path / "out")
    assert (folder / f"{root}_bg.py").read_text() == f'nicer_diagrmf = "{obs}/{root}_bg.rmf"\n'
    found = NICER.products(obs, str(folder))
    assert found["background"] == str(folder / f"{root}_bg.py")
    recipe = json.loads((folder / "recipe.json").read_text())["recipe"]
    assert recipe["inputs"] == [{k: l2[k] for k in ("store", "bucket", "key", "version_id")}]
    assert {k: recipe["settings"][k] for k in NICER.SETTINGS} == NICER.SETTINGS
    assert recipe["settings"]["heasoft"] and recipe["settings"]["nicer_caldb_index_sha256"] == (
        "1bc04b5291c26a46d918139138b992d2de976d6851d0893b0476b85bfbdfc6e6")  # sha256(b"index")

    again = NICER.nicer_spect(l2)
    assert again["made"] is False and again["record"] == record and again["files"] == result["files"]
    assert again["stdout"].startswith("The store already held the product")
    assert len(nicerl3_spect()) == 1, "the same recipe is answered from the store"


def test_a_failed_nicerl3_spect_names_its_status_and_stores_nothing(seed, store, nicerl3_spect, monkeypatch,
                                                                     tmp_path):
    obs, l2 = _level2(seed, store, 2)
    monkeypatch.setenv("STAND_IN_STATUS", "218")
    with pytest.raises(RuntimeError, match=f"nicerl3-spect {obs} ended with status 218:\nno good exposure"):
        NICER.nicer_spect(l2)
    assert [c["argv"][0] for c in nicerl3_spect()] == [obs]
    monkeypatch.delenv("STAND_IN_STATUS")
    assert NICER.nicer_spect(l2)["made"] is True, "the failed run stored nothing the next one could reuse"


def test_nicer_spect_refuses_a_product_holding_no_cleaned_events_before_running(seed, store, nicerl3_spect,
                                                                               tmp_path):
    obs, l2 = _level2(seed, store, 3)
    spect = NICER.nicer_spect(l2)["record"]   # its outputs: no cleaned events
    with pytest.raises(ValueError, match=f"{spect['key']} holds no cleaned event file"):
        NICER.nicer_spect(spect)
    assert len(nicerl3_spect()) == 1


def test_nicer_spect_refuses_an_archive_download_naming_nicer_l2_before_running(seed, store, nicerl3_spect):
    """An archive download, even one of an earlier acquire holding the archive's cleaned events, is never
    read for a spectrum: nicer_l2 makes the level-2 product nicer_spect reads."""
    obs, raw = _raw(seed, store, 4, cleaned=True)
    with pytest.raises(ValueError, match=r"is an archive download: reduce it with nicer_l2 first"):
        NICER.nicer_spect(raw)
    assert nicerl3_spect() == []


#: NICER 6643010101 (Cyg X-1, 2023-05): its cleaned events and filter file, the data set's files.
REAL = "6643010101"
#: The XSPEC session setup an analyst REPL in envs/xspec runs at its start.
BOOT = Path(__file__).resolve().parents[2] / "envs" / "xspec" / "boot.py"


def test_the_xspec_boot_fits_with_finite_difference_gradients():
    """The REPL's boot file switches XSPEC's analytic gradient off for every fit (DISABLE_ANALYTIC_GRAD)."""
    import runpy

    from xspec import Xset

    runpy.run_path(str(BOOT))
    assert dict(Xset.modelStrings).get("DISABLE_ANALYTIC_GRAD") == "yes", Xset.modelStrings


@pytest.mark.slow
@pytest.mark.data("nicer_6643010101")
def test_nicer_spect_and_load_data_fit_a_real_observation_with_the_scorpeon_model(seed, store, tmp_path,
                                                                                  monkeypatch, capfd):
    """The real nicerl3-spect on NICER 6643010101's cleaned events, its product loaded by load_data with the
    SCORPEON background model (XSPEC sources 98 and 99, the thread's low-energy freezes for 1-10 keV) and
    fitted with the source model: the background models evaluate (their apec plasma among them) and their
    free parameters are reported beside the source's, and the source model converges beside them."""
    import runpy

    from xspec import AllData, AllModels, Fit, Model

    from xspec_utils.lib import xspec_help

    runpy.run_path(str(BOOT))   # the session an analyst REPL in envs/xspec starts with
    monkeypatch.chdir(tmp_path)
    # The data set's cleaned events and filter file stand in for a level-2 product: 6643010101's archive
    # processing (2023) already carries what nicerl3-spect reads (FPM_SEL, SOLAR_PHI); the chain from an
    # archive download through nicer_l2 runs in test_nicer_l2_and_nicer_spect_reduce_an_old_processing.
    l2 = seed(data="nicer_6643010101", paths=[f"xti/event_cl/ni{REAL}_0mpu7_cl.evt", f"auxil/ni{REAL}.mkf"],
              bucket="nicer")["record"]
    made = NICER.nicer_spect(l2)
    assert made["obsid"] == REAL and f"xti/event_cl/ni{REAL}mpu7_bg.py" in made["files"], made
    assert "EXPOSURE: 4746.5" in made["stdout"]

    AllData.clear()
    AllModels.clear()
    capfd.readouterr()
    from xspec import Xset

    chatter, Xset.chatter = Xset.chatter, 10   # XSPEC names the statistic it applies at chatter 10
    indices = xspec_help.load_data({"NICER": [REAL], "STATE": "test"}, nicer=[made["record"]])
    Xset.chatter = chatter
    printed = capfd.readouterr()
    assert indices["NICER"] == {REAL: {"mpu7": [1]}}
    assert "The C-Statistic fit statistic will be applied to the specified spectra." in printed.out + printed.err
    assert "frozen below" not in printed.out, "the default range is the thread's 0.22-15 keV: nothing frozen"
    assert dict(AllModels.sources) == {98: "sky", 99: "nxb"}

    def frozen(group):
        sky, nxb = AllModels(group, "sky"), AllModels(group, "nxb")
        return {name: getattr(getattr(model, comp), param).frozen for name, model, comp, param in (
            ("noise", nxb, nxb.componentNames[1], "norm"), ("lhb_em", sky, sky.componentNames[0], "lhb_em"),
            ("gal_nh", sky, sky.componentNames[0], "gal_nh"), ("halo_em", sky, sky.componentNames[0], "halo_em"))}

    # A second NICER spectrum (the same one, group 2): its background script leaves group 1's values as they are.
    sky1 = AllModels(1, "sky")
    getattr(sky1, sky1.componentNames[0]).gal_nh.frozen = False
    before = frozen(1)
    found = NICER.products(REAL, str(Path(AllData(1).fileName).parents[2]))
    AllData(f"2:2 {found['pha']}")
    AllData(2).response = found["rmf"]
    AllData(2).response.arf = found["arf"]
    xspec_help.load_scorpeon(found["background"], 2, REAL)
    assert frozen(1) == before and AllModels(2, "nxb").componentNames == AllModels(1, "nxb").componentNames

    indices = xspec_help.load_data({"NICER": [REAL], "STATE": "test"}, nicer=[made["record"]],
                                   nicer_erange=[1.0, 10.0])
    assert frozen(1) == {"noise": True, "lhb_em": True, "gal_nh": True, "halo_em": True}, "1 keV and below ignored"

    Model("tbabs*(diskbb+nthcomp)")
    m = AllModels(1)
    m.TBabs.nH, m.diskbb.Tin, m.diskbb.norm, m.nthComp.Gamma, m.nthComp.norm = 0.7, 0.5, 1e4, 2.3, 5
    m.nthComp.kT_e.frozen = True
    Fit.nIterations = 100
    Fit.perform()
    printed = capfd.readouterr()
    assert "Cannot find any APEC files" not in printed.out + printed.err, "the sky model's apec has its data"
    free = xspec_help.free_parameters()["model"]["1"]
    assert "nxb:" + AllModels(1, "nxb").componentNames[0] + ".cor_norm" in free and "nthComp.Gamma" in free
    assert 0 < Fit.statistic < float("inf") and Fit.dof > 100
    print(f"FIT 6643010101 1-10 keV: C {Fit.statistic:.1f} / {Fit.dof}, Gamma {free['nthComp.Gamma']['value']:.4f} "
          f"+/- {free['nthComp.Gamma']['sigma']:.4f}, " + ", ".join(
              f"{k} {v['value']:.4g}" for k, v in free.items() if k.startswith(("nxb:", "sky:"))), file=sys.stderr)
    assert free["nthComp.Gamma"]["value"] != 2.3 and free["nthComp.Gamma"]["sigma"] > 0, \
        "the source model converges beside the free SCORPEON parameters"
    xspec_help.check_mark(indices)
    AllData.clear()
    AllModels.clear()


#: NICER 1133010132 (GX 339-4, 2018-02, 869 s): an archive download of an old processing (V003), whose
#: cleaned events lack FPM_SEL (nicerarf: "column INDEF not found") and whose filter file lacks SOLAR_PHI.
OLD = "1133010132"


@pytest.mark.slow
@pytest.mark.data("nicer_l2_raw")
def test_nicer_l2_and_nicer_spect_reduce_an_old_processing(seed, store, tmp_path, monkeypatch):
    """The real nicerl2 on 1133010132's unfiltered events, housekeeping and auxil/ files (read-only) writes
    cleaned events with the FPM_SEL extension and a filter file with SOLAR_PHI, the columns the archive's
    old processing lacks; the real nicerl3-spect on that level-2 product then makes the SCORPEON products."""
    from astropy.io import fits

    import storelib

    monkeypatch.chdir(tmp_path)
    folder = Path(os.environ["TOOLKIT_DATA_NICER_L2_RAW"])
    with fits.open(folder / f"auxil/ni{OLD}.mkf") as hdus:
        assert "SOLAR_PHI" not in hdus[1].columns.names, "the premise: the archive's filter file lacks it"
    paths = sorted(str(p.relative_to(folder)) for p in folder.rglob("*") if p.is_file())
    raw = seed(data="nicer_l2_raw", paths=paths, bucket="nicer")["record"]
    level2 = NICER.nicer_l2(raw)
    assert level2["made"] is True and level2["obsid"] == OLD, level2
    assert level2["files"] == [f"auxil/ni{OLD}.mkf", f"xti/event_cl/ni{OLD}_0mpu7_cl.evt"]
    [made] = storelib.stage_in(level2["record"], tmp_path / "l2")
    with fits.open(made / f"xti/event_cl/ni{OLD}_0mpu7_cl.evt") as hdus:
        assert "FPM_SEL" in [h.name for h in hdus]
    with fits.open(made / f"auxil/ni{OLD}.mkf") as hdus:
        assert "SOLAR_PHI" in hdus[1].columns.names

    spect = NICER.nicer_spect(level2["record"])
    assert spect["made"] is True and spect["exit_code"] == 0 and "EXPOSURE" in spect["stdout"], spect["stdout"]
    assert f"xti/event_cl/ni{OLD}mpu7_bg.py" in spect["files"]
