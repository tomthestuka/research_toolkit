"""nicer_spect stages a stored NICER download, runs nicerl3-spect as the SCORPEON threads run it (from the
folder holding the ObsID folder, with the SCORPEON model script in PyXspec form) and stores its outputs
at the paths nicerl3-spect gave them, once per recipe.

``nicerl3-spect`` is HEASoft's program, outside the code under test: these tests put a stand-in of it on
``PATH`` that checks what it is given and writes its outputs under their documented default names
beside the cleaned events (HEASoft help ``nicerl3-spect``). The real program runs in the slow data test.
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
assert (cl / f"ni{obs}_0mpu7_cl.evt").read_bytes() == b"cleaned events"
assert Path(obs, "auxil", f"ni{obs}.mkf").read_bytes() == b"filter file"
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


def _download(seed, store, n: int) -> tuple[str, dict]:
    """A NICER archive download of a test ObsID (its cleaned events, filter file and an archive product),
    seeded as a product of kind raw in the nicer bucket; ``(obsid, record)``."""
    obs = str(int(store["tag"], 16))[-9:].rjust(9, "0") + str(n)
    files = {f"xti/event_cl/ni{obs}_0mpu7_cl.evt": b"cleaned events", f"auxil/ni{obs}.mkf": b"filter file",
             f"auxil/ni{obs}.att": b"attitude", f"xti/products/ni{obs}mpu7_sr.pha": b"archive spectrum"}
    record = seed(kind="raw", subject=obs, bucket="nicer",
                  files={k: base64.b64encode(v).decode("ascii") for k, v in files.items()})["record"]
    return obs, record


def test_nicer_spect_stores_what_nicerl3_spect_wrote_beside_the_cleaned_events(seed, store, nicerl3_spect,
                                                                               tmp_path):
    import storelib

    obs, raw = _download(seed, store, 1)
    result = NICER.nicer_spect(raw)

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
    assert found["background"] == {"script": str(folder / f"{root}_bg.py")}
    recipe = json.loads((folder / "recipe.json").read_text())["recipe"]
    assert recipe["inputs"] == [{k: raw[k] for k in ("store", "bucket", "key", "version_id")}]
    assert {k: recipe["settings"][k] for k in NICER.SETTINGS} == NICER.SETTINGS
    assert recipe["settings"]["heasoft"] and recipe["settings"]["nicer_caldb_index_sha256"] == (
        "1bc04b5291c26a46d918139138b992d2de976d6851d0893b0476b85bfbdfc6e6")  # sha256(b"index")

    again = NICER.nicer_spect(raw)
    assert again["made"] is False and again["record"] == record and again["files"] == result["files"]
    assert again["stdout"].startswith("The store already held the product")
    assert len(nicerl3_spect()) == 1, "the same recipe is answered from the store"


def test_a_failed_nicerl3_spect_names_its_status_and_stores_nothing(seed, store, nicerl3_spect, monkeypatch,
                                                                     tmp_path):
    obs, raw = _download(seed, store, 2)
    monkeypatch.setenv("STAND_IN_STATUS", "218")
    with pytest.raises(RuntimeError, match=f"nicerl3-spect {obs} ended with status 218:\nno good exposure"):
        NICER.nicer_spect(raw)
    assert [c["argv"][0] for c in nicerl3_spect()] == [obs]
    monkeypatch.delenv("STAND_IN_STATUS")
    assert NICER.nicer_spect(raw)["made"] is True, "the failed run stored nothing the next one could reuse"


def test_nicer_spect_refuses_a_product_holding_no_cleaned_events_before_running(seed, store, nicerl3_spect,
                                                                               tmp_path):
    obs, raw = _download(seed, store, 3)
    spect = NICER.nicer_spect(raw)["record"]   # its outputs: no cleaned events
    with pytest.raises(ValueError, match=f"{spect['key']} holds no cleaned event file"):
        NICER.nicer_spect(spect)
    assert len(nicerl3_spect()) == 1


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
    raw = seed(data="nicer_6643010101", paths=[f"xti/event_cl/ni{REAL}_0mpu7_cl.evt", f"auxil/ni{REAL}.mkf"],
               bucket="nicer")["record"]
    made = NICER.nicer_spect(raw)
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
    xspec_help.load_scorpeon(found["background"]["script"], 2, REAL)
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
