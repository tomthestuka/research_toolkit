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
import stat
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
    log = tmp_path / "calls.jsonl"
    caldb = tmp_path / "caldb"
    (caldb / "data/nicer/xti").mkdir(parents=True)
    (caldb / "data/nicer/xti/caldb.indx").write_bytes(b"index")
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("STAND_IN_LOG", str(log))
    monkeypatch.setenv("CALDB", str(caldb))
    monkeypatch.chdir(tmp_path)
    return lambda: [json.loads(line) for line in log.read_text().splitlines()] if log.exists() else []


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
    result = NICER.nicer_spect(raw, staged=str(tmp_path / "in"))

    [call] = nicerl3_spect()
    assert call["argv"] == [obs, "bkgmodeltype=scorpeon", "bkgformat=script", "outlang=python", "ufafile=NONE",
                            "clobber=YES"]
    assert call["batch"] == ["", "/dev/null"], "no console: HEASoft's batch settings"
    assert Path(call["cwd"]).parent == tmp_path and not Path(call["cwd"]).exists(), "its own folder, removed"
    root = f"xti/event_cl/ni{obs}mpu7"
    assert result["made"] is True and result["obsid"] == obs and result["exit_code"] == 0
    assert result["files"] == sorted(f"{root}{s}" for s in ("_sr.pha", ".rmf", ".arf", "_sk.arf", "_bg.rmf",
                                                            "_bg.py", "_load.py"))
    assert "Create PHA" in result["stdout"]
    record = result["record"]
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

    again = NICER.nicer_spect(raw, staged=str(tmp_path / "in"))
    assert again["made"] is False and again["record"] == record and again["files"] == result["files"]
    assert len(nicerl3_spect()) == 1, "the same recipe is answered from the store"


def test_a_failed_nicerl3_spect_names_its_status_and_stores_nothing(seed, store, nicerl3_spect, monkeypatch,
                                                                     tmp_path):
    obs, raw = _download(seed, store, 2)
    monkeypatch.setenv("STAND_IN_STATUS", "218")
    with pytest.raises(RuntimeError, match=f"nicerl3-spect {obs} ended with status 218:\nno good exposure"):
        NICER.nicer_spect(raw, staged=str(tmp_path / "in"))
    assert [c["argv"][0] for c in nicerl3_spect()] == [obs]


def test_nicer_spect_refuses_a_product_holding_no_cleaned_events_before_running(seed, store, nicerl3_spect,
                                                                               tmp_path):
    obs, raw = _download(seed, store, 3)
    spect = NICER.nicer_spect(raw, staged=str(tmp_path / "in"))["record"]   # its outputs: no cleaned events
    with pytest.raises(ValueError, match=f"{spect['key']} holds no cleaned event file"):
        NICER.nicer_spect(spect, staged=str(tmp_path / "in"))
    assert len(nicerl3_spect()) == 1


#: NICER 6643010101 (Cyg X-1, 2023-05): its cleaned events and filter file, the data set's files.
REAL = "6643010101"


@pytest.mark.slow
@pytest.mark.data("nicer_6643010101")
def test_nicer_spect_and_load_data_fit_a_real_observation_with_the_scorpeon_model(seed, store, tmp_path,
                                                                                  monkeypatch, capfd):
    """The real nicerl3-spect on NICER 6643010101's cleaned events, its product loaded by load_data with the
    SCORPEON background model (XSPEC sources 98 and 99, the thread's low-energy freezes for 1-10 keV) and
    fitted with the source model: the background models evaluate (their apec plasma among them) and their
    free parameters are reported beside the source's."""
    from xspec import AllData, AllModels, Fit, Model

    from xspec_utils.lib import xspec_help

    monkeypatch.chdir(tmp_path)
    raw = seed(data="nicer_6643010101", paths=[f"xti/event_cl/ni{REAL}_0mpu7_cl.evt", f"auxil/ni{REAL}.mkf"],
               bucket="nicer")["record"]
    made = NICER.nicer_spect(raw)
    assert made["obsid"] == REAL and f"xti/event_cl/ni{REAL}mpu7_bg.py" in made["files"], made
    assert "EXPOSURE: 4746.5" in made["stdout"]

    AllData.clear()
    AllModels.clear()
    capfd.readouterr()
    indices = xspec_help.load_data({"NICER": [REAL], "STATE": "test"}, nicer=[made["record"]])
    assert indices["NICER"] == {REAL: {"mpu7": [1]}}
    assert dict(AllModels.sources) == {98: "sky", 99: "nxb"}
    sky, nxb = AllModels(1, "sky"), AllModels(1, "nxb")
    frozen = {name: getattr(getattr(model, comp), param).frozen for name, model, comp, param in (
        ("noise", nxb, nxb.componentNames[1], "norm"), ("lhb_em", sky, sky.componentNames[0], "lhb_em"),
        ("gal_nh", sky, sky.componentNames[0], "gal_nh"), ("halo_em", sky, sky.componentNames[0], "halo_em"))}
    assert frozen == {"noise": True, "lhb_em": True, "gal_nh": True, "halo_em": True}, "1 keV and below ignored"

    Model("tbabs*(diskbb+nthcomp)")
    m = AllModels(1)
    m.TBabs.nH, m.diskbb.Tin, m.diskbb.norm, m.nthComp.Gamma, m.nthComp.norm = 0.7, 0.5, 1e4, 2.3, 5
    m.nthComp.kT_e.frozen = True
    Fit.statMethod = "pgstat"
    Fit.nIterations = 100
    Fit.perform()
    printed = capfd.readouterr()
    assert "Cannot find any APEC files" not in printed.out + printed.err, "the sky model's apec has its data"
    free = xspec_help.free_parameters()["model"]["1"]
    assert "nxb:" + nxb.componentNames[0] + ".cor_norm" in free and "nthComp.Gamma" in free
    assert free["nthComp.Gamma"]["sigma"] > 0, "the source model is fitted"
    xspec_help.check_mark(indices)
    AllData.clear()
    AllModels.clear()
