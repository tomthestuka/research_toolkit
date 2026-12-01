"""What the xspec_utils tools write, and what they return for it.

Each tool writes under the output argument it is given (a folder of the test's own, apart from the
observation database, which stays read-only) and returns every file a report may cite under
``products`` (``{"path", "caption"}``) or ``figures``.
"""

from __future__ import annotations

import hashlib
import os
import runpy
import tempfile
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from xspec_utils.lib import xspec_help
from xspec_utils.skills import TOOL_MANIFEST, session

BOOT = Path(__file__).resolve().parents[2] / "envs" / "xspec" / "boot.py"


def _data(name: str) -> Path:
    """The folder of a data set the ``data("<name>")`` tests read (root ``conftest.py``)."""
    variable = f"TOOLKIT_DATA_{name.upper()}"
    return Path(os.environ.get(variable) or f"<{variable} unset>")


IXPE_ROOT = _data("cygx1_ixpe")  # Cyg X-1's IXPE observations
IXPE_OBS = "01002901"  # its PHA headers name responses of the human astropy environment's ixpeobssim
NUSTAR = _data("cygx1_nustar") / "30702017002" / "products"  # Cyg X-1's NuSTAR observations
SPECTRUM = NUSTAR / "nu30702017002A01_sr_grp.pha"  # RESPFILE absolute; ANCRFILE, BACKFILE relative
EDGES = [4.0, 10.0, 20.0, 50.0]


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


#: What the runtime reads as the call's protocol, never as a returned value.
PROTOCOL = {"stdout", "stderr", "exit_code", "figures", "products"}


def _covered(tool: str, result: dict) -> None:
    """Every key ``tool`` returned has a role its manifest ``returns`` declares (a top-level pattern)."""
    declared = {p.split("/")[1] for p in TOOL_MANIFEST[f"research_toolkit.xspec_utils.{tool}"]["returns"]
                if p.startswith("/")}
    assert set(result) - PROTOCOL <= declared, f"{tool} returns keys with no declared role"


def _stored_spectra(seed, obs: str) -> dict:
    """The Stokes I/Q/U spectra of IXPE ``obs`` (a few hundred kB), seeded as a synthetic product of kind
    pha; its record, as load_data takes it."""
    import base64

    files = sorted((IXPE_ROOT / obs / "event_l2").glob(f"ixpe{obs}_det*_pha1*.fits"))
    assert files, f"fixture precondition: no spectra of {obs}"
    return seed(kind="pha", subject=obs, bucket="ixpe",
                files={f.name: base64.b64encode(f.read_bytes()).decode("ascii") for f in files})["record"]


@pytest.fixture
def out(tmp_path: Path) -> Path:
    folder = tmp_path / "out"
    folder.mkdir()
    return folder


def _synthetic_pha(folder: Path, **keys: str) -> Path:
    """A ten-channel PHA (1-11 keV, 1 keV channels) and its RMF's EBOUNDS, in ``folder``."""
    lo = np.arange(1.0, 11.0)
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns([
        fits.Column(name="CHANNEL", format="J", array=np.arange(1, 11)),
        fits.Column(name="E_MIN", format="E", array=lo),
        fits.Column(name="E_MAX", format="E", array=lo + 1.0),
    ], name="EBOUNDS")]).writeto(folder / "resp.rmf")
    spectrum = fits.BinTableHDU.from_columns([
        fits.Column(name="CHANNEL", format="J", array=np.arange(1, 11)),
        fits.Column(name="COUNTS", format="J", array=np.full(10, 5)),
    ], name="SPECTRUM")
    for key, value in keys.items():
        spectrum.header[key] = value
    path = folder / "src.pha"
    fits.HDUList([fits.PrimaryHDU(), spectrum]).writeto(path)
    return path


def test_group_pha_groups_and_resolves_only_names_found_next_to_the_input(tmp_path, out):
    data = tmp_path / "data"
    data.mkdir()
    infile = _synthetic_pha(data, RESPFILE="resp.rmf", ANCRFILE="none", BACKFILE="missing_bk.pha")
    before = _sha(infile)

    outfile = out / "grouped.pha"
    result = xspec_help.group_pha_file(str(infile), str(outfile), [2.0, 5.0, 9.0])

    assert result["exit_code"] == 0
    assert result["products"] == [{"path": str(outfile), "caption": result["products"][0]["caption"]}]
    assert result["products"][0]["caption"]
    assert sorted(p.name for p in out.iterdir()) == ["grouped.pha"]
    assert _sha(infile) == before
    with fits.open(outfile) as hdul:
        spectrum = hdul["SPECTRUM"]
        # Channel midpoints 2.5-4.5 keV and 5.5-8.5 keV: one group per pair of edges.
        assert spectrum.data["GROUPING"].tolist() == [0, 1, -1, -1, 1, -1, -1, -1, 0, 0]
        header = spectrum.header
    assert header["RESPFILE"] == str(data / "resp.rmf")
    assert header["ANCRFILE"] == "none"
    assert header["BACKFILE"] == "missing_bk.pha"  # names no file next to the input: left as written


def test_group_pha_refuses_a_record_that_names_no_product_before_reading_the_store(out):
    one_file = {"store": "db", "bucket": "ixpe", "key": "pha/01002901/abcd1234/src.pha", "version_id": "v"}
    with pytest.raises(ValueError, match="pass the record of a product"):
        xspec_help.group_pha(one_file, "src.pha", str(out / "grouped.pha"), [2.0, 5.0, 9.0])
    assert not any(out.iterdir())


def test_group_pha_groups_a_file_of_a_stored_product(seed, store, tmp_path, out):
    """The product is staged from the store and its member grouped; a response named relative to the member
    is found next to it in the product."""
    import base64

    made = tmp_path / "made"
    made.mkdir()
    _synthetic_pha(made, RESPFILE="resp.rmf", ANCRFILE="none")
    files = {f"spectra/{p.name}": base64.b64encode(p.read_bytes()).decode("ascii") for p in made.iterdir()}
    record = seed(kind="pha", subject="9" + str(int(store["tag"], 16))[:7], bucket="ixpe", files=files)["record"]

    result = xspec_help.group_pha(record, "spectra/src.pha", str(out / "grouped.pha"), [2.0, 5.0, 9.0])
    assert [p["path"] for p in result["products"]] == [str(out / "grouped.pha")]
    with fits.open(out / "grouped.pha") as hdul:
        assert hdul["SPECTRUM"].data["GROUPING"].tolist() == [0, 1, -1, -1, 1, -1, -1, -1, 0, 0]
        respfile = Path(hdul["SPECTRUM"].header["RESPFILE"])
    staged = respfile.parents[5]   # <staged>/ixpe/pha/<subject>/<hash>/spectra/resp.rmf
    assert respfile.name == "resp.rmf" and staged.name.startswith("group_pha-staged-") and respfile.is_file()
    assert staged.parent == Path(tempfile.gettempdir()), "staged in the temporary area, kept for the copy"
    (respfile.parent / "planted.pha").write_bytes((made / "src.pha").read_bytes())
    for member in ("spectra/missing.pha", "../recipe.json", "/etc/passwd", "recipe.json", "spectra/planted.pha",
                   "spectra"):
        with pytest.raises(ValueError, match="is no file of the product") as excinfo:
            xspec_help.group_pha(record, member, str(out / "again.pha"), [2.0, 5.0, 9.0], staged=str(staged))
        assert "spectra/src.pha" in str(excinfo.value)


# A response path ixpeobssim wrote into the data set's PHA files from a pip --user install since removed.
GONE_RMF = ("/grad/fzhou/.local/lib/python3.13/site-packages/ixpeobssim/caldb/ixpe/gpd/cpf/rmf/"
            "ixpe_d1_obssim_alpha075_v012.rmf")


def test_a_response_under_a_removed_ixpeobssim_is_read_from_the_installed_one(tmp_path, out):
    import ixpeobssim

    assert not Path(GONE_RMF).exists()
    installed = Path(ixpeobssim.IXPEOBSSIM_CALDB) / "ixpe/gpd/cpf/rmf/ixpe_d1_obssim_alpha075_v012.rmf"
    assert xspec_help.resolve_response(GONE_RMF) == str(installed)
    # A name under another ixpeobssim CALDB is read from the installed one even when it exists.
    other = tmp_path / "env" / "ixpeobssim" / "caldb" / "ixpe/gpd/cpf/rmf/ixpe_d1_obssim_alpha075_v012.rmf"
    other.parent.mkdir(parents=True)
    other.write_bytes(b"")
    assert xspec_help.resolve_response(str(other)) == str(installed)
    assert xspec_help.resolve_response(str(installed)) == str(installed)
    alias = os.path.realpath(installed)  # the installed file under another spelling: kept as named
    assert xspec_help.resolve_response(alias) == alias
    assert xspec_help.resolve_response(GONE_RMF.replace("caldb/", "caldb//")) == str(installed)
    for kept in ("none", "", "resp.rmf", str(tmp_path / "nu30702017002A01_sr.rmf")):
        assert xspec_help.resolve_response(kept) == kept
    missing = GONE_RMF.replace("v012", "v999")
    with pytest.raises(FileNotFoundError) as excinfo:
        xspec_help.resolve_response(missing)
    assert missing in str(excinfo.value) and str(installed).replace("v012", "v999") in str(excinfo.value)

    with fits.open(installed) as rmf:
        n = len(rmf["EBOUNDS"].data)
    spectrum = fits.BinTableHDU.from_columns([
        fits.Column(name="CHANNEL", format="J", array=np.arange(n)),
        fits.Column(name="COUNTS", format="J", array=np.ones(n, dtype=int)),
    ], name="SPECTRUM")
    spectrum.header["RESPFILE"] = GONE_RMF
    infile = tmp_path / "src.pha"
    fits.HDUList([fits.PrimaryHDU(), spectrum]).writeto(infile)

    result = xspec_help.group_pha_file(str(infile), str(out / "grouped.pha"), [2.0, 4.0, 8.0])
    assert fits.getheader(out / "grouped.pha", "SPECTRUM")["RESPFILE"] == str(installed)
    assert "src.pha RESPFILE: ixpe/gpd/cpf/rmf/ixpe_d1_obssim_alpha075_v012.rmf" in result["stdout"]
    assert ixpeobssim.IXPEOBSSIM_CALDB in result["stdout"]
    assert fits.getheader(infile, "SPECTRUM")["RESPFILE"] == GONE_RMF


@pytest.fixture(scope="module")
def xspec_session():
    """XSPEC as the environment's REPL boot file sets it up (session options, local models)."""
    runpy.run_path(str(BOOT))
    from xspec import AllData, AllModels

    yield AllData
    AllData.clear()
    AllModels.clear()


@pytest.fixture
def nustar_session(xspec_session):
    """One NuSTAR FPMA spectrum in a cleared XSPEC session."""
    from xspec import AllData, AllModels

    AllData.clear()
    AllModels.clear()
    AllData(f"1:1 {SPECTRUM}")
    spectrum = AllData(1)
    spectrum.background = str(SPECTRUM.with_name("nu30702017002A01_bk.pha"))
    spectrum.response = str(SPECTRUM.with_name("nu30702017002A01_sr.rmf"))
    spectrum.response.arf = str(SPECTRUM.with_name("nu30702017002A01_sr.arf"))
    spectrum.ignore("**-4.0 50.0-**")
    return {"NuSTAR": {"30702017002": {"FPMA": [1]}}, "mark": xspec_help.session_mark()}


@pytest.fixture
def fake_session(xspec_session, tmp_path):
    """One faked spectrum (XSPEC's dummy response, ``fakeit``) of ``tbabs*powerlaw`` with ``nH`` frozen, at an
    absolute path, and its indices as load_data returns them (the mark of the session)."""
    from xspec import AllData, AllModels, FakeitSettings, Model

    AllData.clear()
    AllModels.clear()
    AllData.dummyrsp(1.0, 10.0, 50)
    model = Model("tbabs*powerlaw")
    AllData.fakeit(1, FakeitSettings(fileName=str(tmp_path / "fake.pha"), exposure="100000"), applyStats=True)
    model.TBabs.nH.frozen = True
    yield {"FAKE": {"0": {"det": [1]}}, "mark": xspec_help.session_mark()}
    AllData.clear()
    AllModels.clear()


def test_a_session_tool_runs_only_on_the_data_its_indices_name(fake_session):
    """The mark load_data returns is checked against the session: indices without it, or with the mark of
    other data, are refused before anything runs."""
    from xspec import AllData

    xspec_help.check_mark(fake_session)
    for indices in ({}, {"NuSTAR": {}}, None, {"mark": ""}):
        with pytest.raises(ValueError, match="pass the indices load_data returned"):
            xspec_help.check_mark(indices)
    AllData(1).ignore("1-10")  # other noticed channels: other data than the indices name
    for call in (lambda: session.xspec_status(fake_session), lambda: session.run_fit(fake_session, n_iterations=5)):
        with pytest.raises(ValueError, match="no longer holds the data"):
            call()


def test_the_mark_names_the_data_the_session_holds(fake_session, tmp_path):
    from xspec import AllData, AllModels, Fit

    mark = fake_session["mark"]
    Fit.perform()
    assert xspec_help.session_mark() == mark  # a fit changes the model, never the data
    AllData(1).ignore("1-10")
    assert xspec_help.session_mark() != mark
    path = tmp_path / "fake.pha"
    with fits.open(path) as hdul:  # the same file, other bytes
        hdul.writeto(tmp_path / "other.pha")
    with fits.open(tmp_path / "other.pha", mode="update") as hdul:
        hdul["SPECTRUM"].data["COUNTS"][0] += 1
    AllData.clear()
    AllModels.clear()
    AllData(f"1:1 {path}")
    reloaded = xspec_help.session_mark()
    AllData.clear()
    AllData(f"1:1 {tmp_path / 'other.pha'}")
    assert xspec_help.session_mark() != reloaded
    AllData.clear()
    assert xspec_help.session_mark() not in (mark, reloaded)


def test_run_fit_and_xspec_status_return_the_free_parameters_and_the_counts(fake_session):
    fit = session.run_fit(fake_session, n_iterations=20)
    _covered("run_fit", fit)
    # nH is frozen: only the power law's two parameters are free, each with its sigma.
    assert set(fit["free"]["model"]["1"]) == {"powerlaw.PhoIndex", "powerlaw.norm"} and fit["free"]["response"] == {}
    assert all(set(v) == {"value", "sigma"} and v["sigma"] > 0 for v in fit["free"]["model"]["1"].values())
    assert fit["free"] == xspec_help.free_parameters()
    for name, value in fit["free"]["model"]["1"].items():
        assert f"data group 1 {name} = {value['value']} +/- {value['sigma']}" in fit["stdout"]
    status = session.xspec_status(fake_session)
    _covered("xspec_status", status)
    assert (status["n_spectra"], status["n_groups"]) == (1, 1) and status["fit_stat"] == fit["fit_stat"]


def test_a_linked_parameter_is_not_free(fake_session, tmp_path):
    from xspec import AllData, AllModels, Model

    AllData.clear()
    AllModels.clear()
    AllData(f"1:1 {tmp_path / 'fake.pha'} 2:2 {tmp_path / 'fake.pha'}")  # two data groups
    AllData.dummyrsp(1.0, 10.0, 50)
    Model("tbabs*powerlaw")  # the second group's parameters linked to the first's
    second = AllModels(2)
    assert second.powerlaw.PhoIndex.link
    assert "2" not in xspec_help.free_parameters()["model"]
    second.powerlaw.norm.link = ""
    assert set(xspec_help.free_parameters()["model"]["2"]) == {"powerlaw.norm"}


def test_a_start_that_leaves_out_a_parameter_is_refused_before_the_fit(fake_session):
    start = {group: dict(names) for group, names in xspec_help.TBFEO_HSS_START.items()}
    del start["group1"]["TBfeo.nH"]
    del start["other_groups"]
    with pytest.raises(ValueError, match=r"missing group1: TBfeo.nH; other_groups: constant.factor, plabs.index"):
        xspec_help.fit_tbfeo_plabs_polconst_diskbb_polconst_relxillCp(fake_session, start=start)


class _Recorder:
    """A stand-in for a PyXspec model (the model library lies outside the code under test): it records
    each attribute set as ``(path, value)``."""

    def __init__(self, ops, path=""):
        object.__setattr__(self, "_ops", ops)
        object.__setattr__(self, "_path", path)

    def __getattr__(self, name):
        return _Recorder(self._ops, f"{self._path}.{name}".lstrip("."))

    def __setattr__(self, name, value):
        self._ops.append((f"{self._path}.{name}", value))


def test_set_start_sets_each_value_before_its_flag_and_unlinks_first():
    ops = []
    xspec_help.set_start(_Recorder(ops), {"a.x": {"values": 1.5, "frozen": True},
                                          "b.y": {"values": [1, 0.1, 0, 0, 2, 3], "frozen": False}, "c.z": {}},
                         unlink=True)
    assert ops == [("a.x.link", ""), ("a.x", 1.5), ("a.x.frozen", True),
                   ("b.y.link", ""), ("b.y.values", [1, 0.1, 0, 0, 2, 3]), ("b.y.frozen", False), ("c.z.link", "")]


@pytest.mark.slow
@pytest.mark.data("cygx1_nustar")
def test_a_grouped_nustar_copy_loads_from_another_folder(xspec_session, out, tmp_path, monkeypatch):
    from xspec import AllData, AllModels

    outfile = out / "grouped.pha"
    xspec_help.group_pha_file(str(SPECTRUM), str(outfile), EDGES)
    with fits.open(SPECTRUM) as hdul:
        original = hdul["SPECTRUM"].header
    AllData.clear()
    AllModels.clear()
    monkeypatch.chdir(tmp_path)  # neither the input's folder nor the copy's
    AllData(f"1:1 {outfile}")
    spectrum = AllData(1)
    assert spectrum.background.fileName == str(NUSTAR / original["BACKFILE"])
    assert spectrum.response.arf == str(NUSTAR / original["ANCRFILE"])
    AllData.clear()


@pytest.mark.slow
@pytest.mark.data("cygx1_nustar")
def test_run_fit_and_plot_fit_return_what_they_write(nustar_session, out):
    from xspec import Model

    Model("tbabs*powerlaw")
    log = out / "run_fit.log"
    fit = session.run_fit(nustar_session, n_iterations=20, log_path=str(log))
    assert fit["exit_code"] == 0
    _covered("run_fit", fit)
    assert set(fit["free"]["model"]["1"]) == {"TBabs.nH", "powerlaw.PhoIndex", "powerlaw.norm"}
    assert [p["path"] for p in fit["products"]] == [str(log)]
    assert log.stat().st_size > 0
    assert str(fit["fit_stat"]) in fit["stdout"] and str(fit["stat_per_dof"]) in fit["stdout"]

    plot = session.plot_fit(nustar_session, save_path=str(out / "fit"))  # a name with no extension
    png = out / "fit.png"
    assert plot["exit_code"] == 0
    assert [f["path"] for f in plot["figures"]] == [str(png)]
    assert plot["figures"][0]["sha256"] == _sha(png)
    assert sorted(p.name for p in out.iterdir()) == ["fit.png", "run_fit.log"]


@pytest.mark.slow
@pytest.mark.data("cygx1_nustar")
def test_a_changed_noticed_range_leaves_earlier_indices_refused(nustar_session, out):
    from xspec import AllData, Model

    Model("tbabs*powerlaw")
    AllData(1).ignore("**-5.0")  # the noticed channels changed: other data than the indices name
    with pytest.raises(ValueError, match="call load_data again"):
        session.run_fit(nustar_session, n_iterations=5)
    with pytest.raises(ValueError, match="call load_data again"):
        session.plot_fit(nustar_session, save_path=str(out / "fit.png"))
    assert not any(out.iterdir())


@pytest.mark.slow
@pytest.mark.data("cygx1_nustar")
def test_fit_tbfeo_hss_returns_its_log(nustar_session, out, capfd):
    log = out / "fit_tbfeo_hss.log"
    capfd.readouterr()
    result = xspec_help.fit_tbfeo_plabs_polconst_diskbb_polconst_relxillCp(
        nustar_session, log_path=str(log))
    assert result["exit_code"] == 0
    assert [p["path"] for p in result["products"]] == [str(log)]
    assert str(SPECTRUM) in log.read_text()  # the audit block heads the log
    assert str(result["fit_stat"]) in result["stdout"]
    assert sorted(p.name for p in out.iterdir()) == ["fit_tbfeo_hss.log"]
    # The start the manifest declares is the one set: TBfeo.nH frozen at 0.40, so it is not free.
    from xspec import AllModels

    assert AllModels(1).TBfeo.nH.values[0] == pytest.approx(0.40) and AllModels(1).TBfeo.nH.frozen
    _covered("fit_tbfeo_hss", result)
    assert result["free"] == xspec_help.free_parameters() and "TBfeo.nH" not in result["free"]["model"]["1"]
    assert "polconst.psi" in result["free"]["model"]["1"]
    # The model and fit summary went to the log only: the console (the call's $stdout, declared
    # measured) holds no parameter table with the start's frozen values.
    console = capfd.readouterr().out
    assert "frozen" in log.read_text() and "frozen" not in console


@pytest.mark.slow
@pytest.mark.data("cygx1_ixpe")
def test_plot_iqu_returns_one_figure_per_du(xspec_session, seed, out, tmp_path, capsys):
    import ixpeobssim
    from xspec import AllData, Model

    indices = xspec_help.load_data({"IXPE": [IXPE_OBS], "STATE": "test"}, ixpe=_stored_spectra(seed, IXPE_OBS))
    # Responses that exist where the headers name them are read from the installed CALDB too.
    pha = IXPE_ROOT / IXPE_OBS / "event_l2"
    named = fits.getheader(next(pha.glob("*_det1_*_src_pha1.fits")), "SPECTRUM")["RESPFILE"]
    assert Path(named).is_file(), f"fixture precondition: {named}, which {IXPE_OBS}'s header names, is gone"
    assert not named.startswith(ixpeobssim.IXPEOBSSIM_CALDB)
    assert AllData(1).response.rmf.startswith(ixpeobssim.IXPEOBSSIM_CALDB)
    assert capsys.readouterr().out.count("Response: ") == 18
    Model("polconst*powerlaw")
    session.run_fit(indices, n_iterations=10)
    result = session.plot_iqu(indices, save_path_prefix=str(out / "iqu.png"))
    assert result["exit_code"] == 0
    paths = [out / f"iqu_DU{n}.png" for n in (1, 2, 3)]
    assert [f["path"] for f in result["figures"]] == [str(p) for p in paths]
    assert [f["sha256"] for f in result["figures"]] == [_sha(p) for p in paths]
    assert sorted(p.name for p in out.iterdir()) == [p.name for p in paths]


@pytest.mark.slow
@pytest.mark.data("cygx1_ixpe")
def test_load_data_reads_ixpe_responses_from_the_installed_ixpeobssim(xspec_session, seed, tmp_path, capsys):
    import ixpeobssim
    from xspec import AllData

    obs = "02008201"  # its PHA headers name responses under the removed install
    pha = IXPE_ROOT / obs / "event_l2" / f"ixpe{obs}_det1_evt2_v01_rej_src_pha1.fits"
    assert fits.getheader(pha, "SPECTRUM")["RESPFILE"].startswith("/grad/fzhou/.local/")
    indices = xspec_help.load_data({"IXPE": [obs], "STATE": "test"}, ixpe=_stored_spectra(seed, obs))
    printed = capsys.readouterr().out

    assert AllData.nSpectra == 9
    assert set(indices) == {"IXPE", "mark"} and indices["mark"] == xspec_help.session_mark()
    _covered("load_data", indices)
    caldb = ixpeobssim.IXPEOBSSIM_CALDB
    for du in ("DU1", "DU2", "DU3"):
        for index in indices["IXPE"][obs][du]:
            response = AllData(index).response
            assert response.rmf.startswith(caldb) and Path(response.rmf).is_file()
            assert response.arf.startswith(caldb) and Path(response.arf).is_file()
    assert printed.count("Response: ") == 18  # RESPFILE and ANCRFILE of 9 spectra
    assert f"{pha.name} RESPFILE: {Path(AllData(1).response.rmf).relative_to(caldb)}" in printed


@pytest.mark.slow
@pytest.mark.data("cygx1_ixpe")
def test_sum_counts_reads_ixpe_responses_from_the_installed_ixpeobssim(xspec_session, capsys):
    import ixpeobssim
    from xspec import AllData

    from xspec_utils.lib import red_ixpe

    obs = "02008201"
    folder = IXPE_ROOT / obs / "event_l2"
    src = [str(p) for p in sorted(folder.glob(f"ixpe{obs}_det*_evt2_v01_rej_src_pha1.fits"))]
    bkg = [str(p) for p in sorted(folder.glob(f"ixpe{obs}_det*_evt2_v01_rej_bkg_pha1.fits"))]
    rate, err = red_ixpe._sum_counts(obs, src, bkg, (2.0, 8.0))
    printed = capsys.readouterr().out
    assert AllData.nSpectra == 3
    for index in (1, 2, 3):
        assert AllData(index).response.rmf.startswith(ixpeobssim.IXPEOBSSIM_CALDB)
    assert printed.count("Response: ") == 6
    # Every loaded spectrum counts, the last one too.
    assert rate == pytest.approx(sum(AllData(index).rate[0] for index in (1, 2, 3)), rel=1e-12)
    # The error from the files themselves: each noticed channel's STAT_ERR, source plus background
    # scaled by BACKSCAL, added in quadrature over the three spectra.
    variance = 0.0
    for index, (s, b) in enumerate(zip(src, bkg), start=1):
        rows = np.asarray(AllData(index).noticed) - 1  # 1-based channel numbers
        with fits.open(s) as hs, fits.open(b) as hb:
            scale = hs["SPECTRUM"].header["BACKSCAL"] / hb["SPECTRUM"].header["BACKSCAL"]
            variance += (hs["SPECTRUM"].data["STAT_ERR"][rows] ** 2).sum()
            variance += scale ** 2 * (hb["SPECTRUM"].data["STAT_ERR"][rows] ** 2).sum()
    assert err == pytest.approx(variance ** 0.5, rel=1e-6)


@pytest.mark.slow
@pytest.mark.data("cygx1_ixpe")
def test_a_spectrum_missing_only_its_arf_keeps_its_rmf(xspec_session, tmp_path):
    import ixpeobssim
    from xspec import AllData

    pha = IXPE_ROOT / "02008201" / "event_l2" / "ixpe02008201_det1_evt2_v01_rej_src_pha1.fits"
    rmf = str(Path(ixpeobssim.IXPEOBSSIM_CALDB) / "ixpe/gpd/cpf/rmf/ixpe_d1_obssim_alpha075_v012.rmf")
    copy = tmp_path / pha.name
    with fits.open(pha) as hdul:
        hdul["SPECTRUM"].header["RESPFILE"] = rmf  # a response that exists; ANCRFILE stays gone
        hdul.writeto(copy)
    AllData.clear()
    AllData(f"1:1 {copy}")
    lines = xspec_help.assign_responses(1, str(copy))
    assert len(lines) == 1 and f"{copy.name} ANCRFILE: " in lines[0]
    assert AllData(1).response.rmf == rmf
    assert AllData(1).response.arf.startswith(ixpeobssim.IXPEOBSSIM_CALDB)
    AllData.clear()


@pytest.mark.slow
@pytest.mark.data("cygx1_ixpe")
def test_audit_paths_labels_each_rate(xspec_session, capsys):
    from xspec import AllData, AllModels, Model

    pha = IXPE_ROOT / "02008201" / "event_l2" / "ixpe02008201_det1_evt2_v01_rej_src_pha1.fits"
    bkg = pha.with_name(pha.name.replace("_src_", "_bkg_"))
    AllData.clear()
    AllModels.clear()
    AllData(f"1:1 {pha}")
    AllData(1).background = str(bkg)
    xspec_help.assign_responses(1, str(pha))
    AllData(1).ignore("**-2.0 8.0-**")
    capsys.readouterr()
    xspec_help.audit_paths()
    before_model = capsys.readouterr().out  # no model defined: no model rate
    Model("powerlaw")
    xspec_help.audit_paths()
    printed = capsys.readouterr().out

    # Each rate from the files and the model themselves, over the noticed channels.
    rows = np.asarray(AllData(1).noticed) - 1
    with fits.open(pha) as hs, fits.open(bkg) as hb:
        src, back = hs["SPECTRUM"], hb["SPECTRUM"]
        scale = src.header["BACKSCAL"] / back.header["BACKSCAL"]
        total = src.data["RATE"][rows].sum()
        net = total - scale * back.data["RATE"][rows].sum()
        sigma = ((src.data["STAT_ERR"][rows] ** 2).sum()
                 + scale ** 2 * (back.data["STAT_ERR"][rows] ** 2).sum()) ** 0.5
    model = float(np.sum(AllModels(1).folded(1)))
    assert f"Rate: net={net:.4g} ± {sigma:.4g} cts/s  (total={total:.4g})\n" in before_model + "\n"
    assert f"Rate: net={net:.4g} ± {sigma:.4g} cts/s  (total={total:.4g}, current model={model:.4g})" in printed
    AllData.clear()
    AllModels.clear()


def _mtimes(folder: Path) -> dict[str, int]:
    return {p.name: p.lstat().st_mtime_ns for p in folder.iterdir()}


def _linked(sources: list[str], folder: Path) -> list[str]:
    """The inputs linked into a folder of the test's own, so a write beside an input lands there."""
    folder.mkdir(parents=True, exist_ok=True)
    for source in sources:
        (folder / Path(source).name).symlink_to(Path(source).resolve())
    return [str(folder / Path(s).name) for s in sources]


@pytest.mark.slow
@pytest.mark.data("cygx1_nustar")
def test_run_extraction_writes_regions_and_png_to_its_folder(tmp_path, out):
    from xspec_utils.lib import find_src

    source = str(_data("cygx1_nustar") / "30702017002" / "event_cl" / "nu30702017002A01_cl.evt")
    evt = Path(_linked([source], tmp_path / "event_cl")[0])
    before = _mtimes(evt.parent)
    result = find_src.run_extraction(str(evt), str(out), 1.0, 2.0, 3.0)

    assert result["exit_code"] == 0
    assert [p["path"] for p in result["products"]] == [str(out / "src.reg"), str(out / "bkg.reg")]
    assert [f["path"] for f in result["figures"]] == [str(out / "verify.png")]
    assert result["figures"][0]["sha256"] == _sha(out / "verify.png")
    assert sorted(p.name for p in out.iterdir()) == ["bkg.reg", "src.reg", "verify.png"]
    assert f"circle({result['ra']:.6f}, {result['dec']:.6f}, 60.00\")" in (out / "src.reg").read_text()
    assert _mtimes(evt.parent) == before


IXPE_PCUBE_OBS = "02008201"


def _rej_events(root: Path, obs: str) -> list[str]:
    return [str(p) for p in sorted((root / obs / "event_l2").glob(f"ixpe{obs}_det*_evt2_v01_rej.fits"))]


@pytest.mark.slow
@pytest.mark.data("cygx1_ixpe")
def test_pcube_writes_every_file_under_its_folder(tmp_path, out):
    from xspec_utils.lib import red_ixpe, src_pos

    obs = IXPE_PCUBE_OBS
    events = _linked(_rej_events(IXPE_ROOT, obs), tmp_path / obs / "event_l2")
    before = _mtimes(tmp_path / obs / "event_l2")
    ra, dec = src_pos.SRC_COORD[obs]
    products: list = []
    src, _bkg = red_ixpe.pcube(obs, events, ebinning=[2.0, 4.0, 8.0], src_rad=1.0, bkg_inner_rad=2.5,
                               bkg_outer_rad=5.0, ra=float(ra), dec=float(dec), irf_date="20230101",
                               outdir=str(out), products=products)

    assert _mtimes(tmp_path / obs / "event_l2") == before
    assert len(products) == 12 and all(set(p) == {"path", "caption"} and p["caption"] for p in products)
    assert {Path(p["path"]).parent for p in products} == {out}
    assert all(Path(p["path"]).is_file() and not Path(p["path"]).is_symlink() for p in products)
    links = [out / Path(e).name for e in events]
    assert all(link.is_symlink() and link.resolve() == Path(e).resolve() for link, e in zip(links, events))
    # Every file in the folder is a link to an input or one the call declares.
    assert {p for p in out.iterdir() if not p.is_symlink()} == {Path(q["path"]) for q in products}

    reread: list = []
    again, _ = red_ixpe.pcube(obs, events, changes=False, outdir=str(out), products=reread)
    assert {q["path"] for q in reread} <= {q["path"] for q in products} and len(reread) == 6
    assert np.allclose(again.PD, src.PD)

    empty = tmp_path / "empty"
    with pytest.raises(FileNotFoundError, match="earlier call"):
        red_ixpe.pcube(obs, events, changes=False, outdir=str(empty))
    assert not empty.exists()


@pytest.mark.slow
@pytest.mark.data("cygx1_ixpe")
def test_pha_writes_its_spectra_into_its_folder_and_only_reads_its_inputs(tmp_path, out):
    from xspec_utils.lib import red_ixpe, src_pos

    obs = IXPE_PCUBE_OBS
    events = _rej_events(IXPE_ROOT, obs)
    real = _mtimes(IXPE_ROOT / obs / "event_l2")
    ra, dec = src_pos.SRC_COORD[obs]
    products: list = []
    src, bkg = red_ixpe.pha(obs, events, src_rad=1.0, bkg_inner_rad=2.5, bkg_outer_rad=5.0, ra=float(ra),
                            dec=float(dec), irf_date="20230101", outdir=str(out), products=products)

    assert len(src) == len(bkg) == 3 and all(Path(p).parent == out and Path(p).is_file() for p in src + bkg)
    assert (src, bkg) == red_ixpe.spectra(str(out), obs)
    assert len(products) == 18 and {Path(p["path"]).parent for p in products} == {out}
    assert all(Path(p["path"]).is_file() and p["caption"] for p in products)
    assert {red_ixpe.get_pha_q(f) for f in src} <= {p["path"] for p in products}
    # Every file in the folder is a link to an input, a selected event list, or a spectrum it declares.
    written = {p for p in out.iterdir() if not p.is_symlink()}
    assert {Path(p["path"]) for p in products} <= written
    assert all(p.name.endswith(("_src.fits", "_bkg.fits")) for p in written - {Path(q["path"]) for q in products})
    assert _mtimes(IXPE_ROOT / obs / "event_l2") == real


@pytest.mark.slow
@pytest.mark.data("cygx1_ixpe")
def test_pha_refuses_before_reducing_what_it_cannot_reduce(tmp_path):
    from xspec_utils.lib import red_ixpe

    obs = IXPE_PCUBE_OBS
    copy = tmp_path / obs / "event_l2"
    events = _linked(_rej_events(IXPE_ROOT, obs), copy)
    args = dict(src_rad=1.0, bkg_inner_rad=2.5, bkg_outer_rad=5.0, ra=299.59, dec=35.2, irf_date="20230101")
    before = _mtimes(copy)
    with pytest.raises(ValueError, match="pass outdir"):
        red_ixpe.pha(obs, events, **args)
    with pytest.raises(ValueError, match="overwrite=True"):
        red_ixpe.pha(obs, events, overwrite=False, outdir=str(tmp_path / "out"), **args)
    renamed = _linked([events[0]], tmp_path / "other" / obs)
    (Path(renamed[0])).rename(Path(renamed[0]).with_name("spectrum.fits"))
    with pytest.raises(ValueError, match="level-2 event files"):
        red_ixpe.pha(obs, [str(Path(renamed[0]).with_name("spectrum.fits"))], outdir=str(tmp_path / "out"), **args)
    assert _mtimes(copy) == before and not (tmp_path / "out").exists()
