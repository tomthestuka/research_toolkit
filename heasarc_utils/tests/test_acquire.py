"""acquire against a fake archive (the ``_heasarc``, ``_get`` and ``_open`` seams) and a throwaway store
(root conftest ``store``): what a download stores, when it is answered from the store, and every refusal."""

import contextlib
import gzip
import io
import os
import time
import tracemalloc
import urllib.error
from pathlib import PurePosixPath

import pytest
import yaml

import storelib
from heasarc_utils.lib import heasarc
from heasarc_utils.lib.heasarc_help import ALGORITHM_VERSION, KIND, LEASE_S, TOOL, acquire

# The representative event file each mission's download holds, below its ObsID folder: the level-2 event
# of IXPE and NuSTAR, MPU 0's unfiltered events of NICER (its download holds what nicerl2 reads). Archive
# files are gzipped; acquire gunzips them, so the stored file is the plain twin (``_plain``).
EVENTS_REL = {
    "ixpe": "event_l2/ixpe{obsid}_det1_evt2_v01.fits.gz",
    "nicer": "xti/event_uf/ni{obsid}_0mpu0_uf.evt.gz",
    "nustar": "event_cl/nu{obsid}A01_cl.evt.gz",
}
OBSID = {"ixpe": "01002901", "nicer": "4690010101", "nustar": "30702017002"}
# Where HEASARC's archive keeps each ObsID below the mission (the access_url locate_data returned for
# these ObsIDs, 2026-11-04).
TREE = {"ixpe": "data/obs/01", "nicer": "data/obs/2022_02", "nustar": "data/obs/07/3"}
IXPE_LOCKED_REL = "event_l2/ixpe{obsid}_det1_evt2_v03.fits.gz" + heasarc.LOCK_SUFFIX
# The level-2 events of the other two detector units, the Level-1 attitude files (ixpecalcarf's
# attfiles), one per detector unit, and the orbit file: an IXPE download must hold them all.
IXPE_REST = [*(f"event_l2/ixpe{{obsid}}_det{n}_evt2_v01.fits.gz" for n in (2, 3)),
            *(f"hk/ixpe{{obsid}}_det{n}_att_v03.fits.gz" for n in (1, 2, 3)), "hk/ixpe{obsid}_all_orb_v03.fits.gz"]
IXPE_REST_LOCKED = [rel + heasarc.LOCK_SUFFIX for rel in IXPE_REST]
# What a NICER download must hold besides MPU 0's unfiltered events: housekeeping, the filter, attitude and
# orbit files (nicerl2's inputs).
NICER_REST = ["xti/hk/ni{obsid}_0mpu0.hk.gz", "auxil/ni{obsid}.mkf.gz", "auxil/ni{obsid}.att.gz",
              "auxil/ni{obsid}.orb.gz"]
# The files a NuSTAR download must hold besides FPMA's cleaned event.
NUSTAR_REST = ["event_cl/nu{obsid}B01_cl.evt.gz", "event_cl/nu{obsid}_mast.fits.gz", "auxil/nu{obsid}_att.fits.gz",
               *(f"event_cl/nu{{obsid}}{m}_{kind}.fits.gz" for m in "AB" for kind in ("oa", "det1")),
               *(f"hk/nu{{obsid}}{m}_fpm.hk.gz" for m in "AB")]
# What a fake archive serves for a mission when a test names no files: what its analysis needs.
DEFAULT_FILES = {"ixpe": [EVENTS_REL["ixpe"], *IXPE_REST], "nicer": [EVENTS_REL["nicer"], *NICER_REST],
                 "nustar": [EVENTS_REL["nustar"], *NUSTAR_REST]}
# The ObsID folder HEASARC serves for IXPE 01002901 (its folder index, 2026-11-29), README added.
IXPE_ARCHIVE = [
    *(f"event_l1/ixpe{{obsid}}_det{n}_evt1_v02.fits.gz" for n in (1, 2, 3)),
    *(f"event_l2/ixpe{{obsid}}_det{n}_evt2_v02.fits.gz" for n in (1, 2, 3)),
    *(f"auxil/ixpe{{obsid}}_det{n}_{kind}.fits.gz" for n in (1, 2, 3)
      for kind in ("chgmap1_v03", "expmap2_v03", "ppg1_v01")),
    "auxil/tape.cat",
    "hk/ixpe{obsid}_all_adc_0100_v03.fits.gz", "hk/ixpe{obsid}_all_orb_v03.fits.gz",
    "hk/ixpe{obsid}_all_pay_1200_v03.fits.gz", "hk/ixpe{obsid}_all_tmp_0120_v04.fits.gz",
    *(f"hk/ixpe{{obsid}}_det{n}_{kind}.fits.gz" for n in (1, 2, 3) for kind in ("att_v03", "gti_v02")),
    "README",
]
# The ObsID folder HEASARC serves for NICER 6643010101 (its folder index, 2026-11-30).
NICER_ARCHIVE = [
    "auxil/ni{obsid}.att.gz", "auxil/ni{obsid}.cat", "auxil/ni{obsid}.mkf.gz", "auxil/ni{obsid}.orb.gz",
    "log/ni{obsid}_errlog.html", "log/ni{obsid}_joblog.html",
    "xti/event_cl/ni{obsid}_0mpu7_cl.evt.gz", "xti/event_cl/ni{obsid}_0mpu7_ufa.evt.gz",
    *(f"xti/event_uf/ni{{obsid}}_0mpu{n}_uf.evt.gz" for n in range(7)),
    *(f"xti/hk/ni{{obsid}}_0mpu{n}.hk.gz" for n in range(7)),
    "xti/products/ni{obsid}_lc.png", "xti/products/ni{obsid}_pi.png", "xti/products/ni{obsid}mpu7.arf.gz",
    "xti/products/ni{obsid}mpu7.rmf.gz", "xti/products/ni{obsid}mpu7_bg.pha.gz",
    "xti/products/ni{obsid}mpu7_load.xcm.gz", "xti/products/ni{obsid}mpu7_sk.arf.gz",
    "xti/products/ni{obsid}mpu7_sr.lc.gz", "xti/products/ni{obsid}mpu7_sr.pha.gz",
]
# The ObsID folder HEASARC serves for NuSTAR 30702017002 (its folder index, 2026-11-30), modes 03-05 cut.
NUSTAR_ARCHIVE = [
    "nu{obsid}.cat.gz", "pipe.log", "auxil/NUSTAR_TLE_ARCHIVE.txt.2022139", "auxil/nu{obsid}_att.fits.gz",
    "auxil/nu{obsid}_orb.fits.gz",
    *(f"event_cl/nu{{obsid}}{m}{kind}" for m in "AB" for kind in (
        ".attorb.gz", ".mkf.gz", "01_cl.evt.gz", "01_gti.fits.gz", "01_im.gif", "01_sk.img.gz", "01_src.reg",
        "02_cl.evt.gz", "06_cl.evt.gz", "_bp.fits.gz", "_det1.fits.gz", "_hp.fits.gz", "_oa.fits.gz")),
    "event_cl/nu{obsid}_mast.fits.gz", "event_cl/nu{obsid}_psd.fits.gz", "event_cl/nu{obsid}_psdcorr.fits.gz",
    *(f"event_uf/nu{{obsid}}{m}_uf.evt.gz" for m in "AB"),
    *(f"hk/nu{{obsid}}{m}_{kind}" for m in "AB" for kind in ("dspx.fits.gz", "fpm.hk.gz")),
    *(f"hk/nu{{obsid}}_{kind}" for kind in ("ceb.hk.gz", "chu123.fits.gz", "chu4.fits.gz", "eng.hk.gz",
                                              "met.fits.gz", "obeb.hk.gz")),
]
ARCHIVE = {"ixpe": IXPE_ARCHIVE, "nicer": NICER_ARCHIVE, "nustar": NUSTAR_ARCHIVE}


def _wanted(mission, files):
    """The files of an ObsID folder a mission's analysis reads, by hand from the brief's rules (not from the
    engine's patterns): IXPE event_l2/, auxil/, README, the attitude and orbit files; NICER what nicerl2
    reads: xti/event_uf/, xti/hk/, auxil/ (never the archive's cleaned events or products); NuSTAR event_cl/,
    auxil/, the FPM and OBEB housekeeping."""
    def keep(r):
        if mission == "ixpe":
            return r.startswith(("event_l2/", "auxil/")) or r == "README" or "_att_" in r or "_all_orb_" in r
        if mission == "nicer":
            return r.startswith(("auxil/", "xti/event_uf/", "xti/hk/"))
        return r.startswith(("event_cl/", "auxil/")) or r.endswith(("_fpm.hk.gz", "_obeb.hk.gz"))
    return sorted(r for r in files if keep(r))


def _url(mission, obsid, tree=None):
    """An access_url shaped as HEASARC's (its double slash included)."""
    return f"https://heasarc.gsfc.nasa.gov/FTP/{mission}/{tree or TREE[mission]}//{obsid}/"


def _plain(rel: str) -> str:
    return rel[:-3] if rel.endswith(".gz") else rel


#: The processing the fake master-table row names, and its level-2 files' headers state by default.
SOFTVER, CALDBVER = "Hea_test_V6.36", "20251101"


def _fits(softver=SOFTVER, caldbver=CALDBVER) -> bytes:
    """A minimal FITS file: a primary header carrying the processing keywords a level-2 event states."""
    cards = ["SIMPLE  =                    T", "BITPIX  =                    8", "NAXIS   =                    0",
             f"SOFTVER = '{softver}'", f"CALDBVER= '{caldbver}'", "END"]
    return "".join(c.ljust(80) for c in cards).ljust(2880).encode("ascii")


def _bytes(rel, *, softver=SOFTVER) -> bytes:
    """What the archive serves for ``rel``: an event file (``.fits``/``.evt``) is a FITS file stating
    ``softver``, anything else one byte; a ``.gz`` name gets gzip content (as the archive serves it)."""
    plain = rel[:-3] if rel.endswith(".gz") else rel
    data = _fits(softver) if plain.endswith((".fits", ".evt")) else b"x"
    return gzip.compress(data) if rel.endswith(".gz") else data


def _row(processing_date, public_date=None):
    """A master-table row as astroquery's table answers ``table[column][0]``."""
    return {"processing_date": [processing_date], "software_version": [SOFTVER],
            "caldb_version": [CALDBVER], "public_date": [public_date if public_date is not None else 60000.0]}


def _links(base: str) -> dict:
    """What astroquery 0.4.11's ``locate_data`` answers for an ObsID: its link (the engine reads only it)."""
    return {"access_url": [base], "error_message": [""]}


def _index(base: str, served: list[str], url: str) -> str:
    """The folder index HEASARC's ``FTP/`` area answers for ``url`` (Apache's simple list, ``?F=0``:
    an absolute parent link, then one relative link per entry, a folder's ending in ``/``)."""
    assert url.startswith(base) and url.endswith("/?F=0"), url
    below = url[len(base):-len("?F=0")].lstrip("/")
    entries = sorted({f[len(below):].split("/")[0] + ("/" if "/" in f[len(below):] else "")
                      for f in served if f.startswith(below)})
    items = ['<li><a href="/FTP/ixpe/data/obs/01/"> Parent Directory</a></li>'] + [
        f'<li><a href="{e}"> {e}</a></li>' for e in entries]
    return ("<!DOCTYPE HTML PUBLIC \"-//W3C//DTD HTML 3.2 Final//EN\">\n<html><head><title>Index</title></head>"
            "<body><h1>Index</h1>\n<ul>" + "\n".join(items) + "\n</ul>\n</body></html>")


class _Answer(io.BytesIO):
    """An HTTP answer as ``urllib`` gives it: a binary stream with ``read1``, its status and headers; past
    byte ``start`` a range answer (206, ``Content-Range``)."""

    def __init__(self, data: bytes, length: int | None = None, start: int = 0, total: int | None = None):
        super().__init__(data)
        self.status = 206 if start else 200
        self.headers = {"Content-Length": str(len(data) if length is None else length)}
        if start:
            self.headers["Content-Range"] = f"bytes {start}-{total - 1}/{total}"


#: Where each host serves the ObsID folder of the fake archive: ``_source``'s roots, written out here.
HOST_ROOT = {None: "https://heasarc.gsfc.nasa.gov/FTP/", "heasarc": "https://heasarc.gsfc.nasa.gov/FTP/",
             "aws": "https://nasa-heasarc.s3.amazonaws.com/", "sciserver": "/FTP/"}


def _fake(mission, obsid, *, processing_date, found=True, files=None, folder=None, public_date=None,
          downloads=None, tree=None, softver=SOFTVER, requested=None, lost=(), listed=None, short=(),
          stall=(), slow=0.0, read_timeouts=None):
    """A fake archive: ``(its Heasarc class, its folder index, its file opener)``. Its row carries
    ``processing_date`` (unique per test, so each test's recipe is its own); it serves ``files`` (default
    ``DEFAULT_FILES``) below the ObsID folder, on every host. A file in ``lost`` is listed but answers 404;
    one in ``short`` ends before its ``Content-Length``; one in ``stall`` waits for ever (a socket timeout);
    ``slow`` seconds pass per block read. ``requested`` collects every file opened as ``(host root, path)``,
    ``downloads`` one entry per file opened, ``listed`` every folder index read, ``read_timeouts`` the
    per-read bound each index read and file open was given."""
    served = [r.format(obsid=obsid) for r in (files if files is not None else DEFAULT_FILES[mission])]
    base = _url(folder or mission, obsid, tree=tree or TREE.get(mission, "data/obs"))
    below = f"{folder or mission}/{tree or TREE.get(mission, 'data/obs')}/{obsid}/"

    class _Result:
        def to_table(self):
            return _row(processing_date, public_date) if found else []

    class FakeHeasarc:
        @classmethod
        def query_tap(cls, adql):
            assert obsid in adql  # the ObsID is filtered in ADQL
            return _Result()

        @classmethod
        def locate_data(cls, tab, catalog_name=None):
            return _links(base)

    def index(url, timeout_s, deadline=None):
        if read_timeouts is not None:
            read_timeouts.append(timeout_s)
        if listed is not None:
            listed.append(url[len(base):])
        return _index(base, served, url)

    def opener(source, stall_s, start=0):
        if read_timeouts is not None:
            read_timeouts.append(stall_s)
        root = next(r for r in sorted(set(HOST_ROOT.values()), key=len, reverse=True) if source.startswith(r))
        assert source.startswith(root + below), source
        rel = source[len(root + below):]
        assert rel in served, rel
        if requested is not None:
            requested.append((root, rel))
        if downloads is not None:
            downloads.append(rel)
        if rel in lost:
            raise urllib.error.HTTPError(source, 404, "Not Found", {}, None)
        whole = _bytes(rel, softver=softver)
        data = whole[start:]
        answer = _Answer(data[: len(data) // 2] if rel in short else data, length=len(data), start=start,
                         total=len(whole))
        if rel in stall:
            answer.read1 = lambda n: (_ for _ in ()).throw(TimeoutError("timed out"))
        elif slow:
            read1 = answer.read1
            answer.read1 = lambda n: (time.sleep(slow), read1(1))[1]
        return answer

    return FakeHeasarc, index, opener


@pytest.fixture
def archive(store, tmp_path, monkeypatch):
    """Install a fake archive: ``archive(mission, obsid, **fake)``; the working folder is the test's."""
    monkeypatch.chdir(tmp_path)
    date = 61000 + int(store["tag"][:6], 16) / 2 ** 24  # a processing date of this test alone

    def install(mission, obsid, **fake):
        fake.setdefault("processing_date", date)
        cls, index, opener = _fake(mission, obsid, **fake)
        monkeypatch.setattr(heasarc, "_heasarc", lambda: cls)
        monkeypatch.setattr(heasarc, "_get", index)
        monkeypatch.setattr(heasarc, "_open", opener)
    install.date = date
    return install


def _products():
    """The catalog's product rows of kind raw (every test's: for counting what a test added)."""
    with storelib.connect() as conn:
        return conn.execute("SELECT state, reason, recipe FROM catalog.product WHERE kind = 'raw'").fetchall()


def _own_product(archive):
    """The one raw product this test's acquire claimed: the product whose recipe names the processing date
    the ``archive`` fixture gave this test alone. Found by that tag, never by claim time: the host's wall
    clock can step backwards under load, so the newest claim time need not be the latest claim."""
    mine = [row for row in _products() if row[2]["settings"].get("processing_date") == archive.date]
    assert len(mine) == 1, f"{len(mine)} products carry this test's processing date {archive.date}"
    return mine[0]


@pytest.mark.parametrize("mission", ["ixpe", "nicer", "nustar"])
def test_acquire_stores_the_observation_as_a_raw_product(archive, tmp_path, mission):
    obsid = OBSID[mission]
    served = [*DEFAULT_FILES[mission], "auxil/extra.txt"]
    archive(mission, obsid, files=served)
    summary = acquire(obsid, mission)

    record = summary["record"]
    assert summary["downloaded"] is True and summary["locked"] is False and summary["files"] == len(served)
    assert record["store"] == storelib.store_name() and record["bucket"] == mission
    assert PurePosixPath(record["key"]).parts[:2] == (KIND, obsid) and record["key"].endswith("/recipe.json")
    level2 = _plain(EVENTS_REL[mission].format(obsid=obsid))
    assert summary["events"]["key"] == f"{storelib.product_folder(record)}/{level2}"
    [folder] = storelib.stage_in(record, tmp_path / "in")
    assert (folder / level2).read_bytes() == _fits(), "the stored event is the gunzipped file"
    assert sorted(str(p.relative_to(folder)) for p in folder.rglob("*") if p.is_file()) == sorted(
        [_plain(r.format(obsid=obsid)) for r in served] + ["recipe.json"])
    assert summary["archive"]["software_version"] == "Hea_test_V6.36" and summary["archive"]["public"] is True
    assert set(summary) <= _declared_keys(), "every returned key declares its role"


def test_a_repeat_acquire_is_answered_from_the_store_and_a_reprocessing_downloads_afresh(archive):
    obsid, downloads = OBSID["ixpe"], []
    archive("ixpe", obsid, downloads=downloads)
    first = acquire(obsid, "ixpe")
    fetched = len(downloads)
    again = acquire(obsid, "ixpe")
    assert fetched and len(downloads) == fetched and again["downloaded"] is False
    assert again["record"] == first["record"]

    archive("ixpe", obsid, downloads=downloads, processing_date=first["archive"]["processing_date"] + 1.5)
    later = acquire(obsid, "ixpe")
    assert len(downloads) > fetched and later["downloaded"] is True and later["record"] != first["record"]


def test_an_obsid_the_archive_lacks_raises_before_any_claim(archive):
    archive("ixpe", "01002901", found=False)
    before = len(_products())
    with pytest.raises(heasarc.HeasarcError, match="not found"):
        acquire("01002901", "ixpe")
    assert len(_products()) == before


def test_a_download_without_its_level2_event_stores_nothing_and_says_why(archive):
    """FPMA's 01 cleaned event of another ObsID satisfies the selection's need but is no level-2 event of
    this one."""
    obsid = OBSID["nustar"]
    archive("nustar", obsid, files=["event_cl/nu99999999999A01_cl.evt.gz", *NUSTAR_REST])
    with pytest.raises(heasarc.HeasarcError, match="NuSTAR level-2 cleaned event"):
        acquire(obsid, "nustar")
    state, reason, _ = _own_product(archive)
    assert state == "failed" and "NuSTAR level-2 cleaned event" in reason


def test_a_download_older_than_the_processing_its_row_names_stores_nothing(archive):
    """The archive's catalog row can name a newer processing than the files it still serves (seen for
    IXPE 01250101: row 1.11, files 1.5): the download fails, naming both, and nothing is stored."""
    obsid = OBSID["ixpe"]
    archive("ixpe", obsid, softver="Hea_10Mar2022_V6.30_IXPE_21JUNE2022_1.5")
    with pytest.raises(heasarc.HeasarcError) as raised:
        acquire(obsid, "ixpe")
    assert "Hea_10Mar2022_V6.30_IXPE_21JUNE2022_1.5" in str(raised.value) and SOFTVER in str(raised.value)
    assert "lags its catalog" in str(raised.value)
    state, reason, recipe = _own_product(archive)
    assert state == "failed" and "lags its catalog" in reason and recipe["settings"]["software_version"] == SOFTVER
    with storelib.connect() as conn:
        assert conn.execute("SELECT count(*) FROM catalog.object o JOIN catalog.product p USING (recipe_hash) "
                            "WHERE p.state = 'failed' AND p.subject = %s", (obsid,)).fetchone()[0] == 0


def test_the_file_state_reads_softver_and_caldbver_from_the_header(tmp_path):
    path = tmp_path / "evt.fits"
    path.write_bytes(_fits("Hea_X_1.11", "20260101"))
    assert heasarc.file_state(str(path)) == {"SOFTVER": "Hea_X_1.11", "CALDBVER": "20260101"}
    state = {"software_version": "Hea_X_1.11", "caldb_version": "20260101"}
    assert heasarc.state_mismatch(state, str(path)) is None
    assert "CALDBVER '20260101'" in heasarc.state_mismatch({**state, "caldb_version": "20270101"}, str(path))
    assert heasarc.state_mismatch({"software_version": None, "caldb_version": None}, str(path)) is None


def test_an_archive_folder_other_than_the_mission_is_refused(archive):
    archive("ixpe", "01002901", folder="ixpe_other")
    with pytest.raises(heasarc.HeasarcError, match="register the mission under its archive name"):
        acquire("01002901", "ixpe")


def test_unregistered_mission_raises():
    with pytest.raises(heasarc.HeasarcError, match="no MissionProfile"):
        acquire("123", "nosuchmission")


def test_a_download_outlasting_timeout_s_stores_nothing_and_says_so(archive):
    """``timeout_s`` bounds the whole download: a link that keeps delivering, too slowly, fails the call."""
    obsid = OBSID["ixpe"]
    archive("ixpe", obsid, slow=0.05)  # one byte per 50 ms: the first file alone takes seconds
    started = time.monotonic()
    with pytest.raises(heasarc.HeasarcError, match="did not finish within timeout_s=0.5 s"):
        acquire(obsid, "ixpe", timeout_s=0.5)
    assert time.monotonic() - started < 3, "the budget is checked as bytes arrive, not only between files"
    state, reason, _ = _own_product(archive)
    assert state == "failed" and "timeout_s" in reason


def test_a_stalled_transfer_fails_at_once_naming_the_file(archive):
    obsid, rel = OBSID["nicer"], "auxil/ni4690010101.mkf.gz"
    archive("nicer", obsid, stall=(rel,))
    with pytest.raises(heasarc.HeasarcError, match=f"download of {rel} stalled: no byte arrived for 300 s"):
        acquire(obsid, "nicer")
    assert _own_product(archive)[0] == "failed"


def test_every_index_read_and_file_open_waits_at_most_the_stall_bound(archive):
    """The stall bound, not the call's budget, is the per-read timeout of the folder index and of each file."""
    bounds = []
    archive("nustar", OBSID["nustar"], read_timeouts=bounds)
    acquire(OBSID["nustar"], "nustar", timeout_s=7200.0)
    assert bounds and set(bounds) == {heasarc.STALL_S} and heasarc.STALL_S == 300.0


def test_a_url_is_opened_with_the_stall_bound(monkeypatch, tmp_path):
    """The real opener: a URL goes to urllib with the stall bound as its socket timeout; a SciServer path
    is a local file."""
    asked = []
    monkeypatch.setattr(heasarc.urllib.request, "urlopen", lambda url, timeout: asked.append((url, timeout)) or 1)
    assert heasarc._open("https://heasarc.gsfc.nasa.gov/FTP/x", 300.0) == 1
    assert asked == [("https://heasarc.gsfc.nasa.gov/FTP/x", 300.0)]
    (tmp_path / "f").write_bytes(b"abc")
    with heasarc._open(str(tmp_path / "f"), 300.0) as fh:
        assert fh.read1(10) == b"abc"


def test_the_timeouts_fit_the_largest_selection_and_each_other():
    """The transfer budget (4 h: 10 GiB at 1 MB/s with a quarter to spare) is every layer's default; the
    call ceiling leaves an hour above it to gunzip and store; the claim's lease outlives the call."""
    import inspect

    assert heasarc.TIMEOUT_S == 14400.0 and heasarc.TIMEOUT_S >= 10 * 2**30 / 1e6
    for fn in (acquire, heasarc.download_obsid):
        assert inspect.signature(fn).parameters["timeout_s"].default == heasarc.TIMEOUT_S, fn.__name__
    with open(os.path.join(os.path.dirname(heasarc.__file__), "..", "tool_config.yaml")) as fh:
        ceiling = yaml.safe_load(fh)["call_timeout_s"]["acquire"]
    assert ceiling == heasarc.TIMEOUT_S + 3600 and LEASE_S > ceiling


def _declared_keys() -> set:
    """The top-level keys the manifest's ``returns`` names."""
    from heasarc_utils.skills import TOOL_MANIFEST

    return {p.split("/")[1] for p in TOOL_MANIFEST[TOOL]["returns"] if p.startswith("/") and p.count("/") == 1}


def test_the_manifest_declares_the_role_of_what_acquire_returns():
    from heasarc_utils.skills import TOOL_MANIFEST

    entry = TOOL_MANIFEST[TOOL]
    returns, arguments = entry["returns"], entry["args_schema"]["properties"]
    assert returns["$stdout"] == "log" and "$products" not in returns  # no output argument
    for pattern, role in returns.items():
        if isinstance(role, dict):
            assert role["role"] == "echo" and role["of"] in arguments, pattern
        elif not pattern.startswith("$"):
            assert role in ("measured", "constant"), pattern
    # The identifiers a call was given come back as echoes; the record the store made is measured,
    # but its bucket is the mission given and its store the process's.
    assert returns["/obsid"] == {"role": "echo", "of": "obsid"} and returns["/record"] == "measured"
    assert returns["/*/bucket"] == {"role": "echo", "of": "mission"} and returns["/*/store"] == "constant"
    assert _declared_keys() >= {"obsid", "mission", "record", "events", "downloaded", "locked", "archive",
                                "files", "days_until_public", "note"}


def test_the_manifest_names_the_tool_its_version_and_its_store():
    from heasarc_utils.skills import TOOL_MANIFEST

    entry = TOOL_MANIFEST[TOOL]
    assert entry["writes"] == ["db"] and entry["algorithm_version"] == ALGORITHM_VERSION
    schema = entry["args_schema"]
    assert schema["properties"]["timeout_s"]["type"] == "number"
    assert "14400" in schema["properties"]["timeout_s"]["description"] and "14400" in schema["description"]
    assert ALGORITHM_VERSION == "5"
    assert schema["required"] == ["obsid", "mission"]


# ── encrypted (proprietary-period) observations ───────────────────────────
# HEASARC serves an observation still inside its proprietary period GPG-encrypted. That download is
# complete and correct; it simply cannot be read. It is stored, and asking again while it is still
# proprietary is the same recipe, so nothing is transferred again.


def test_an_encrypted_download_is_stored_locked_and_not_fetched_again_until_public(archive):
    obsid, downloads = "04004001", []
    archive("ixpe", obsid, files=[IXPE_LOCKED_REL, *IXPE_REST_LOCKED], tree="data/obs/04",
            public_date=heasarc.mjd_now() + 72, downloads=downloads)
    first = acquire(obsid, "ixpe")
    fetched = len(downloads)
    assert first["locked"] is True and first["downloaded"] is True and "proprietary" in first["note"]
    assert first["events"]["key"].endswith(".fits.gz.gpg") and 71 <= first["days_until_public"] <= 73
    assert set(first) <= _declared_keys(), "every returned key declares its role"

    again = acquire(obsid, "ixpe")
    assert len(downloads) == fetched and again["downloaded"] is False and again["locked"] is True

    # the proprietary period has lapsed: the archive serves it in the clear
    archive("ixpe", obsid, tree="data/obs/04", public_date=heasarc.mjd_now() - 1, downloads=downloads,
            processing_date=first["archive"]["processing_date"])
    public = acquire(obsid, "ixpe")
    assert len(downloads) > fetched and public["downloaded"] is True and public["locked"] is False


def test_a_public_observation_still_served_encrypted_stores_nothing(archive):
    obsid = "04004002"
    archive("ixpe", obsid, files=[IXPE_LOCKED_REL, *IXPE_REST_LOCKED], tree="data/obs/04",
            public_date=heasarc.mjd_now() - 3)
    with pytest.raises(heasarc.HeasarcError, match="still serves it GPG-encrypted"):
        acquire(obsid, "ixpe")
    state, reason, recipe = _own_product(archive)
    assert state == "failed" and recipe["subject"] == obsid and "GPG-encrypted" in reason


def test_an_archive_row_without_a_processing_date_is_refused_before_any_claim(archive):
    archive("ixpe", "01002901", processing_date=None)
    before = len(_products())
    with pytest.raises(heasarc.HeasarcError, match="no processing_date"):
        acquire("01002901", "ixpe")
    assert len(_products()) == before


def test_a_decrypted_copy_wins_over_its_encrypted_twin(archive):
    obsid = "04004001"
    archive("ixpe", obsid, tree="data/obs/04",
            files=[IXPE_LOCKED_REL, EVENTS_REL["ixpe"].replace("v01", "v03"), *IXPE_REST])
    summary = acquire(obsid, "ixpe")
    assert summary["locked"] is False and not heasarc.is_locked(summary["events"]["key"])


def test_a_mission_profile_is_all_a_mission_needs(archive, monkeypatch):
    obsid = "999"
    monkeypatch.setitem(heasarc.MISSIONS, "ixpe", heasarc.MissionProfile(
        catalog="newmaster", events=lambda paths, oid: heasarc._one(paths, oid, "data", "evt.fits", "event"),
        fetch=("data/*",)))
    archive("ixpe", obsid, files=["data/evt.fits"], tree="data/obs")
    summary = acquire(obsid, "ixpe")
    assert summary["events"]["key"].endswith("/data/evt.fits")


# ── the archive's answers (no store) ─────────────────────────────────────


def test_the_archives_own_message_names_an_obsid_without_data():
    links = {"access_url": [""], "error_message": ["NotFoundFault: No products found for id 64"]}
    with pytest.raises(heasarc.HeasarcError, match="No products found"):
        heasarc.archive_path(links, "60464001")
    two = {"access_url": [_url("ixpe", "01002901"), _url("ixpe", "01002901", tree="data/obs/02")]}
    with pytest.raises(heasarc.HeasarcError, match="2 places"):
        heasarc.archive_path(two, "01002901")


def test_the_archive_state_reads_the_row_and_leaves_blanks_empty():
    state = heasarc.archive_state({"processing_date": [61000.25], "software_version": [b"Hea_V6"],
                                   "caldb_version": ["  "], "public_date": [float("nan")]})
    assert state == {"processing_date": 61000.25, "software_version": "Hea_V6", "caldb_version": None,
                     "public_date": None}
    assert heasarc.archive_state([]) == dict.fromkeys(state)


@pytest.mark.parametrize("mission, paths, found", [
    ("ixpe", ["event_l2/ixpe01002901_det1_evt2_v01_rej.fits", "event_l2/ixpe01002901_det1_evt2_v02.fits"],
     "event_l2/ixpe01002901_det1_evt2_v02.fits"),
    ("nicer", ["xti/event_uf/ni4690010101_0mpu1_uf.evt", "xti/event_uf/ni4690010101_0mpu0_uf.evt.gpg",
               "xti/event_uf/ni4690010101_0mpu0_uf.evt"], "xti/event_uf/ni4690010101_0mpu0_uf.evt"),
    ("nustar", ["event_cl/sub/nu30702017002A01_cl.evt", "event_cl/nu30702017002A01_cl.evt.gz"],
     "event_cl/nu30702017002A01_cl.evt.gz"),
])
def test_each_mission_names_its_representative_event_among_the_files(mission, paths, found):
    assert heasarc.MISSIONS[mission].events(paths, OBSID[mission]) == found


# ── what each mission's download fetches (user rulings 2026-11-29 "L2 only", 2026-11-30) ─────


@pytest.mark.parametrize("mission", ["ixpe", "nicer", "nustar"])
@pytest.mark.parametrize("host", [None, "aws", "sciserver"], ids=["heasarc", "aws", "sciserver"])
def test_a_download_fetches_only_what_the_missions_analysis_reads(archive, tmp_path, mission, host):
    """Of the ObsID folder the archive serves (its real file names), acquire streams and stores only the
    files the mission's analysis reads, each opened once on the host asked for; folders no pattern reaches
    (IXPE event_l1/, NICER xti/event_cl/, xti/products/ and log/, NuSTAR event_uf/) are never listed."""
    obsid = {"ixpe": "01002901", "nicer": "6643010101", "nustar": "30702017002"}[mission]
    requested, listed = [], []
    archive(mission, obsid, files=ARCHIVE[mission], requested=requested, listed=listed,
            tree={"nicer": "data/obs/2023_05"}.get(mission))
    summary = acquire(obsid, mission, host=host)

    wanted = _wanted(mission, [r.format(obsid=obsid) for r in ARCHIVE[mission]])
    assert len(wanted) == {"ixpe": 18, "nicer": 18, "nustar": 35}[mission]
    assert sorted(requested) == [(HOST_ROOT[host], r) for r in wanted], "one open per wanted file, nothing else"
    never = {"ixpe": ["event_l1/"], "nicer": ["xti/event_cl/", "xti/products/", "log/"],
             "nustar": ["event_uf/"]}[mission]
    assert not [u for u in listed if u.startswith(tuple(never))], listed
    [folder] = storelib.stage_in(summary["record"], tmp_path / "in")
    stored = sorted(str(p.relative_to(folder)) for p in folder.rglob("*") if p.is_file())
    assert stored == sorted([_plain(r) for r in wanted] + ["recipe.json"]) and summary["files"] == len(wanted)
    events = EVENTS_REL[mission].format(obsid=obsid).replace("_v01", "_v02")
    assert (folder / _plain(events)).read_bytes() == _fits(), "gunzipped at its path"


def test_the_nicer_selection_is_what_nicerl2_reads_and_never_the_archives_reduction():
    """No store, no network: of NICER 6643010101's ObsID folder (its real file names), the fetch patterns
    select the unfiltered events and housekeeping of every MPU and auxil/ (nicerl2's inputs, its help's
    standard layout) and never the archive's cleaned events, ufa events, products or logs; every need pattern
    names one of them."""
    listing = [r.format(obsid="6643010101") for r in NICER_ARCHIVE]
    picked = sorted(r for r in listing if any(heasarc.matches(r, p) for p in heasarc.NICER_FETCH))
    assert picked == _wanted("nicer", listing) and len(picked) == 18
    assert not [r for r in picked if r.startswith(("xti/event_cl/", "xti/products/", "log/"))]
    assert all(any(heasarc.matches(r, p) for r in picked) for p in heasarc.NICER_NEED)
    assert {p.split("/")[0] + "/" + p.split("/")[1] for p in heasarc.NICER_NEED if p.startswith("xti/")} == {
        "xti/event_uf", "xti/hk"}
    assert {"auxil/*.mkf*", "auxil/*.att*", "auxil/*.orb*"} <= set(heasarc.NICER_NEED)


@pytest.mark.parametrize("mission, absent", [
    ("ixpe", "_det2_att_"), ("ixpe", "_det3_evt2_"), ("ixpe", "_all_orb_"),
    ("nicer", "_uf.evt"), ("nicer", ".hk"), ("nicer", ".mkf"), ("nicer", ".att"), ("nicer", ".orb"),
    ("nustar", "B01_cl.evt"), ("nustar", "A_oa.fits"), ("nustar", "B_det1.fits"), ("nustar", "_mast.fits"),
    ("nustar", "_att.fits"), ("nustar", "A_fpm.hk")])
def test_an_observation_lacking_a_needed_file_downloads_nothing(archive, mission, absent):
    obsid, requested = OBSID[mission], []
    archive(mission, obsid, files=[r for r in ARCHIVE[mission] if absent not in r], requested=requested)
    with pytest.raises(heasarc.HeasarcError, match="nothing is downloaded") as raised:
        acquire(obsid, mission)
    assert requested == [] and absent in str(raised.value)
    state, reason, _ = _own_product(archive)
    assert state == "failed" and "holds no file matching" in reason


def test_a_listed_file_the_archive_does_not_deliver_stores_nothing(archive):
    obsid = OBSID["ixpe"]
    archive("ixpe", obsid, files=IXPE_ARCHIVE, lost=("auxil/tape.cat",))
    with pytest.raises(heasarc.HeasarcError, match="answered 404 Not Found for auxil/tape.cat"):
        acquire(obsid, "ixpe")
    assert _own_product(archive)[0] == "failed"


def test_an_answer_shorter_than_its_length_stores_nothing(archive):
    obsid, rel = OBSID["nustar"], "hk/nu30702017002A_fpm.hk.gz"
    archive("nustar", obsid, short=(rel,))
    with pytest.raises(heasarc.HeasarcError, match="ended after"):
        acquire(obsid, "nustar")
    assert _own_product(archive)[0] == "failed"


def test_an_unknown_host_is_refused():
    with pytest.raises(heasarc.HeasarcError, match="unknown host 'ftp'"):
        heasarc._source(_url("ixpe", "01002901"), "README", "ftp")


@pytest.mark.parametrize("host", [None, "aws", "sciserver"])
def test_download_obsid_lands_the_selection_at_its_paths_on_every_host(tmp_path, monkeypatch, host):
    """No store: the engine alone, each file at its path, nothing left beside them."""
    obsid, requested = OBSID["ixpe"], []
    cls, index, opener = _fake("ixpe", obsid, processing_date=61000.0, files=IXPE_ARCHIVE, requested=requested)
    monkeypatch.setattr(heasarc, "_get", index)
    monkeypatch.setattr(heasarc, "_open", opener)
    paths = heasarc.download_obsid(cls.locate_data(None), obsid, str(tmp_path), fetch=heasarc.IXPE_FETCH,
                                   need=heasarc.IXPE_NEED, host=host)
    wanted = _wanted("ixpe", [r.format(obsid=obsid) for r in IXPE_ARCHIVE])
    assert paths == sorted(_plain(r) for r in wanted) and len(requested) == len(wanted)
    assert not list(tmp_path.rglob("*.part")) and not list(tmp_path.rglob("*.gz"))


class _Zeros:
    """An answer of ``size`` zero bytes made as they are read: it holds no copy of itself."""

    def __init__(self, size):
        self.left, self.headers = size, {"Content-Length": str(size)}

    def read1(self, n):
        n = min(n, self.left, 1 << 20)
        self.left -= n
        return bytes(n)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def test_memory_does_not_grow_with_the_size_of_a_file(tmp_path, monkeypatch):
    """A 200 MB file and a gzip file unpacking to 200 MB pass through at most a few blocks of memory
    (tracemalloc's peak stays under 32 MB): each is streamed to disk and gunzipped block by block."""
    size = 200 * 2**20
    with gzip.open(tmp_path / "z.gz", "wb") as fh:  # 200 MB of zeros gzip to ~200 kB, written in blocks
        for _ in range(200):
            fh.write(bytes(2**20))
    packed = (tmp_path / "z.gz").read_bytes()
    served = ["data/big.evt", "data/big.fits.gz"]
    url = "https://heasarc.gsfc.nasa.gov/FTP/nicer/data/obs/2022_02//0000000001/"
    monkeypatch.setattr(heasarc, "_get", lambda u, t, d=None: _index(url, served, u))
    monkeypatch.setattr(heasarc, "_open", lambda source, stall_s, start=0: _Zeros(size) if source.endswith(".evt")
                        else _Answer(packed))
    out = tmp_path / "out"
    tracemalloc.start()
    try:
        paths = heasarc.download_obsid({"access_url": [url]}, "0000000001", str(out), fetch=("data/*",))
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert paths == ["data/big.evt", "data/big.fits"]
    assert (out / "data/big.evt").stat().st_size == size and (out / "data/big.fits").stat().st_size == size
    assert peak < 32 * 2**20, f"peak {peak / 2**20:.0f} MB"


# ── the real transfer path against a local HTTP server (no fake opener) ──────────────────────

#: What the local server answers, by path below its ObsID folder: (status line and headers, body chunks,
#: seconds to wait before each chunk). ``index`` lists ``data/``.
_GOOD = gzip.compress(_fits())


def _raw_answers(files):
    index = _index("", [f"data/{f}" for f in files], "data/?F=0").encode()
    top = _index("", [f"data/{f}" for f in files], "/?F=0").encode()
    def ok(body, **headers):
        head = "HTTP/1.1 200 OK\r\nConnection: close\r\n" + "".join(f"{k}: {v}\r\n" for k, v in headers.items())
        return head + "\r\n", [body], 0.0
    first = {
        "data/short.fits.gz": ok(_GOOD[:20], **{"Content-Length": len(_GOOD)}),
        "data/stall.fits.gz": ("HTTP/1.1 200 OK\r\nConnection: close\r\nContent-Length: %d\r\n\r\n" % len(_GOOD),
                               [_GOOD[:10], _GOOD[10:]], 5.0),
        "data/cutchunk.fits.gz": ("HTTP/1.1 200 OK\r\nConnection: close\r\nTransfer-Encoding: chunked\r\n\r\n",
                                  [b"%x\r\n" % len(_GOOD) + _GOOD[:10]], 0.0),
    }

    def again(request, path):
        """The first answer to a plain request; a range request gets a 206 answer failing the same way."""
        asked = [l.split("=", 1)[1] for l in request.split("\r\n") if l.lower().startswith("range:")]
        if not asked:
            return first[path]
        start = int(asked[0].rstrip("-"))
        rest, total = _GOOD[start:], len(_GOOD)
        head = f"HTTP/1.1 206 Partial Content\r\nConnection: close\r\nContent-Range: bytes {start}-{total - 1}/{total}\r\n"
        if path.endswith("short.fits.gz"):
            return head + f"Content-Length: {len(rest)}\r\n\r\n", [rest[:3]], 0.0
        if path.endswith("stall.fits.gz"):
            return head + f"Content-Length: {len(rest)}\r\n\r\n", [rest[:2], rest[2:]], 5.0
        return head + "Transfer-Encoding: chunked\r\n\r\n", [b"%x\r\n" % len(rest) + rest[:3]], 0.0

    return {
        **{path: lambda request, path=path: again(request, path) for path in first},
        "?F=0": ok(top, **{"Content-Length": len(top)}),
        "data/?F=0": ok(index, **{"Content-Length": len(index)}),
        "data/good.fits.gz": ok(_GOOD, **{"Content-Length": len(_GOOD)}),
        "data/nolength.fits": ok(b"x" * 10),
        "data/html.fits.gz": ok(b"<html>moved</html>", **{"Content-Length": 18}),
        # cut after 10 bytes; a range request gets the rest (or, for droptwice, is cut again; norange
        # ignores the range and answers the whole file)
        **{f"data/{name}.fits.gz": lambda request, name=name: _ranged(request, name) for name in
           ("drop", "droptwice", "norange")},
    }


def _ranged(request: str, name: str):
    """The local server's answer for a file cut after 10 bytes of the first answer (see ``_raw_answers``)."""
    total = len(_GOOD)
    asked = [l.split("=", 1)[1] for l in request.split("\r\n") if l.lower().startswith("range:")]
    if not asked or name == "norange":
        return (f"HTTP/1.1 200 OK\r\nConnection: close\r\nContent-Length: {total}\r\n\r\n",
                [_GOOD if asked else _GOOD[:10]], 0.0)
    start = int(asked[0].rstrip("-"))
    body = _GOOD[start:]
    head = (f"HTTP/1.1 206 Partial Content\r\nConnection: close\r\nContent-Length: {len(body)}\r\n"
            f"Content-Range: bytes {start}-{total - 1}/{total}\r\n\r\n")
    return head, [body[:5] if name == "droptwice" else body], 0.0


@pytest.fixture
def local_archive(monkeypatch):
    """A local HTTP server standing for HEASARC's: ``serve(files, slow_index=0)`` -> the ObsID folder's
    link; the engine's real opener (urllib) reads it through the ``heasarc`` host's root."""
    import socket
    import threading

    servers, requests = [], []

    def serve(files, slow_index=0.0):
        answers = _raw_answers(files)
        listener = socket.socket()
        listener.bind(("127.0.0.1", 0))
        listener.listen(8)
        port = listener.getsockname()[1]
        prefix = "/FTP/nicer/data/obs/x/0000000001/"

        def answer(conn):
            with conn, contextlib.suppress(OSError):  # the client may hang up first (a refused answer)
                request = conn.recv(65536).decode()
                path = request.split(" ")[1].replace("//", "/")
                found = answers[path[len(prefix):]]
                requests.append(request)
                head, chunks, wait = found(request) if callable(found) else found
                conn.sendall(head.encode())
                for k, chunk in enumerate(chunks):
                    if slow_index and "?F=0" in path:
                        for byte in chunk:
                            time.sleep(slow_index)
                            conn.sendall(bytes([byte]))
                        continue
                    if k:
                        time.sleep(wait)
                    conn.sendall(chunk)

        def loop():
            while True:
                try:
                    conn, _ = listener.accept()
                except OSError:
                    return
                threading.Thread(target=answer, args=(conn,), daemon=True).start()

        threading.Thread(target=loop, daemon=True).start()
        servers.append(listener)
        monkeypatch.setitem(heasarc._HOSTS, "heasarc", f"http://127.0.0.1:{port}/FTP/")
        return f"http://127.0.0.1:{port}/FTP/nicer/data/obs/x//0000000001/"

    serve.requests = requests
    yield serve
    for listener in servers:
        listener.close()


@pytest.mark.parametrize("name, error", [
    ("short.fits.gz", "ended after 3 of its"), ("nolength.fits", "states no length"),
    ("stall.fits.gz", "stalled: no byte arrived for 1 s"), ("cutchunk.fits.gz", "broke off"),
    ("html.fits.gz", "html.fits.gz could not be gunzipped")])
def test_the_real_transfer_refuses_a_cut_stalled_or_wrong_answer(local_archive, tmp_path, name, error):
    url = local_archive(["good.fits.gz", name])
    with pytest.raises(heasarc.HeasarcError, match=error):
        heasarc.download_obsid({"access_url": [url]}, "0000000001", str(tmp_path), fetch=("data/*",), stall_s=1.0)


def test_a_file_cut_mid_transfer_is_resumed_once_from_the_bytes_written(local_archive, tmp_path):
    url = local_archive(["drop.fits.gz"])
    assert heasarc.download_obsid({"access_url": [url]}, "0000000001", str(tmp_path), fetch=("data/*",),
                                  stall_s=5.0) == ["data/drop.fits"]
    assert (tmp_path / "data/drop.fits").read_bytes() == _fits()
    asked = [r for r in local_archive.requests if "drop.fits.gz" in r]
    assert len(asked) == 2 and "Range: bytes=10-" in asked[1] and "Range" not in asked[0]


@pytest.mark.parametrize("name, error", [("droptwice", "ended after 5 of its"),
                                         ("norange", "asked to resume from byte 10, the archive answered 200")])
def test_a_second_cut_or_a_refused_range_stores_nothing(local_archive, tmp_path, name, error):
    url = local_archive([f"{name}.fits.gz"])
    with pytest.raises(heasarc.HeasarcError, match=error):
        heasarc.download_obsid({"access_url": [url]}, "0000000001", str(tmp_path), fetch=("data/*",), stall_s=5.0)
    assert len([r for r in local_archive.requests if name in r]) == 2


def test_the_real_transfer_stores_a_whole_answer(local_archive, tmp_path):
    url = local_archive(["good.fits.gz"])
    assert heasarc.download_obsid({"access_url": [url]}, "0000000001", str(tmp_path), fetch=("data/*",),
                                  stall_s=5.0) == ["data/good.fits"]
    assert (tmp_path / "data/good.fits").read_bytes() == _fits()


def test_a_slow_folder_index_is_bounded_by_timeout_s(local_archive, tmp_path):
    """The listing is part of the download's budget: an index page trickling one byte per 20 ms (each
    read well inside the stall bound) fails once ``timeout_s`` has passed."""
    url = local_archive(["good.fits.gz"], slow_index=0.02)
    started = time.monotonic()
    with pytest.raises(heasarc.HeasarcError, match="did not finish within timeout_s=1 s"):
        heasarc.download_obsid({"access_url": [url]}, "0000000001", str(tmp_path), fetch=("data/*",),
                               timeout_s=1.0, stall_s=5.0)
    assert time.monotonic() - started < 3


def test_a_pattern_matches_segment_by_segment():
    assert heasarc.matches("event_l2/x.fits", "event_l2/*")
    assert not heasarc.matches("event_l2/sub/x.fits", "event_l2/*")
    assert not heasarc.matches("README", "event_l2/*") and heasarc.matches("README", "README*")
    att = "hk/*_det[123]_att_*.fits*"
    assert heasarc.matches("hk/ixpe01002901_det3_att_v03.fits.gz.gpg", att)
    orb = "hk/*_all_orb_*.fits*"
    assert heasarc.matches("hk/ixpe02007801_all_orb_v01.fits.gz", orb)
    assert not heasarc.matches("hk/ixpe01002901_all_adc_0100_v03.fits.gz", orb)
    assert not heasarc.matches("hk/ixpe01002901_det3_gti_v02.fits.gz", att)
    assert not heasarc.matches("hk/ixpe01002901_all_att_v03.fits.gz", att)
    assert not heasarc.matches("event_l1/ixpe01002901_det1_evt1_v02.fits.gz", "event_l2/*")


def test_the_folder_index_is_read_as_heasarc_serves_it(monkeypatch):
    """HEASARC's simple-list index of 01002901 (2026-11-29, verbatim but for the README line): the
    absolute parent link and the sort links are not entries; a folder's link ends in ``/``."""
    page = """<!DOCTYPE HTML PUBLIC "-//W3C//DTD HTML 3.2 Final//EN">
<html>
 <head>
  <title>Index of /FTP/ixpe/data/obs/01/01002901</title>
 </head>
 <body>
<h1>Index of /FTP/ixpe/data/obs/01/01002901</h1>
<ul><li><a href="/FTP/ixpe/data/obs/01/"> Parent Directory</a></li>
<li><a href="?C=N;O=D"> Name</a></li>
<li><a href="mailto:x@example.org"> mail</a></li>
<li><a href="README"> README</a></li>
<li><a href="auxil/"> auxil/</a></li>
<li><a href="event_l1/"> event_l1/</a></li>
<li><a href="event_l2/"> event_l2/</a></li>
<li><a href="hk/"> hk/</a></li>
</ul>
</body></html>
"""
    asked = []
    monkeypatch.setattr(heasarc, "_get", lambda url, timeout_s, deadline=None: asked.append(url) or page)
    url = "https://heasarc.gsfc.nasa.gov/FTP/ixpe/data/obs/01//01002901/"
    assert heasarc.list_folder(url) == (["README"], ["auxil", "event_l1", "event_l2", "hk"])
    assert asked == [url + "?F=0"]


@pytest.mark.live
def test_live_the_ixpe_selection_of_01002901_holds_what_a_level2_analysis_reads():
    """The archive's own folder index: the selection lists the three level-2 events and the three
    attitude files, and nothing from event_l1/ or the rest of hk/ (listing only, no download)."""
    url = "https://heasarc.gsfc.nasa.gov/FTP/ixpe/data/obs/01//01002901/"
    rels = heasarc.select(url, heasarc.IXPE_FETCH, timeout_s=60)
    assert [r for r in rels if r.startswith("event_l2/")] == [
        f"event_l2/ixpe01002901_det{n}_evt2_v02.fits.gz" for n in (1, 2, 3)]
    assert [r for r in rels if r.startswith("hk/")] == [
        "hk/ixpe01002901_all_orb_v03.fits.gz", *(f"hk/ixpe01002901_det{n}_att_v03.fits.gz" for n in (1, 2, 3))]
    assert "auxil/tape.cat" in rels and not any(r.startswith("event_l1/") for r in rels)
    assert all(any(heasarc.matches(r, p) for r in rels) for p in heasarc.IXPE_NEED)


@pytest.mark.live
def test_live_the_nicer_selection_of_6643010101_holds_what_nicerl2_reads():
    """The archive's own folder index (listing only): every MPU's unfiltered events and housekeeping and the
    auxil/ files; nothing from xti/event_cl/ (the archive's cleaned events), xti/products/ or log/."""
    url = "https://heasarc.gsfc.nasa.gov/FTP/nicer/data/obs/2023_05//6643010101/"
    rels = heasarc.select(url, heasarc.NICER_FETCH, timeout_s=60)
    assert [r for r in rels if r.startswith("xti/event_uf/")] == [
        f"xti/event_uf/ni6643010101_0mpu{n}_uf.evt.gz" for n in range(7)]
    assert [r for r in rels if r.startswith("xti/hk/")] == [f"xti/hk/ni6643010101_0mpu{n}.hk.gz" for n in range(7)]
    assert {"auxil/ni6643010101.att.gz", "auxil/ni6643010101.mkf.gz", "auxil/ni6643010101.orb.gz"} <= set(rels)
    assert not any(r.startswith(("xti/event_cl/", "xti/products/", "log/")) for r in rels)
    assert all(any(heasarc.matches(r, p) for r in rels) for p in heasarc.NICER_NEED)


@pytest.mark.live
def test_live_the_nustar_selection_of_30702017002_holds_what_nuproducts_reads():
    """The archive's own folder index (listing only): event_cl/, auxil/ and the FPM and OBEB housekeeping;
    nothing from event_uf/ and no other hk/ file."""
    url = "https://heasarc.gsfc.nasa.gov/FTP/nustar/data/obs/07/3//30702017002/"
    rels = heasarc.select(url, heasarc.NUSTAR_FETCH, timeout_s=60)
    assert [r for r in rels if r.startswith("hk/")] == [
        "hk/nu30702017002A_fpm.hk.gz", "hk/nu30702017002B_fpm.hk.gz", "hk/nu30702017002_obeb.hk.gz"]
    assert {"event_cl/nu30702017002A01_cl.evt.gz", "event_cl/nu30702017002B01_cl.evt.gz",
            "auxil/nu30702017002_att.fits.gz", "auxil/nu30702017002_orb.fits.gz"} <= set(rels)
    assert not any(r.startswith("event_uf/") or "/" not in r for r in rels)
    assert all(any(heasarc.matches(r, p) for r in rels) for p in heasarc.NUSTAR_NEED)


@pytest.mark.live
@pytest.mark.parametrize("host", ["heasarc", "aws"])
def test_live_a_small_file_streams_whole_from_each_host(tmp_path, host):
    """NICER 4690010101's orbit file (8.9 kB) through the real opener: the same bytes on HEASARC's HTTPS
    archive and its S3 copy, its Content-Length met."""
    url = "https://heasarc.gsfc.nasa.gov/FTP/nicer/data/obs/2022_02//4690010101/"
    source = heasarc._source(url, "auxil/ni4690010101.orb.gz", host)
    n = heasarc._stream(source, str(tmp_path / "orb.gz"), stall_s=60, deadline=time.monotonic() + 120)
    assert n == 8889 and gzip.decompress((tmp_path / "orb.gz").read_bytes())[:6] == b"SIMPLE"
