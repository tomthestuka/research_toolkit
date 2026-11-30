"""acquire against a fake archive (the ``_heasarc`` seam) and a throwaway store (root conftest
``store``): what a download stores, when it is answered from the store, and every refusal."""

import gzip
import os
import posixpath
from pathlib import PurePosixPath

import pytest

import storelib
from heasarc_utils.lib import heasarc
from heasarc_utils.lib.heasarc_help import ALGORITHM_VERSION, KIND, TOOL, acquire

# The level-2 file each mission's download holds, below its ObsID folder. Fresh archive downloads are
# gzipped (the live run of 2026-06-17 confirmed this); acquire gunzips them, so the stored file is the
# plain twin (``_plain``).
LEVEL2_REL = {
    "ixpe": "event_l2/ixpe{obsid}_det1_evt2_v01.fits.gz",
    "nicer": "xti/event_cl/ni{obsid}_0mpu7_cl.evt.gz",
    "nustar": "event_cl/nu{obsid}A01_cl.evt.gz",
}
OBSID = {"ixpe": "01002901", "nicer": "4690010101", "nustar": "30702017002"}
# Where HEASARC's archive keeps each ObsID below the mission (the access_url locate_data returned for
# these ObsIDs, 2026-11-04).
TREE = {"ixpe": "data/obs/01", "nicer": "data/obs/2022_02", "nustar": "data/obs/07/3"}
IXPE_LOCKED_REL = "event_l2/ixpe{obsid}_det1_evt2_v03.fits.gz" + heasarc.LOCK_SUFFIX
# The Level-1 attitude files an IXPE download must hold (ixpecalcarf's attfiles), one per detector unit.
# The level-2 events of the other two detector units and the Level-1 attitude files (ixpecalcarf's
# attfiles), one per detector unit: an IXPE download must hold them all.
IXPE_REST = [*(f"event_l2/ixpe{{obsid}}_det{n}_evt2_v01.fits.gz" for n in (2, 3)),
            *(f"hk/ixpe{{obsid}}_det{n}_att_v03.fits.gz" for n in (1, 2, 3)), "hk/ixpe{obsid}_all_orb_v03.fits.gz"]
IXPE_REST_LOCKED = [rel + heasarc.LOCK_SUFFIX for rel in IXPE_REST]
# What a fake archive serves for a mission when a test names no files.
DEFAULT_FILES = {"ixpe": [LEVEL2_REL["ixpe"], *IXPE_REST], "nicer": [LEVEL2_REL["nicer"]],
                 "nustar": [LEVEL2_REL["nustar"]]}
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


def _write(path, data=None, *, softver=SOFTVER):
    """A fixture file: an event file (``.fits``/``.evt``) is a FITS file stating ``softver``, anything
    else one byte; a ``.gz`` path gets valid gzip content (as an archive download has)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    plain = path[:-3] if path.endswith(".gz") else path
    if data is None:
        data = _fits(softver) if plain.endswith((".fits", ".evt")) else b"x"
    with (gzip.open(path, "wb") if path.endswith(".gz") else open(path, "wb")) as fh:
        fh.write(data)


def _row(processing_date, public_date=None):
    """A master-table row as astroquery's table answers ``table[column][0]``."""
    return {"processing_date": [processing_date], "software_version": [SOFTVER],
            "caldb_version": [CALDBVER], "public_date": [public_date if public_date is not None else 60000.0]}


def _links(base: str) -> dict:
    """What astroquery 0.4.11's ``locate_data`` answers for an ObsID: its link, and the SciServer and S3
    columns it derives from that link (``/FTP/<path>``; ``<S3 URL scheme>nasa-heasarc/<path>``). The S3
    column's scheme is an opaque stand-in here (the toolkit's store-access check refuses an S3 URL in
    its code): the engine only appends a file's path to each column's own ObsID value."""
    sciserver = f"/FTP/{base.split('FTP/')[1]}".replace("//", "/")
    return {"access_url": [base], "sciserver": [sciserver], "aws": [f"mirror://nasa-heasarc/{sciserver[5:]}"],
            "error_message": [""]}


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


def _fake(mission, obsid, *, processing_date, found=True, files=None, folder=None, public_date=None,
          downloads=None, tree=None, softver=SOFTVER, requested=None, flat=False, lost=(), listed=None):
    """A fake Heasarc: its row carries ``processing_date`` (unique per test, so each test's recipe is
    its own); its archive serves ``files`` (default: ``DEFAULT_FILES``) below the ObsID folder. A link to
    the ObsID folder lands every file under ``<location>/<obsid>/``; a link to one file lands it there
    too (the HEASARC tar), or at ``<location>/<name>`` with ``flat`` (S3, SciServer), or both with
    ``flat="both"`` (no host does: a landing that cannot be told apart). A file in ``lost``
    is listed but never delivered. ``requested`` collects every link downloaded, ``listed`` every
    folder index read. Returns
    ``(the class, its folder index)``."""
    served = [r.format(obsid=obsid) for r in (files if files is not None else DEFAULT_FILES[mission])]
    base = _url(folder or mission, obsid, tree=tree or TREE.get(mission, "data/obs"))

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

        @classmethod
        def download_data(cls, links, location=None, host=None):
            if downloads is not None:
                downloads.append(cls.timeout)
            column = {None: "access_url", "heasarc": "access_url"}.get(host, host)  # astroquery's host column
            root = _links(base)[column][0]
            for url, link in zip(map(str, links["access_url"]), map(str, links[column])):
                if requested is not None:
                    requested.append(url)
                assert url.startswith(base) and link.startswith(root), (url, link)
                rel = link[len(root):]
                assert rel == url[len(base):], "every host's column names the same file"
                for f in served:
                    if f in lost or (rel and f != rel):
                        continue
                    # astroquery unpacks the observation as <location>/<obsid>/ (every host)
                    if not (rel and flat) or flat == "both":
                        _write(os.path.join(location, obsid, f), softver=softver)
                    if rel and flat:
                        _write(os.path.join(location, posixpath.basename(f)), softver=softver)

    def index(url, timeout_s):
        if listed is not None:
            listed.append(url[len(base):])
        return _index(base, served, url)

    return FakeHeasarc, index


@pytest.fixture
def archive(store, tmp_path, monkeypatch):
    """Install a fake archive: ``archive(mission, obsid, **fake)``; the working folder is the test's."""
    monkeypatch.chdir(tmp_path)
    date = 61000 + int(store["tag"][:6], 16) / 2 ** 24  # a processing date of this test alone

    def install(mission, obsid, **fake):
        fake.setdefault("processing_date", date)
        cls, index = _fake(mission, obsid, **fake)
        monkeypatch.setattr(heasarc, "_heasarc", lambda: cls)
        monkeypatch.setattr(heasarc, "_get", index)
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
    level2 = _plain(LEVEL2_REL[mission].format(obsid=obsid))
    assert summary["level2_evt"]["key"] == f"{storelib.product_folder(record)}/{level2}"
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
    archive("nicer", OBSID["nicer"], files=["auxil/other.txt"])
    with pytest.raises(heasarc.HeasarcError, match="NICER level-2 cleaned event"):
        acquire(OBSID["nicer"], "nicer")
    state, reason, _ = _own_product(archive)
    assert state == "failed" and "NICER level-2 cleaned event" in reason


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


def test_timeout_threads_to_the_download(archive):
    """The value acquire is given reaches astroquery's ``timeout`` at download time."""
    captured = []
    archive("ixpe", OBSID["ixpe"], downloads=captured)
    acquire(OBSID["ixpe"], "ixpe", timeout_s=900.0)
    assert captured and set(captured) == {900.0}


def test_timeout_default_in_every_layer():
    """Omitted, the timeout is 1800 s at every layer, never astroquery's factory 30 s."""
    import inspect

    for fn in (acquire, heasarc.download_obsid, heasarc.download):
        assert inspect.signature(fn).parameters["timeout_s"].default == 1800.0, fn.__name__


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
    assert _declared_keys() >= {"obsid", "mission", "record", "level2_evt", "downloaded", "locked", "archive",
                                "files", "days_until_public", "note"}


def test_the_manifest_names_the_tool_its_version_and_its_store():
    from heasarc_utils.skills import TOOL_MANIFEST

    entry = TOOL_MANIFEST[TOOL]
    assert entry["writes"] == ["db"] and entry["algorithm_version"] == ALGORITHM_VERSION
    schema = entry["args_schema"]
    assert schema["properties"]["timeout_s"]["type"] == "number"
    assert "1800" in schema["properties"]["timeout_s"]["description"]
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
    assert first["level2_evt"]["key"].endswith(".fits.gz.gpg") and 71 <= first["days_until_public"] <= 73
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
            files=[IXPE_LOCKED_REL, LEVEL2_REL["ixpe"].replace("v01", "v03"), *IXPE_REST])
    summary = acquire(obsid, "ixpe")
    assert summary["locked"] is False and not heasarc.is_locked(summary["level2_evt"]["key"])


def test_a_mission_profile_is_all_a_mission_needs(archive, monkeypatch):
    obsid = "999"
    monkeypatch.setitem(heasarc.MISSIONS, "ixpe", heasarc.MissionProfile(
        catalog="newmaster", level2=lambda paths, oid: heasarc._one(paths, oid, "data", "evt.fits", "event")))
    archive("ixpe", obsid, files=["data/evt.fits"], tree="data/obs")
    summary = acquire(obsid, "ixpe")
    assert summary["level2_evt"]["key"].endswith("/data/evt.fits")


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
    ("nicer", ["xti/event_cl/ni4690010101_0mpu7_cl.evt.gpg", "xti/event_cl/ni4690010101_0mpu7_cl.evt"],
     "xti/event_cl/ni4690010101_0mpu7_cl.evt"),
    ("nustar", ["event_cl/sub/nu30702017002A01_cl.evt", "event_cl/nu30702017002A01_cl.evt.gz"],
     "event_cl/nu30702017002A01_cl.evt.gz"),
])
def test_each_mission_names_its_level2_event_among_the_files(mission, paths, found):
    assert heasarc.MISSIONS[mission].level2(paths, OBSID[mission]) == found


# ── what an IXPE download fetches (user ruling 2026-11-29, "L2 only") ────────


@pytest.mark.parametrize("host, flat", [(None, False), ("aws", True), ("sciserver", True)],
                         ids=["heasarc-tar", "s3", "sciserver"])
def test_an_ixpe_download_fetches_only_what_a_level2_analysis_reads(archive, tmp_path, host, flat):
    """Of HEASARC's ObsID folder, an IXPE acquire downloads and stores event_l2/, auxil/, the README and
    the three hk/ attitude files, each by its own link: event_l1/ and the other hk/ files are never
    requested. Both ways a host lands a file link give the same product."""
    obsid, requested, listed = OBSID["ixpe"], [], []
    archive("ixpe", obsid, files=IXPE_ARCHIVE, requested=requested, flat=flat, listed=listed)
    summary = acquire(obsid, "ixpe", host=host)

    served = [r.format(obsid=obsid) for r in IXPE_ARCHIVE]
    wanted = sorted(r for r in served if r.startswith(("event_l2/", "auxil/")) or r == "README"
                    or "_att_" in r or "_all_orb_" in r)
    assert len(wanted) == 3 + 10 + 1 + 3 + 1
    base = _url("ixpe", obsid)
    assert sorted(u[len(base):] for u in requested) == wanted, "one link per wanted file, nothing else"
    assert sorted(listed) == ["?F=0", "auxil/?F=0", "event_l2/?F=0", "hk/?F=0"], "event_l1/ is never listed"
    [folder] = storelib.stage_in(summary["record"], tmp_path / "in")
    stored = sorted(str(p.relative_to(folder)) for p in folder.rglob("*") if p.is_file())
    assert stored == sorted([_plain(r) for r in wanted] + ["recipe.json"])
    assert summary["files"] == len(wanted)
    assert summary["level2_evt"]["key"].endswith(f"/event_l2/ixpe{obsid}_det1_evt2_v02.fits")
    assert (folder / f"hk/ixpe{obsid}_det2_att_v03.fits").read_bytes() == _fits(), "gunzipped at its path"


@pytest.mark.parametrize("absent", ["_det2_att_", "_det3_evt2_", "_all_orb_"])
def test_an_ixpe_observation_lacking_a_detectors_file_downloads_nothing(archive, absent):
    obsid, requested = OBSID["ixpe"], []
    archive("ixpe", obsid, files=[r for r in IXPE_ARCHIVE if absent not in r], requested=requested)
    with pytest.raises(heasarc.HeasarcError, match=absent):
        acquire(obsid, "ixpe")
    assert requested == []
    state, reason, _ = _own_product(archive)
    assert state == "failed" and absent in reason


def test_a_listed_file_the_download_does_not_deliver_stores_nothing(archive):
    obsid = OBSID["ixpe"]
    archive("ixpe", obsid, files=IXPE_ARCHIVE, lost=("auxil/tape.cat",))
    with pytest.raises(heasarc.HeasarcError, match="auxil/tape.cat yielded 0 files"):
        acquire(obsid, "ixpe")
    assert _own_product(archive)[0] == "failed"


def test_a_file_landing_twice_in_its_download_stores_nothing(archive):
    archive("ixpe", OBSID["ixpe"], files=IXPE_ARCHIVE, flat="both")
    with pytest.raises(heasarc.HeasarcError, match="yielded 2 files of that name"):
        acquire(OBSID["ixpe"], "ixpe")
    assert _own_product(archive)[0] == "failed"


@pytest.mark.parametrize("mission", ["nicer", "nustar"])
def test_nicer_and_nustar_store_the_whole_obsid_folder(archive, tmp_path, mission):
    obsid, requested = OBSID[mission], []
    served = [LEVEL2_REL[mission], "hk/other.hk.gz", "event_uf/raw.evt.gz", "README"]
    archive(mission, obsid, files=served, requested=requested)
    summary = acquire(obsid, mission)
    assert requested == [_url(mission, obsid)], "one link: the ObsID folder"
    [folder] = storelib.stage_in(summary["record"], tmp_path / "in")
    assert sorted(str(p.relative_to(folder)) for p in folder.rglob("*") if p.is_file()) == sorted(
        [_plain(r.format(obsid=obsid)) for r in served] + ["recipe.json"])


@pytest.mark.parametrize("host, flat", [(None, False), ("aws", True), ("sciserver", True)])
def test_download_obsid_lands_the_selection_at_its_paths_on_every_host(tmp_path, monkeypatch, host, flat):
    """No store: the engine alone, through astroquery's links table (built in the host's own column)."""
    obsid, requested = OBSID["ixpe"], []
    cls, index = _fake("ixpe", obsid, processing_date=61000.0, files=IXPE_ARCHIVE, requested=requested, flat=flat)
    monkeypatch.setattr(heasarc, "_heasarc", lambda: cls)
    monkeypatch.setattr(heasarc, "_get", index)
    paths = heasarc.download_obsid(cls.locate_data(None), obsid, str(tmp_path), fetch=heasarc.IXPE_FETCH,
                                   need=heasarc.IXPE_NEED, host=host)
    wanted = sorted(_plain(r.format(obsid=obsid)) for r in IXPE_ARCHIVE
                    if r.startswith(("event_l2/", "auxil/")) or r == "README" or "_att_" in r or "_all_orb_" in r)
    assert paths == wanted and len(requested) == len(wanted)
    assert not (tmp_path / ".download").exists()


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
    monkeypatch.setattr(heasarc, "_get", lambda url, timeout_s: asked.append(url) or page)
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
