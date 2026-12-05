"""HEASARC acquire engine — authoritative ObsID resolution + per-file streamed download.

``astroquery.heasarc`` resolves an ObsID, for any mission, to its master-table row and its archive link
(``query_tap -> locate_data``; https://astroquery.readthedocs.io/en/stable/heasarc/heasarc.html). The
archive's own link names the mission folder and tree (``.../FTP/ixpe/data/obs/01/01002901/``). The
download is this module's own: the files a mission's analysis reads are selected from the archive's
HTTPS folder index (:func:`select`) and each is streamed to a file in blocks (:func:`download_obsid`),
from HEASARC's HTTPS area, its copy on AWS S3 (over HTTPS) or the SciServer mount, so memory never grows
with a file's size. A transfer with no byte for :data:`STALL_S` seconds, or past the call's
``timeout_s``, fails loudly. (astroquery's own ``download_data`` is not used: on the HEASARC host it
requests one tar of every link and reads the whole answer into memory before writing it, astroquery
0.4.11 ``_download_heasarc`` -> ``_download_file(..., verbose=False)`` -> ``f.write(response.content)``.)

The only per-mission knowledge — the master-table name, which file is the representative event file (the
level-2 event of IXPE and NuSTAR, MPU 0's unfiltered events of NICER), and which files of the ObsID folder a
download fetches — lives in the ``MissionProfile`` registry
(``MISSIONS``, keyed by HEASARC's name for the mission), the single extension point here.

The master-table row also states the observation's processing (``processing_date``,
``software_version``, ``caldb_version``) and when it becomes public (``public_date``), columns all
three registered master tables carry (HEASARC TAP schema, checked 2026-11-10): :func:`archive_state`
reads them, and ``heasarc_help.acquire`` makes them part of what identifies a download, so a
reprocessed or newly public observation is a new product.

``astroquery`` is imported lazily (via :func:`_heasarc`) so this module imports cleanly without it and
tests can inject a fake.
"""

from __future__ import annotations

import fnmatch
import glob
import gzip
import http.client
import io
import math
import os
import posixpath
import re
import shutil
import time
import urllib.error
import urllib.parse
import urllib.request
import zlib
from dataclasses import dataclass
from datetime import datetime, timezone
from html.parser import HTMLParser
from typing import Callable

#: Encryption wrapper a file may arrive in: HEASARC serves an observation still inside its
#: proprietary period GPG-encrypted (``....fits.gz.gpg``).
LOCK_SUFFIX = ".gpg"

__all__ = ["HeasarcError", "MissionProfile", "MISSIONS", "LOCK_SUFFIX", "split_lock", "is_locked",
           "profile", "resolve", "archive_state", "file_state", "state_mismatch", "archive_path", "download_obsid",
           "gunzip_tree", "discover_master", "mjd_now", "matches", "list_folder", "select", "STALL_S",
           "TIMEOUT_S", "IXPE_FETCH", "IXPE_NEED", "NICER_FETCH", "NICER_NEED", "NUSTAR_FETCH", "NUSTAR_NEED"]


def split_lock(name: str) -> tuple[str, bool]:
    """``(name without the encryption wrapper, whether it had one)``: ``"x.fits.gz.gpg"`` ->
    ``("x.fits.gz", True)``. Exactly :data:`LOCK_SUFFIX` is recognised."""
    if name.endswith(LOCK_SUFFIX):
        return name[: -len(LOCK_SUFFIX)], True
    return name, False


def is_locked(path: str) -> bool:
    """Whether ``path`` names an encrypted (unreadable as is) file."""
    return split_lock(os.path.basename(path))[1]


class HeasarcError(Exception):
    """Raised when resolution or download cannot produce the expected data."""


def _heasarc():
    """Lazy accessor for the astroquery Heasarc class (the test seam)."""
    from astroquery.heasarc import Heasarc  # imported only when actually acquiring
    return Heasarc


# --------------------------------------------------------------------------- #
# Mission-agnostic engine
# --------------------------------------------------------------------------- #
def resolve(catalog: str, obsid: str):
    """Resolve an ObsID via a HEASARC master table: ``(its row, as a table; its download links)``.

    Looks the ObsID up in ``catalog`` with a TAP/ADQL query and returns the row with the
    ``locate_data`` links. ``query_tap`` is used (not ``query_region`` with
    ``column_filters``, which drops the filter for a position-less query — verified
    against the installed astroquery v0.4.x); ``SELECT *`` carries the ``__row``
    column that ``locate_data`` requires. Raises :class:`HeasarcError` if the
    ObsID is not found (no fabrication — a missing ObsID fails loudly).
    """
    obsid = str(obsid)
    if not obsid.isalnum():  # ADQL is string-formatted; keep the literal safe
        raise HeasarcError(f"invalid obsid {obsid!r} (expected alphanumeric)")
    heasarc = _heasarc()
    tab = heasarc.query_tap(
        f"SELECT * FROM {catalog} WHERE obsid='{obsid}'"
    ).to_table()
    if tab is None or len(tab) == 0:
        raise HeasarcError(
            f"ObsID {obsid!r} not found in HEASARC catalog {catalog!r}"
        )
    return tab, heasarc.locate_data(tab, catalog_name=catalog)


def mjd_now() -> float:
    """The current time as a Modified Julian Date."""
    return (datetime.now(timezone.utc) - datetime(1858, 11, 17, tzinfo=timezone.utc)).total_seconds() / 86400.0


def _cell(tab, column):
    """The first row's ``column`` as a plain Python value; ``None`` when the table lacks it or the
    cell is masked or blank."""
    try:
        value = tab[column][0]
    except (KeyError, IndexError, TypeError, ValueError):
        return None
    if value is None or getattr(value, "mask", False) is True or type(value).__name__ == "MaskedConstant":
        return None
    if hasattr(value, "item"):
        value = value.item()
    if isinstance(value, bytes):
        value = value.decode("ascii", "replace")
    if isinstance(value, str):
        return value.strip() or None
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def archive_state(tab) -> dict:
    """What the master-table row says about the archive's copy of the observation:
    ``{"processing_date", "software_version", "caldb_version", "public_date"}`` (MJDs as floats, the
    versions as the archive spells them; ``None`` where the row holds nothing). The archive replaces
    files in place when it reprocesses an observation, and these columns are what changes then."""
    out = {name: _cell(tab, name)
           for name in ("processing_date", "software_version", "caldb_version", "public_date")}
    for name in ("processing_date", "public_date"):
        if out[name] is not None:
            try:
                out[name] = float(out[name])
            except (TypeError, ValueError):
                out[name] = None
    return out


def archive_path(links, obsid: str) -> tuple[str, list[str]]:
    """``(mission folder, tree)`` of an ObsID as HEASARC's archive holds it, read from the
    ``access_url`` of ``links`` (``.../FTP/<mission>/<tree...>/<obsid>/``): the folder names the
    local copy clones. Raises :class:`HeasarcError` with the archive's own message for a row that
    carries one (an ObsID with no products yet), and for links that disagree or do not end in the
    ObsID."""
    urls = [str(u) for u in links["access_url"]]
    errors = [str(e) for e in (links["error_message"] if "error_message" in getattr(links, "colnames", links) else [])]
    found = set()
    for i, url in enumerate(urls):
        if i < len(errors) and errors[i].strip():
            raise HeasarcError(f"HEASARC has no data for ObsID {obsid!r}: {errors[i].strip()}")
        parts = [p for p in url.split("FTP/", 1)[-1].split("/") if p]
        if "FTP/" not in url or len(parts) < 2 or parts[-1] != str(obsid):
            raise HeasarcError(f"archive link {url!r} is not .../FTP/<mission>/.../{obsid}/")
        found.add((parts[0], tuple(parts[1:-1])))
    if len(found) != 1:
        raise HeasarcError(f"archive links for ObsID {obsid!r} name {len(found)} places: {sorted(found)}")
    folder, tree = found.pop()
    return folder, list(tree)


def gunzip_tree(obs_dir: str) -> int:
    """Decompress every ``*.gz`` under the ObsID directory in place; return the count.

    Fresh HEASARC downloads arrive gzipped (``*.evt.gz`` / ``*.fits.gz``); acquire
    decompresses them here so downstream reduction and the level-2 derivers operate
    on plain files. Each ``<name>.gz`` becomes ``<name>`` and the compressed copy is
    removed. Decompression writes a ``.part`` sidecar first and renames on success,
    so an interrupted gunzip leaves the original ``.gz`` intact rather than a
    half-written file masquerading as data.
    """
    root = str(obs_dir)
    count = 0
    for gz in sorted(glob.glob(os.path.join(root, "**", "*.gz"), recursive=True)):
        dest = gz[:-3]                      # strip the trailing ".gz"
        part = dest + ".part"
        try:
            with gzip.open(gz, "rb") as fin, open(part, "wb") as fout:
                shutil.copyfileobj(fin, fout, length=_BLOCK)
        except (OSError, EOFError, zlib.error) as exc:  # cut short, not gzip, corrupt, or a full disk
            raise HeasarcError(f"{os.path.relpath(gz, root)} could not be gunzipped ({exc!r}); nothing is "
                               "stored") from exc
        os.replace(part, dest)
        os.remove(gz)
        count += 1
    return count


def discover_master(mission: str):
    """List candidate HEASARC master tables for a mission name (authoring aid).

    Convenience for registering a new :class:`MissionProfile`; not used on the
    download path. Returns whatever ``Heasarc.list_catalogs`` yields.
    """
    return _heasarc().list_catalogs(master=True, keywords=mission)


# --------------------------------------------------------------------------- #
# The extension point: per-mission profiles
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class MissionProfile:
    """A mission's acquire knowledge: master table, representative event file, and what a download fetches.

    ``fetch`` holds glob patterns (:func:`matches`) of the paths below the ObsID folder a download
    fetches (what the mission's analysis reads, never the whole folder). ``need`` holds patterns each of
    which must match a fetched file, else the download fails before any transfer (so a needed file is
    never silently missing)."""
    catalog: str                                  # HEASARC master-table name
    events: Callable[[list[str], str], str]       # (paths below the ObsID folder, obsid) -> one of them
    fetch: tuple[str, ...]
    need: tuple[str, ...] = ()


def _pick(matches: list[str]) -> str | None:
    """Pick a single representative file: usable over encrypted, then uncompressed over its ``.gz``
    twin (:func:`gunzip_tree` normally leaves only the plain file; the rule stays gz-tolerant). A file
    still wrapped in ``.gpg`` ranks last, so a decrypted copy wins whenever one exists."""
    if not matches:
        return None
    usable = [m for m in matches if not is_locked(m)]
    for tier in (usable, matches):
        if tier:
            plain = [m for m in tier if not m.endswith(".gz")]
            return sorted(plain or tier)[0]
    return None


def _in(paths: list[str], folder: str, pattern: str) -> list[str]:
    """The ``paths`` lying directly in ``folder`` whose name matches the glob ``pattern``."""
    return [p for p in paths if posixpath.dirname(p) == folder and fnmatch.fnmatchcase(posixpath.basename(p), pattern)]


def _one(paths: list[str], obsid: str, folder: str, pattern: str, what: str) -> str:
    """The representative file matching ``folder/pattern`` among ``paths``; else raise. The pattern is
    wrapper-agnostic (it ends in ``*``), so an encrypted copy is found when it is all that was served."""
    found = _pick(_in(paths, folder, pattern))
    if found is None:
        raise HeasarcError(f"no {what} for ObsID {obsid!r} (looked for {folder}/{pattern})")
    return found


# base det1 level-2 event (compressed or not); excludes _rej/_src/_bkg/_pcube/_pha.
# Matched against the name with any encryption wrapper split off, so a proprietary
# observation served as ``....fits.gz.gpg`` is recognised as the level-2 event it is.
_IXPE_BASE_EVT = re.compile(r"_det1_evt2_(?P<ver>v\d+)\.fits(?:\.gz)?$")


def _ixpe_events(paths: list[str], obsid: str) -> str:
    cands = [p for p in _in(paths, "event_l2", f"ixpe{obsid}_det1_evt2_*.fits*")
             if _IXPE_BASE_EVT.search(split_lock(posixpath.basename(p))[0])]
    base = _pick(cands)
    if base is None:
        raise HeasarcError(f"no IXPE level-2 event for ObsID {obsid!r}")
    return base


def _nicer_events(paths: list[str], obsid: str) -> str:
    """MPU 0's unfiltered events (the lowest MPU the download holds): a NICER download holds what ``nicerl2``
    reads, no level-2 event (``xti/event_uf/ni<obsid>_0mpu<n>_uf.evt``; its headers carry the archive's
    ``SOFTVER``/``CALDBVER``, checked on 1200120103 and 1133010132, 2026-12-04)."""
    return _one(paths, obsid, "xti/event_uf", f"ni{obsid}_0mpu?_uf.evt*", "NICER unfiltered event file")


def _nustar_events(paths: list[str], obsid: str) -> str:
    return _one(paths, obsid, "event_cl", f"nu{obsid}A01_cl.evt*", "NuSTAR level-2 cleaned event (FPMA)")


#: Keyed by HEASARC's name for the mission, which is also its archive folder
#: (``https://heasarc.gsfc.nasa.gov/FTP/<name>/``) and the store's bucket; ``acquire`` refuses a link
#: naming another. A new mission: its master table (``discover_master``) and its representative
#: event file here. Chandra (``chanmaster``) and MAXI (``maximaster``) are on HEASARC; MAXI's
#: master table returns no ``locate_data`` link for its rows (checked 2026-11-04), so it needs a locator
#: of its own before this engine can fetch it.
#: What an IXPE level-2 analysis reads (user ruling 2026-11-29, "L2 only"): the level-2 events of the
#: three detector units, the auxiliary files, the observation's README when it has one, and the Level-1
#: attitude files ``ixpecalcarf`` takes as ``attfiles`` (HEASoft help ``ixpecalcarf.py``: "Full path name
#: of an input Level 1 attitude file"; HEASARC keeps them as ``hk/ixpe<obsid>_det<n>_att_v<NN>.fits.gz``,
#: checked 2026-11-29 on 01002901), and the orbit files ``hk/ixpe<obsid>_all_orb_v<NN>.fits.gz``
#: ``barycorr`` takes as ``orbitfiles`` (main's ruling 2026-11-29; one per segment of a segmented
#: observation, e.g. 02007899). Nothing from ``event_l1/`` (29 GiB of 35 for 01002901) and no other
#: ``hk/`` file is fetched. The trailing ``*`` keeps each pattern tolerant of ``.gz`` and ``.gpg``.
#: Every pattern of ``IXPE_NEED`` matched in the four listings checked 2026-11-29 (01002901, 02007899,
#: 03005801, 01250101).
IXPE_FETCH = ("event_l2/*", "auxil/*", "README*", "readme*", "hk/*_det[123]_att_*.fits*",
              "hk/*_all_orb_*.fits*")
IXPE_NEED = (*(f"{folder}/*_det{n}_{kind}_*.fits*" for n in (1, 2, 3)
               for folder, kind in (("event_l2", "evt2"), ("hk", "att"))), "hk/*_all_orb_*.fits*")

#: What NICER's level-2 reduction reads (user ruling 2026-12-05: download and reduction are separate steps;
#: ``xspec_utils.nicer_l2`` runs ``nicerl2`` on this download and every NICER spectrum or light curve reads its
#: level-2 product). HEASARC does not reprocess old NICER data: "improvements are not regularly applied to old
#: data in the archive ... it is always recommended to run nicerl2 on fresh data that you obtain from the NICER
#: archive" (https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/nicerl2/); an old processing's cleaned
#: events lack the FPM_SEL extension ``nicerarf`` reads and its filter file the SOLAR_PHI column SCORPEON reads
#: (1200120103, 1133010132, 2026-12-04). ``nicerl2`` expects "the standard NICER directory layout:
#: uncalibrated event files in $INDIR/xti/event_uf; MPU housekeeping data in $INDIR/xti/hk; and auxiliary
#: files in $INDIR/auxil/", reads the filter file ``mkfile`` (``$INDIR/auxil/ni$OBSID.mkf``), the orbit file
#: ``orbfile`` (``$INDIR/auxil/ni$OBSID.orb``) and the attitude file ``attfile`` (``$INDIR/auxil/ni$OBSID.att``)
#: (HEASoft help ``nicerl2``); ``nicerarf`` later takes the attitude as ``attfile`` and ``barycorr`` the orbit
#: file. So: every file of ``xti/event_uf/`` (each MPU's unfiltered events), ``xti/hk/`` (each MPU's
#: housekeeping) and ``auxil/`` (attitude, orbit, filter and catalog files). Not fetched: the archive's own
#: reduction, ``xti/event_cl/`` (cleaned and ufa events) and ``xti/products/``, which may be of an old
#: processing, and ``log/``. Needed: an unfiltered event file, a housekeeping file, the filter, attitude and
#: orbit files (all present in 6643010101, 1200120103 and 1133010132, checked 2026-11-30 and 2026-12-04).
NICER_FETCH = ("xti/event_uf/*", "xti/hk/*", "auxil/*")
NICER_NEED = ("xti/event_uf/*_0mpu?_uf.evt*", "xti/hk/*_0mpu?.hk*", "auxil/*.mkf*", "auxil/*.att*",
              "auxil/*.orb*")
#: What a NuSTAR analysis from the cleaned events reads (user ruling 2026-11-30): ``nuproducts`` reads,
#: by default from its input directory, the cleaned event ``<stem><A|B>01_cl.evt``, the housekeeping file
#: ``<stem><A|B>_fpm.hk``, the optical-axis file ``<stem><A|B>_oa.fits``, the DET1 reference file
#: ``<stem><A|B>_det1.fits``, the mast aspect file ``<stem>_mast.fits``, the attitude file
#: ``<stem>_att.fits``, the OBEB housekeeping file ``<stem>_obeb.hk`` (numkarf, ``arfmlicorr=yes``) and the
#: orbit file ``<stem>_orb.fits`` (``barycorr=yes``; its example passes ``<stem>A.attorb``) (HEASoft help
#: ``nuproducts``; the stems from HEASoft 6.37.1's ``nuproducts`` ``%InFilesExt`` and ``libnustarperl.pl``).
#: The archive keeps the event-derived ones in ``event_cl/``, the attitude and orbit in ``auxil/``, the
#: housekeeping in ``hk/`` (checked 2026-11-30 on 10002008001, 30702017002, 80902318002). So: every file of
#: ``event_cl/`` (each mode's cleaned events and GTIs, the mast, PSD, mkf and attorb files) and ``auxil/``,
#: and from ``hk/`` only the ``_fpm.hk`` and ``_obeb.hk`` files. Not fetched: ``event_uf/`` (the unfiltered
#: events ``nupipeline`` reads to re-screen, 2.1 GB of 4.0 for 30702017002), the rest of ``hk/``, the
#: top-level ``pipe.log`` and catalogue. Needed: both modules' 01 cleaned events, housekeeping, optical-axis
#: and DET1 files, the mast aspect and the attitude file (all present in the three listings).
NUSTAR_FETCH = ("event_cl/*", "auxil/*", "hk/*_fpm.hk*", "hk/*_obeb.hk*")
NUSTAR_NEED = (*(f"{folder}/*{m}{kind}*" for m in "AB"
                 for folder, kind in (("event_cl", "01_cl.evt"), ("event_cl", "_oa.fits"),
                                      ("event_cl", "_det1.fits"), ("hk", "_fpm.hk"))),
               "event_cl/*_mast.fits*", "auxil/*_att.fits*")

MISSIONS: dict[str, MissionProfile] = {
    "ixpe": MissionProfile(catalog="ixmaster", events=_ixpe_events, fetch=IXPE_FETCH, need=IXPE_NEED),
    "nicer": MissionProfile(catalog="nicermastr", events=_nicer_events, fetch=NICER_FETCH, need=NICER_NEED),
    "nustar": MissionProfile(catalog="numaster", events=_nustar_events, fetch=NUSTAR_FETCH, need=NUSTAR_NEED),
}


def profile(mission: str) -> MissionProfile:
    """The registered profile of ``mission`` (HEASARC's name, any case); raises for another."""
    found = MISSIONS.get(mission.lower())
    if found is None:
        raise HeasarcError(
            f"no MissionProfile for {mission!r}; register one in MISSIONS "
            f"(see heasarc_utils/README.md; use discover_master() to find its "
            f"master table). Known missions: {sorted(MISSIONS)}"
        )
    return found


def file_state(path: str) -> dict:
    """The processing keywords an event file's own header states: ``{"SOFTVER", "CALDBVER"}``, each
    from the primary header or else the first extension (``None`` where neither has it). HEASARC's
    master tables copy the processing script version into ``software_version`` and the CALDB version
    into ``caldb_version`` (checked 2026-11-10/11: IXPE 01250101, NuSTAR 30702017002 and NICER 4690010101, the
    row's values against the level-2 event headers' ``SOFTVER``/``CALDBVER``; NICER's unfiltered events carry
    the same keywords, 1200120103 and 1133010132, 2026-12-04)."""
    from astropy.io import fits  # the archive environment holds it; imported where it is used

    out = {"SOFTVER": None, "CALDBVER": None}
    with fits.open(path, memmap=False) as hdus:
        for hdu in hdus[:2]:
            for key in out:
                value = hdu.header.get(key)
                if out[key] is None and isinstance(value, str) and value.strip():
                    out[key] = value.strip()
    return out


def state_mismatch(state: dict, path: str) -> str | None:
    """Why the representative event file at ``path`` is not the processing the master-table ``state`` names, or
    ``None`` when its header agrees: its ``SOFTVER`` must equal the row's ``software_version`` (and be
    present when the row names one), its ``CALDBVER`` the row's ``caldb_version`` when both name one.
    The archive replaces files after its catalog row changes, so for a while the row can name a newer
    processing than the files it serves. The processing date has no header keyword to compare."""
    found = file_state(path)
    problems = []
    if state.get("software_version") and found["SOFTVER"] != state["software_version"]:
        problems.append(f"SOFTVER {found['SOFTVER']!r} where the row names software_version "
                        f"{state['software_version']!r}")
    if state.get("caldb_version") and found["CALDBVER"] and found["CALDBVER"] != state["caldb_version"]:
        problems.append(f"CALDBVER {found['CALDBVER']!r} where the row names caldb_version "
                        f"{state['caldb_version']!r}")
    return "; ".join(problems) or None


def matches(path: str, pattern: str) -> bool:
    """Whether the posix ``path`` matches the glob ``pattern`` segment by segment: as many segments, each
    matching its own (``fnmatch``, case-sensitive), so ``event_l2/*`` matches ``event_l2/x.fits`` and not
    ``event_l2/sub/x.fits``."""
    parts, wanted = path.split("/"), pattern.split("/")
    return len(parts) == len(wanted) and all(fnmatch.fnmatchcase(a, b) for a, b in zip(parts, wanted))


def _reaches(folder: str, pattern: str) -> bool:
    """Whether a path below ``folder`` can match ``pattern``: the pattern is deeper and its leading
    segments match the folder's."""
    parts, wanted = folder.split("/"), pattern.split("/")
    return len(wanted) > len(parts) and all(fnmatch.fnmatchcase(a, b) for a, b in zip(parts, wanted))


def _get(url: str, timeout_s: float, deadline: float | None = None) -> str:
    """The text of the page at ``url`` (the test seam for the archive's folder index), read one block at a
    time like a file (:func:`_copy`), so the download's ``deadline`` bounds it too; at most 4 MiB (an
    index page of the archive is a few kB)."""
    page = io.BytesIO()
    with _open(url, timeout_s) as answer:
        try:
            _copy(answer, page, deadline=deadline, limit=4 * 2**20)
        except HeasarcError as exc:
            raise HeasarcError(f"the folder index {url}: {exc}; nothing is stored") from None
        return page.getvalue().decode(answer.headers.get_content_charset() or "latin-1")


class _Links(HTMLParser):
    """Collects the ``href`` of every ``<a>`` of a page."""

    def __init__(self):
        super().__init__()
        self.hrefs: list[str] = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            self.hrefs += [v for k, v in attrs if k == "href" and v]


def list_folder(url: str, timeout_s: float = 300.0, deadline: float | None = None) -> tuple[list[str], list[str]]:
    """``(files, folders)`` directly in the archive folder ``url`` names, read from its HTTPS index in
    Apache's simple-list form (``?F=0``, mod_autoindex: https://httpd.apache.org/docs/2.4/mod/mod_autoindex.html#query;
    HEASARC's ``FTP/`` area answers so, checked 2026-11-29). Only relative links naming an entry count
    (the parent link is absolute, the sort links start with ``?``, a link naming a scheme is no entry);
    a folder's link ends in ``/``."""
    page = _Links()
    page.feed(_get(url.rstrip("/") + "/?F=0", timeout_s, deadline))
    names = [urllib.parse.unquote(h) for h in page.hrefs
             if not h.startswith(("/", "?", "#", ".")) and ":" not in h]
    files = sorted({n for n in names if "/" not in n})
    folders = sorted({n[:-1] for n in names if n.endswith("/") and "/" not in n[:-1]})
    return files, folders


def select(url: str, patterns, timeout_s: float = 300.0, deadline: float | None = None, _below: str = "") -> list[str]:
    """The paths below the archive folder ``url`` names that match one of ``patterns``
    (:func:`matches`), relative to it and sorted; only folders a pattern can reach are listed.
    ``timeout_s`` bounds each read of an index page (a stall), ``deadline`` (a ``time.monotonic`` value)
    the whole listing."""
    files, folders = list_folder(url.rstrip("/") + "/" + _below, timeout_s, deadline)
    out = [_below + f for f in files if any(matches(_below + f, p) for p in patterns)]
    for name in folders:
        if any(_reaches(_below + name, p) for p in patterns):
            out += select(url, patterns, timeout_s, deadline, _below + name + "/")
    return sorted(out)


#: A transfer that receives no byte for this long has stalled and fails (seconds; it bounds every read of
#: a folder index or a file). HEASARC's server answers within seconds; five silent minutes is no slow link.
STALL_S = 300.0
#: The default budget of one ObsID's download, listing included (seconds). Derived from the largest
#: selection seen and a slow link: NICER 2587020105 (the longest NICER exposure, 35 ks) selects 3.3 GB of
#: unfiltered events, housekeeping and auxil/ files (compressed, as the archive serves it; 2026-12-04; 8.0 GB
#: when the cleaned and ufa events were fetched instead) and NuSTAR and IXPE selections are smaller (2.0 GB for
#: 30702017002, 1.6 GB for IXPE 01002901); this host fetched from HEASARC at 1.06 MB/s
#: and from its S3 copy at 1.8 MB/s (2026-11-30). 10 GiB at 1 MB/s takes 10,700 s; 4 h leaves a quarter
#: for a slower link.
TIMEOUT_S = 14400.0
#: Bytes read at once: memory holds one block, whatever a file's size.
_BLOCK = 1 << 20
#: HEASARC's archive over HTTPS, and its copies: the AWS S3 bucket ``nasa-heasarc`` over HTTPS ("Simply
#: replace the beginning of the traditional access URL with the AWS S3 bucket address", HEASARC's
#: https://heasarc.gsfc.nasa.gov/docs/archive/cloud.html) and SciServer's mount of the archive at
#: ``/FTP/`` (astroquery 0.4.11's ``locate_data`` and ``_copy_sciserver``). Each names a file by its path
#: below ``FTP/``.
_HOSTS = {"heasarc": "https://heasarc.gsfc.nasa.gov/FTP/", "aws": "https://nasa-heasarc.s3.amazonaws.com/",
          "sciserver": "/FTP/"}


class _Overdue(Exception):
    """The download outlasted its ``timeout_s``."""


def _source(url: str, rel: str, host: str | None) -> str:
    """Where ``host`` (default ``heasarc``) serves the file ``rel`` below the ObsID folder ``url``
    (``.../FTP/<mission>/.../<obsid>/``, the archive link :func:`archive_path` checked): a URL, or a path
    on the SciServer mount."""
    if host not in (None, *_HOSTS):
        raise HeasarcError(f"unknown host {host!r}; one of {sorted(_HOSTS)}")
    below = "/".join(p for p in url.split("FTP/", 1)[1].split("/") if p) + "/" + rel
    root = _HOSTS[host or "heasarc"]
    return root + (below if root.startswith("/") else urllib.parse.quote(below))


def _open(source: str, stall_s: float, start: int = 0):
    """The binary stream of ``source`` from byte ``start``: a URL opened with ``stall_s`` as the bound of
    every socket wait (connect, TLS, each read; not the DNS lookup), asking ``Range: bytes=<start>-``
    past byte 0 (RFC 9110 §14.2), or a file of the SciServer mount (the test seam for the archive's files
    and index pages)."""
    if source.startswith("/"):
        fh = open(source, "rb")
        fh.seek(start)
        return fh
    if start:
        return urllib.request.urlopen(urllib.request.Request(source, headers={"Range": f"bytes={start}-"}),
                                      timeout=stall_s)
    return urllib.request.urlopen(source, timeout=stall_s)


class _Short(HeasarcError):
    """An answer ended before the length it stated."""


def _copy(src, out, *, deadline: float | None, limit: int | None = None) -> int:
    """Copy the stream ``src`` into ``out`` one block at a time (``read1``: whatever one read brings, so a
    slow answer is checked against ``deadline`` as it arrives) and return the bytes copied. An HTTP answer
    must state its length (``Content-Length``) or come chunked (whose framing http.client checks), and an
    answer shorter than its length is incomplete: both raise, so a cut answer is never taken whole. More
    than ``limit`` bytes raise too."""
    headers = getattr(src, "headers", None)
    expected = None
    if headers is not None:
        length = headers.get("Content-Length")
        chunked = "chunked" in (headers.get("Transfer-Encoding") or "").lower()
        if length is None and not chunked:
            raise HeasarcError("the answer states no length, so a cut answer could not be told from a whole one")
        try:
            expected = None if chunked else int(length)
        except ValueError:
            raise HeasarcError(f"the answer states the length {length!r}") from None
    n = 0
    while block := src.read1(_BLOCK):
        out.write(block)
        n += len(block)
        if deadline is not None and time.monotonic() > deadline:
            raise _Overdue
        if limit is not None and n > limit:
            raise HeasarcError(f"the answer exceeds {limit} bytes")
    if expected is not None and n != expected:
        raise _Short(f"the answer ended after {n} of its {expected} bytes")
    return n


def _resumed(src, start: int) -> None:
    """Check that the answer to ``Range: bytes=<start>-`` is that range: ``206 Partial Content`` whose
    ``Content-Range`` starts at ``start`` (RFC 9110 §14.4, §15.3.7); else raise."""
    found = (getattr(src, "headers", None) or {}).get("Content-Range") or ""
    if getattr(src, "status", None) != 206 or not found.startswith(f"bytes {start}-"):
        raise HeasarcError(f"asked to resume from byte {start}, the archive answered {getattr(src, 'status', None)} "
                           f"{found!r}")


def _stream(source: str, dest: str, *, stall_s: float, deadline: float) -> int:
    """Copy ``source`` to the file ``dest`` (:func:`_copy`) and return the bytes written. Written to
    ``dest.part`` and renamed once complete. An HTTP answer cut off after it began (it ended short of its
    length, the connection broke, or no byte came for ``stall_s``) is resumed once from the bytes already
    written, by a range request (a plain one when no byte came), within the same deadline; a second cut
    fails."""
    part = dest + ".part"
    with open(part, "wb") as out:
        for resume in (False, True):
            start = out.tell()
            with _open(source, stall_s, start) as src:
                try:
                    if start:  # a cut before any byte is asked again whole
                        _resumed(src, start)
                    _copy(src, out, deadline=deadline)
                    break
                except (_Short, TimeoutError, http.client.HTTPException, ConnectionError) as exc:
                    if resume or source.startswith("/"):
                        if isinstance(exc, HeasarcError):
                            raise HeasarcError(f"{source}: {exc}; nothing is stored") from None
                        raise
                except HeasarcError as exc:
                    raise HeasarcError(f"{source}: {exc}; nothing is stored") from None
        n = out.tell()
    os.replace(part, dest)
    return n


def download_obsid(links, obsid: str, folder: str, *, fetch, need=(), host: str | None = None,
                   timeout_s: float = TIMEOUT_S, stall_s: float = STALL_S) -> list[str]:
    """Download the files of the ObsID ``links`` name that match one of ``fetch`` into ``folder`` at their
    paths below the ObsID folder, gunzip them (:func:`gunzip_tree`), and return those paths (posix form).

    The files are those the archive's HTTPS folder index lists (:func:`select`); a ``need`` pattern no
    such file matches fails before any transfer. Each file is then streamed from ``host`` (``heasarc``,
    the default; ``aws``; ``sciserver``) to its path, one block in memory at a time. Raises
    :class:`HeasarcError` when a needed file is absent, a transfer fails or stops short, no byte arrives
    for ``stall_s`` seconds, or the whole download outlasts ``timeout_s``."""
    deadline = time.monotonic() + timeout_s
    url = str(links["access_url"][0])
    done = 0
    rel = "the folder index"
    try:
        rels = select(url, fetch, stall_s, deadline)
        missing = [p for p in need if not any(matches(r, p) for r in rels)]
        if missing:
            raise HeasarcError(f"the archive's ObsID folder {obsid}/ holds no file matching {missing}, which "
                               "an analysis of this mission needs; nothing is downloaded")
        for rel in rels:
            os.makedirs(os.path.join(folder, posixpath.dirname(rel)), exist_ok=True)
            done += _stream(_source(url, rel, host), os.path.join(folder, rel), stall_s=stall_s, deadline=deadline)
    except _Overdue:
        raise HeasarcError(f"ObsID {obsid}: the download did not finish within timeout_s={timeout_s:g} s "
                           f"(at {rel}, {done} bytes of earlier files received); nothing is stored. Call again "
                           "later, with a longer timeout_s for a slow link") from None
    except TimeoutError as exc:  # a socket read waited stall_s for a byte
        raise HeasarcError(f"ObsID {obsid}: the download of {rel} stalled: no byte arrived for {stall_s:.0f} s "
                           f"({done} bytes of earlier files received); nothing is stored. Call again later") from exc
    except http.client.HTTPException as exc:  # an answer the server broke off (e.g. IncompleteRead)
        raise HeasarcError(f"ObsID {obsid}: the download of {rel} broke off ({exc!r}); nothing is stored") from exc
    except urllib.error.HTTPError as exc:
        raise HeasarcError(f"ObsID {obsid}: the archive answered {exc.code} {exc.reason} for {rel}; "
                           "nothing is stored") from exc
    except OSError as exc:  # a refused or reset connection (urllib.error.URLError is one)
        reason = getattr(exc, "reason", exc)
        if isinstance(reason, TimeoutError):
            raise HeasarcError(f"ObsID {obsid}: the download of {rel} stalled: no answer for {stall_s:.0f} s; "
                               "nothing is stored. Call again later") from exc
        raise HeasarcError(f"ObsID {obsid}: the download of {rel} failed ({reason}); nothing is stored") from exc
    gunzip_tree(folder)
    out = []
    for here, _dirs, files in os.walk(folder):
        out += [os.path.relpath(os.path.join(here, f), folder).replace(os.sep, "/") for f in files
                if not os.path.islink(os.path.join(here, f))]
    return sorted(out)
