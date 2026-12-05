"""High-level acquire entry point — download an ObsID and store it as a product.

This is the abstracted, human-callable API (and the function the LLM tool wraps). An archive download
is a product like any other (``storelib.produce``): bucket = the mission (HEASARC's name for it),
kind = ``raw``, subject = the ObsID, settings = what identifies the archive's copy (the master-table
row's processing date, software and CALDB versions, and whether the observation is public yet). The
same recipe is downloaded once: a repeat acquire is answered from the store. A reprocessed
observation, or one that has since become public, is a new recipe and a fresh download.

**Encrypted (proprietary) observations.** HEASARC serves data still inside its proprietary period
GPG-encrypted. Such a download is complete and correct — it is simply not readable without the key —
so it is stored rather than treated as a failed download, and the result says so (``locked``). Asking
again while the observation is still proprietary is the same recipe, so the stored copy is returned
without a transfer; once it is public the recipe changes and the readable copy is downloaded.
"""

from __future__ import annotations

import posixpath

import storelib

from . import heasarc

__all__ = ["acquire", "TOOL", "ALGORITHM_VERSION", "KIND"]

#: The manifest key of the tool this function backs: the recipe names it.
TOOL = "research_toolkit.heasarc_utils.acquire"
#: Bumped whenever what a download stores changes (the manifest's ``algorithm_version``): "2" stored of an
#: IXPE observation only what a level-2 analysis reads (``heasarc.IXPE_FETCH``); "3" stores of every mission
#: only what its analysis reads (``heasarc.NICER_FETCH``, ``heasarc.NUSTAR_FETCH``); "4" stores of NICER the
#: cleaned events without the ufa events (SCORPEON, not 3C50, is the toolkit's NICER background); "5" stores of
#: NICER what ``nicerl2`` reads (``heasarc.NICER_FETCH``: unfiltered events, housekeeping, auxil/; never the
#: archive's cleaned events or products) and names every mission's representative event file ``events``.
ALGORITHM_VERSION = "5"
#: The product kind of an archive download.
KIND = "raw"
#: How long a download may hold its claim (seconds): above the tool's call timeout ceiling (5 h,
#: ``tool_config.yaml``), so a claim never lapses while its call can still be running.
LEASE_S = 6 * 3600


def acquire(obsid: str, mission: str, *, host: str | None = None, chatter: bool = False,
            timeout_s: float = heasarc.TIMEOUT_S) -> dict:
    """Acquire archive data for ``obsid`` of ``mission`` into the store and return its record.

    Resolves the ObsID authoritatively via the mission's HEASARC master table (one row, which also
    states the archive's processing and public date), then stores the observation as the product
    ``raw/<obsid>/<short hash>/`` in the mission's bucket of the store the process's keys reach (``storelib.store_name``):
    the files the mission's analysis reads (its profile's ``fetch`` patterns: IXPE ``event_l2/``,
    ``auxil/``, a README, the ``hk/`` attitude and orbit files; NICER what ``nicerl2`` reads, ``xti/event_uf/``,
    ``xti/hk/``, ``auxil/``; NuSTAR ``event_cl/``, ``auxil/``, the ``hk/`` FPM and OBEB housekeeping) streamed file
    by file into a temporary folder in the working folder, gunzipped, checked to hold the
    representative event file (``heasarc.MissionProfile.events``), and uploaded file by file with the ObsID folder's own layout
    (``event_l2/...``). When the store already holds this recipe, nothing is downloaded.

    Parameters
    ----------
    obsid : str
        Observation ID (mission-native format, e.g. ``"01002901"`` for IXPE).
    mission : str
        ``"ixpe"`` | ``"nicer"`` | ``"nustar"`` (or any registered mission).
    host : str, optional
        Where the files come from: ``"heasarc"`` (HEASARC's HTTPS archive, the default), ``"aws"`` (its
        copy in the S3 bucket ``nasa-heasarc``, over HTTPS) or ``"sciserver"`` (the archive mounted at
        ``/FTP/`` on SciServer).
    timeout_s : float, optional
        The budget of the whole download in seconds (``heasarc.TIMEOUT_S``, 4 h, by default); a transfer
        with no byte for ``heasarc.STALL_S`` (5 min) fails at once.

    Returns
    -------
    dict
        ``{"obsid", "mission", "record", "events", "downloaded", "locked", "archive", "files"}``:
        ``record`` the product's record (pass it to tools that read the observation), ``events``
        the record of its representative event file (IXPE and NuSTAR: the level-2 event; NICER: MPU 0's
        unfiltered events), ``downloaded`` false when the store already held it,
        ``locked`` true when that file is GPG-encrypted, ``archive`` the master-table state the
        recipe holds, ``files`` how many files the product holds. A locked observation adds
        ``days_until_public`` and a ``note``.

    Raises
    ------
    heasarc.HeasarcError
        Unknown mission, ObsID not found, an archive folder other than the mission's, an archive
        folder lacking a file the mission's profile needs (``heasarc.IXPE_NEED``, ``NICER_NEED``,
        ``NUSTAR_NEED``), a transfer that fails, is cut short, stalls or outlasts ``timeout_s``, a file
        that does not gunzip, or a download that does not yield the expected representative event file. Nothing is stored on failure (the claim is
        given up with the reason).
    storelib.StoreError
        The store refused, or this process holds no store keys; ``storelib.ProductBusy`` while another
        unit downloads the same recipe.
    """
    mission = mission.lower()
    profile = heasarc.profile(mission)
    tab, links = heasarc.resolve(profile.catalog, obsid)
    folder, _tree = heasarc.archive_path(links, obsid)
    if folder.lower() != mission:
        raise heasarc.HeasarcError(f"HEASARC keeps {mission} ObsID {obsid} under FTP/{folder}/; register the "
                                   f"mission under its archive name {folder!r}")
    state = heasarc.archive_state(tab)
    if state["processing_date"] is None:
        raise heasarc.HeasarcError(
            f"{profile.catalog} states no processing_date for ObsID {obsid!r}: the archive's processing state "
            "identifies a download, so there is nothing to store until the archive has processed it")
    public = state["public_date"] is None or state["public_date"] <= heasarc.mjd_now()
    settings = {"mission": mission, "processing_date": state["processing_date"],
                "software_version": state["software_version"], "caldb_version": state["caldb_version"],
                "public": public}

    def make(work):
        paths = heasarc.download_obsid(links, obsid, str(work), fetch=profile.fetch, need=profile.need, host=host,
                                       timeout_s=timeout_s)
        events = profile.events(paths, obsid)  # raises when the download holds no representative event file
        if not heasarc.is_locked(events):
            # The recipe names the row's processing; the bytes must be that processing.
            lag = heasarc.state_mismatch(state, str(work / events))
            if lag:
                raise heasarc.HeasarcError(
                    f"{obsid}: the archive's event file {events} holds {lag}: the archive still serves an "
                    "older processing than its catalog names (it lags its catalog); nothing is stored. "
                    "Acquire it again later")
        if public and heasarc.is_locked(events):
            # The archive still serves the encrypted copy after the public date (a lag): storing it
            # under a public recipe would answer every later acquire of this state with it.
            raise heasarc.HeasarcError(
                f"{obsid} is public since MJD {state['public_date']:.0f}, but the archive still serves it "
                "GPG-encrypted; nothing is stored. Acquire it again later")
        if chatter:
            print(f"[heasarc_utils] {mission} {obsid}: {len(paths)} files downloaded (timeout_s={timeout_s})")
        return paths

    out = storelib.produce(bucket=mission, kind=KIND, subject=str(obsid), tool=TOOL,
                           algorithm_version=ALGORITHM_VERSION, settings=settings, inputs=[], make=make,
                           lease_s=LEASE_S)
    folder_key = storelib.product_folder(out["record"])
    files = {posixpath.relpath(o["key"], folder_key): o for o in out["objects"]
             if o["key"] != out["record"]["key"]}
    events = files[profile.events(sorted(files), obsid)]
    locked = heasarc.is_locked(events["key"])
    summary = {
        "obsid": str(obsid),
        "mission": mission,
        "record": out["record"],
        "events": {k: events[k] for k in ("store", "bucket", "key", "version_id")},
        "downloaded": out["status"] == "stored",
        "locked": locked,
        "archive": {k: v for k, v in settings.items() if k != "mission"},
        "files": len(files),
    }
    if locked:
        days = max(0.0, state["public_date"] - heasarc.mjd_now()) if state["public_date"] is not None else None
        summary["days_until_public"] = days
        summary["note"] = (
            f"{obsid} was served GPG-encrypted (proprietary period"
            f"{'' if days is None else f', public in {days:.0f} days'}): it is stored but not directly usable. "
            "Acquire again once the observation is public; until then the store answers with this copy.")
    if chatter:
        print(f"[heasarc_utils] {mission} {obsid}: {out['status']} as {out['record']['key']}")
    return summary
