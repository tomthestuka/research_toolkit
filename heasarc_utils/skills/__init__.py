"""heasarc_utils.skills — AI-dedicated tool interface for the auto_research sandbox.

Exposes TOOL_MANIFEST for ToolkitRegistry discovery. Pure-data module: no
astroquery/science imports here, so the registry can load it in the orchestration
environment. The astroquery-dependent code lives in lib/ (imported lazily, only
when a download actually runs in the REPL subprocess).

Each entry declares "returns": the role of every key it returns ("measured", {"role": "echo", "of":
<argument>}, "constant") and of its printed text ("$stdout": "log" or "measured").
"""

from __future__ import annotations

TOOL_MANIFEST = {
    "research_toolkit.heasarc_utils.acquire": {
        "module": "heasarc_utils.lib.heasarc_help",
        "fn": "acquire",
        "writes": ["db"],
        "algorithm_version": "5",
        "description": (
            "Acquire (download) HEASARC archive data for one IXPE, NICER or NuSTAR observation into "
            "the data store, and return its record. Call this when the data catalog lists no raw "
            "product for the ObsID, or to fetch the archive's newest processing of it."
        ),
        "args_schema": {
            "type": "object",
            "description": (
                "METHOD: resolves the ObsID in the mission's master table (rather than any hand-built "
                "path), downloads the files of the observation an analysis reads, one at a time, and "
                "stores them as one product of kind raw in the "
                "mission's bucket, its files laid out as the ObsID folder of HEASARC's archive "
                "(event_l2/..., xti/event_uf/..., event_cl/...). The result names the product's "
                "'record' (pass it to tools that read the observation), the 'events' record of its "
                "representative event file (IXPE and NuSTAR: the level-2 event; NICER: MPU 0's unfiltered "
                "events), and 'downloaded'.\n"
                "WHAT IS STORED: for IXPE, what a level-2 analysis reads: event_l2/ (all three detector "
                "units), auxil/, the observation's README when it has one, and from hk/ only the Level-1 "
                "attitude files hk/*_det1_att_*, *_det2_att_*, *_det3_att_* (ixpecalcarf's attfiles) and the orbit "
                "files hk/*_all_orb_* (barycorr's orbitfiles); "
                "the rest (event_l1/, the other hk/ files) stays in the archive. For NICER, what the level-2 "
                "reduction nicerl2 reads: the unfiltered events of xti/event_uf/ and the housekeeping of "
                "xti/hk/ for every MPU, and auxil/ (filter, attitude, orbit and catalog files); the archive's "
                "own cleaned events (xti/event_cl/) and products (xti/products/) stay in the archive, since "
                "HEASARC does not reprocess old NICER data. Reduce a NICER download with nicer_l2 next. For NuSTAR, what nuproducts reads: event_cl/ (every mode's cleaned "
                "events, the optical-axis, DET1, mast, PSD and attorb files), auxil/ (attitude and orbit) "
                "and from hk/ the FPM and OBEB housekeeping files; event_uf/ and the other hk/ files stay "
                "in the archive.\n"
                "ONE DOWNLOAD PER ARCHIVE STATE: the archive's processing date, software and CALDB "
                "versions and public status identify the download. When the store already holds that "
                "download, the call returns its record at once ('downloaded': false); a reprocessed "
                "observation, or one that has become public, is downloaded afresh.\n"
                "ENCRYPTED (PROPRIETARY) DATA: an observation still inside its proprietary period is "
                "served GPG-encrypted. That download is complete but unreadable; it is stored and the "
                "result says 'locked': true with the days until it becomes public. Treat a locked "
                "observation as unavailable and report that honestly.\n"
                "BUSY: when another unit holds the same download, the call says so and names when its "
                "claim ends; work on other data meanwhile and call again after that time.\n"
                "SUPPORTED MISSIONS: ixpe, nicer, nustar.\n"
                "TIMEOUTS: the whole download has 'timeout_s' seconds (default 14400, 4 h: the largest "
                "selection seen, about 3.3 GB, at 1 MB/s with room to spare); a transfer with no byte for 5 "
                "minutes fails at once (call again later). The call itself ends after 5 h, so a "
                "'timeout_s' above 16000 is cut short by it.\n"
                "FAILS loudly, storing nothing, when the ObsID is absent from the archive, the archive "
                "states no processing date for it, the archive's folder lacks a file the analysis needs "
                "(IXPE: each detector unit's level-2 event and attitude file, an orbit file; NICER: an unfiltered "
                "event file, a housekeeping file, the filter, attitude and orbit files; NuSTAR: each module's 01 cleaned event, "
                "housekeeping, optical-axis and DET1 files, the mast aspect and attitude files), a "
                "transfer fails, stalls or runs out of 'timeout_s', the download yields no representative event "
                "file, the archive still "
                "serves an older processing than its catalog names (that file's header SOFTVER or CALDBVER "
                "differs from the row; call again later), or a public observation is still served "
                "encrypted (call again later)."
            ),
            "properties": {
                "obsid": {
                    "kind": "setting",
                    "type": "string",
                    "description": (
                        "Observation ID in the mission's native format, e.g. "
                        "'01002901' (IXPE), '4690010101' (NICER), '30702017002' "
                        "(NuSTAR)."
                    ),
                },
                "mission": {
                    "kind": "setting",
                    "type": "string",
                    "enum": ["ixpe", "nicer", "nustar"],
                    "description": "Mission name (lowercase); also the store bucket the download goes to.",
                },
                "host": {
                    "kind": "setting",
                    "type": "string",
                    "enum": ["heasarc", "sciserver", "aws"],
                    "description": (
                        "Optional: where the files come from: 'heasarc' (HEASARC's HTTPS archive, the "
                        "default), 'aws' (its copy on AWS S3, over HTTPS) or 'sciserver' (the archive "
                        "mounted on SciServer)."
                    ),
                },
                "timeout_s": {
                    "kind": "setting",
                    "type": "number",
                    "description": (
                        "Seconds the whole download may take. Omitted: 14400 (4 h). A transfer "
                        "that receives no byte for 5 minutes fails sooner whatever this value; "
                        "the call ends after 5 h, so a value above 16000 gains nothing."
                    ),
                },
            },
            "required": ["obsid", "mission"],
        },
        "returns": {
            "$stdout": "log",
            "/obsid": {"role": "echo", "of": "obsid"},
            "/mission": {"role": "echo", "of": "mission"},
            "/record": "measured",
            "/events": "measured",
            "/*/bucket": {"role": "echo", "of": "mission"},
            "/*/store": "constant",
            "/downloaded": "measured",
            "/locked": "measured",
            "/archive": "measured",
            "/files": "measured",
            "/days_until_public": "measured",
            "/note": "measured",
        },
    },
}
