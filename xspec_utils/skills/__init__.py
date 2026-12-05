"""xspec_utils.skills — AI-dedicated tool interface for the auto_research sandbox.

Exposes TOOL_MANIFEST for ToolkitRegistry discovery.  Pure data module: no xspec
imports here so the registry can load this in the orchestration environment (which
has no XSPEC/HEASoft).  All XSPEC-dependent code lives in session.py, which is
only imported inside the persistent REPL subprocess.

Human-authored domain code in lib/ (xspec_help, NICER, NuSTAR, red_ixpe, …) is
never duplicated here — tool entries that wrap lib/ functions point directly at
"xspec_utils.lib.xspec_help" as their module.

Workflow (all steps share the persistent XSPEC session):
  1. load_data      — load multi-instrument spectra; returns indices dict (with the session's mark;
                      every later step takes it and runs only while the session holds that data)
  2. fit_tbfeo_hss  — set Cyg X-1 HSS tbfeo*plabs model and fit
  3. run_fit        — refine convergence with Fit.perform()
  4. xspec_status   — query session state (spectra, model, fit stats)
  5. plot_fit       — save broadband spectrum+residuals PNG (one file)
     plot_iqu       — save per-DU Stokes IQU panels (one file per DU)
  6. group_pha      — pre-process PHA grouping of a stored product's file (no XSPEC session)
  0. nicer_l2       — after acquire, for NICER: the level-2 reduction (nicerl2) of an archive download,
                      stored as the product nicer_spect takes (no session)
     nicer_spect    — before load_data: a NICER level-2 product's spectral products with the SCORPEON
                      background model (nicerl3-spect), stored as a product load_data takes (no session)

Each entry declares "returns": the role of every key it returns ("measured": computed from data;
{"role": "echo", "of": <argument(s)>}: a copy of arguments or computed from them alone; "constant": a
value of the code) and of its text outputs ("$stdout", "$products": "measured" when their numbers are
results, "log" otherwise). A code value that shapes a result is an argument with a declared default.
"""

from __future__ import annotations

TOOL_MANIFEST: dict = {
    # ── Step 1: load data ─────────────────────────────────────────────────
    "research_toolkit.xspec_utils.load_data": {
        "module": "xspec_utils.lib.xspec_help",
        "fn": "load_data",
        "description": (
            "Load all instruments for one epoch into XSPEC and return a nested indices dict. "
            "Accepts an epoch dict with keys 'IXPE', 'NICER', 'NuSTAR' (each a list of obs-ID "
            "strings) and 'STATE'. Absent instruments are silently skipped. "
            "Data-group order follows the epoch key order. LIST IXPE FIRST so IXPE DU1 is "
            "data group 1 — the polarized fit models require DG1 to be an IXPE (I/Q/U) group; "
            "a non-IXPE DG1 makes the fit diverge. Recommended key order: IXPE, NICER, NuSTAR "
            "(skip any not present). This is NOT the same as the cross-calibration reference, "
            "which fit_* selects internally (NuSTAR by default). "
            "Returns dict: instrument → obsid → detector → [XSPEC spectrum indices]. "
            "Pass this indices dict unchanged to fit_*, run_fit, xspec_status, plot_fit and plot_iqu: its "
            "'mark' names the data this call loaded, and those tools run only while the XSPEC session still "
            "holds it (call load_data again after any other load). "
            "On first load XSPEC prints harmless warnings about unresolved response-file "
            "paths (arf/rmf are loaded explicitly) — ignore them. For bright sources like "
            "Cyg X-1, NuSTAR background is None by default (nustar_use_bkg) — not an error or missing "
            "data. NICER's background is the NICER team's SCORPEON model of nicer_spect's product: two background models of their own (XSPEC source 98 'sky', the X-ray sky, and "
            "source 99 'nxb', the non-X-ray background and noise peak) attached to each NICER spectrum with their a priori values and ranges, fitted with the "
            "source model, which stays source 1; that spectrum fits with cstat (Poisson statistics, as the "
            "NICER thread advises), named in a printed line; with nicer_erange starting at or above 0.5 "
            "keV the parameters the NICER thread names are frozen (noise norm, lhb_em, gal_nh; at or "
            "above 1 keV also halo_em), named in a printed line. For a source whose counts dwarf the "
            "background, fit twice: with the SCORPEON parameters free and with them frozen at their a "
            "priori values, and report the difference in each source parameter as a background "
            "systematic. "
            "IXPE responses are read from the installed ixpeobssim's CALDB, at the path the "
            "spectrum's header names inside its ixpeobssim CALDB; each file read in place of the "
            "header's is named in a 'Response:' line. The spectra come from the data store: pass, for "
            "each instrument in the epoch, the records of its products (one per ObsID, in the epoch's "
            "order) as the data catalog lists them; they are copied into the working folder's staged/ "
            "folder, checked against their recorded hashes."
        ),
        "args_schema": {
            "type": "object",
            "properties": {
                "epoch": {
                    "kind": "setting",
                    "type": "object",
                    "additionalProperties": True,
                    "description": (
                        "Epoch dict (pass the object directly — do NOT JSON-encode it). "
                        "List IXPE FIRST (IXPE = data group 1), then NICER, then NuSTAR; "
                        "key order determines data-group numbering. Keys 'IXPE'/'NICER'/'NuSTAR' "
                        "map to lists of obs-ID strings; 'STATE' is a label. E.g. "
                        "{\"IXPE\":[\"02008401\"],\"NICER\":[\"6643010101\",\"6643010102\"],"
                        "\"NuSTAR\":[\"80902318002\"],\"STATE\":\"HSS\"}. "
                        "Omit any instrument not present in the epoch."
                    ),
                },
                "ixpe": {
                    "kind": "record",
                    "description": (
                        "The record of the product holding the epoch's IXPE Stokes I/Q/U source and "
                        "background spectra, as the data catalog lists it. Required when the epoch has 'IXPE'."
                    ),
                },
                "nicer": {
                    "kind": "record",
                    "description": (
                        "The records of the products holding each NICER ObsID's spectrum, responses and "
                        "background, as the data catalog lists them: a list in the epoch's NICER order. "
                        "Pass nicer_spect's product (spect/<obsid>/...: the SCORPEON background model), made "
                        "from nicer_l2's level-2 product; any other record is refused. Required when the epoch "
                        "has 'NICER'."
                    ),
                },
                "nustar": {
                    "kind": "record",
                    "description": (
                        "The records of the products holding each NuSTAR ObsID's FPMA/FPMB spectra, "
                        "backgrounds, RMFs and ARFs, as the data catalog lists them: a list in the epoch's "
                        "NuSTAR order. Required when the epoch has 'NuSTAR'."
                    ),
                },
                "ixpe_erange": {
                    "kind": "parameter",
                    "type": "array",
                    "items": {"type": "number"},
                    "description": "[lo, hi] energy range in keV noticed for each IXPE spectrum. Default [2, 8].",
                    "default": [2.0, 8.0],
                },
                "nicer_erange": {
                    "kind": "parameter",
                    "type": "array",
                    "items": {"type": "number"},
                    "description": (
                        "[lo, hi] energy range in keV noticed for each NICER spectrum, within 0.22-15.01 "
                        "keV. Default [0.22, 15], the NICER thread's recommended range for a SCORPEON "
                        "background: the background components differ across it. Narrow it for a spectrum "
                        "whose low energies are dominated by systematics (e.g. a highly absorbed source); "
                        "the thread's freezes then apply."
                    ),
                    "default": [0.22, 15.0],
                },
                "nustar_erange": {
                    "kind": "parameter",
                    "type": "array",
                    "items": {"type": "number"},
                    "description": "[lo, hi] energy range in keV noticed for each NuSTAR spectrum. Default [4, 50].",
                    "default": [4.0, 50.0],
                },
                "nustar_use_bkg": {
                    "kind": "setting",
                    "type": "boolean",
                    "description": (
                        "Load each NuSTAR background spectrum. Default false: clean background regions "
                        "are often unavailable for bright sources such as Cyg X-1."
                    ),
                    "default": False,
                },
                "clear_existing": {
                    "kind": "setting",
                    "type": "boolean",
                    "description": (
                        "Call AllData.clear() + AllModels.clear() before loading. Default true."
                    ),
                    "default": True,
                },
                "chatter": {
                    "kind": "setting",
                    "type": "boolean",
                    "description": "Print file paths and loading summaries. Default false.",
                    "default": False,
                },
            },
            "required": ["epoch"],
        },
        "returns": {
            "$stdout": "log",
            "/IXPE": {"role": "echo", "of": "epoch"},
            "/NICER": {"role": "echo", "of": "epoch"},
            "/NuSTAR": {"role": "echo", "of": "epoch"},
            "/mark": "measured",
        },
    },

    # ── Step 2: Cyg X-1 HSS tbfeo model ───────────────────────────────────
    "research_toolkit.xspec_utils.fit_tbfeo_hss": {
        "module": "xspec_utils.lib.xspec_help",
        "fn": "fit_tbfeo_plabs_polconst_diskbb_polconst_relxillCp",
        "description": (
            "Define and fit constant*tbfeo*plabs*(polconst*diskbb + polconst*relxillCp) "
            "for Cyg X-1 HSS with polarized absorption. "
            "Pass indices from load_data; the fit runs only while the session holds the data they name. "
            "The model starts from 'start' (initial values and frozen flags) and its reference data group "
            "from 'spec_pref'. Returns fit_stat, dof and 'free': every free parameter at the best fit, "
            "{'model': {data group: {'<component>.<parameter>': {'value', 'sigma'}}}, 'response': "
            "{spectrum: {'gain.<parameter>': {'value', 'sigma'}}}}, also printed; and the fit log "
            "(the full model and fit summary) as a product."
        ),
        "args_schema": {
            "type": "object",
            "properties": {
                "indices": {
                    "kind": "data",
                    "type": "object",
                    "additionalProperties": True,
                    "description": "The indices dict load_data returned, passed by reference to that result.",
                },
                "log_path": {
                    "kind": "output",
                    "shape": "file",
                    "default": "fit_tbfeo_hss.log",
                    "type": "string",
                    "description": (
                        "The fit log: the loaded files and count rates (with audit_data), then "
                        "the XSPEC model and fit summary (AllModels.show, Fit.show)."
                    ),
                },
                "audit_data": {
                    "kind": "setting",
                    "type": "boolean",
                    "description": "Audit loaded data before fitting. Default true.",
                    "default": True,
                },
                "spec_pref": {
                    "kind": "setting",
                    "type": "array",
                    "items": {"type": "string"},
                    "description": (
                        "Instrument preference for the reference data group: the first instrument listed "
                        "that the indices hold gives the reference group (its first spectrum's data group), "
                        "which takes start's 'reference_group'. Default ['NuSTAR', 'NICER', 'IXPE']."
                    ),
                    "default": ["NuSTAR", "NICER", "IXPE"],
                },
                "n_iterations": {
                    "kind": "setting",
                    "type": "integer",
                    "description": "XSPEC Fit.nIterations for the fit. Default 10 (XSPEC's own).",
                    "default": 10,
                },
                "start": {
                    "kind": "parameter",
                    "type": "object",
                    "additionalProperties": True,
                    "description": (
                        "The parameters' start: {'group1': ..., 'reference_group': ..., 'other_groups': ...}. "
                        "'group1' is set on data group 1's model, which the other groups follow through "
                        "XSPEC's default links; 'reference_group' on the reference group (see spec_pref); "
                        "'other_groups' on every other group, each parameter named there unlinked first. "
                        "Each maps '<component>.<parameter>' to {'values': a number, or XSPEC's [value, "
                        "delta, min, bot, top, max], 'frozen': true|false}, either key optional (a "
                        "key left out keeps XSPEC's setting); each group must name at least the parameters the default names. The default is the "
                        "Cyg X-1 HSS start; to change one value, pass the whole default object with that "
                        "value changed."
                    ),
                    "default": {
                        "group1": {
                            "plabs.coef": {"values": 1.0, "frozen": True},
                            "polconst.psi": {"values": 63.0, "frozen": False},
                            "polconst_6.psi": {"values": -27.0, "frozen": True},
                            "polconst_6.A": {"values": 0.03},
                            "TBfeo.nH": {"values": 0.40, "frozen": True},
                            "diskbb.Tin": {"values": 0.43},
                            "diskbb.norm": {"values": 1.3e5},
                            "relxillCp.Incl": {"values": 37, "frozen": True},
                            "relxillCp.a": {"values": 0.998, "frozen": True},
                            "relxillCp.Rin": {"values": [-2.5, 0.05, -6.0, -6.0, -1.0, -1.0], "frozen": False},
                            "relxillCp.Index1": {"values": [3.0, 0.1, 3.0, 3.0, 5.0, 9.0], "frozen": True},
                            "relxillCp.gamma": {"values": 2.05, "frozen": False},
                            "relxillCp.logxi": {"values": 3.0},
                            "relxillCp.logN": {"values": 15.0, "frozen": True},
                            "relxillCp.Afe": {"values": 7.0, "frozen": True},
                            "relxillCp.kTe": {"values": 100.0, "frozen": True},
                            "relxillCp.refl_frac": {"values": 1.0},
                        },
                        "reference_group": {
                            "constant.factor": {"values": 1.0, "frozen": True},
                            "plabs.index": {"frozen": True},
                        },
                        "other_groups": {
                            "constant.factor": {"frozen": False},
                            "plabs.index": {"values": [0.0, 0.1, -3.0, -3.0, 3.0, 3.0], "frozen": False},
                        },
                    },
                },
            },
            "required": ["indices"],
        },
        "returns": {
            "$stdout": "measured",
            "$products": "log",
            "/fit_stat": "measured",
            "/dof": "measured",
            "/free": "measured",
        },
    },

    # ── Step 3: refine fit ─────────────────────────────────────────────────
    "research_toolkit.xspec_utils.run_fit": {
        "module": "xspec_utils.skills.session",
        "fn": "run_fit",
        "description": (
            "Run XSPEC Fit.perform() to refine convergence after fit_tbfeo_hss. "
            "Pass the indices load_data returned; the fit runs only while the session holds the data they "
            "name. Call multiple times until stat/dof stabilises. "
            "Returns dict with fit_stat, dof, stat_per_dof and 'free' (every free parameter at the best "
            "fit with its sigma, shaped as fit_tbfeo_hss returns it, also printed), and the fit log "
            "as a product."
        ),
        "args_schema": {
            "type": "object",
            "properties": {
                "indices": {
                    "kind": "data",
                    "type": "object",
                    "additionalProperties": True,
                    "description": "The indices dict load_data returned, passed by reference to that result.",
                },
                "n_iterations": {
                    "kind": "setting",
                    "type": "integer",
                    "description": "XSPEC Fit.nIterations. Default 100.",
                    "default": 100,
                },
                "log_path": {
                    "kind": "output",
                    "shape": "file",
                    "default": "run_fit.log",
                    "type": "string",
                    "description": "The fit log: XSPEC's verbose output of Fit.perform().",
                },
            },
            "required": ["indices"],
        },
        "returns": {
            "$stdout": "measured",
            "$products": "log",
            "/fit_stat": "measured",
            "/dof": "measured",
            "/stat_per_dof": "measured",
            "/free": "measured",
        },
    },

    # ── Session status ─────────────────────────────────────────────────────
    "research_toolkit.xspec_utils.xspec_status": {
        "module": "xspec_utils.skills.session",
        "fn": "xspec_status",
        "description": (
            "Return current XSPEC session state: n_spectra, n_groups, model_expression, "
            "fit_stat, dof, stat_per_dof. Pass the indices load_data returned; it answers only while the "
            "session holds the data they name. Call at any point after load_data to verify session progress."
        ),
        "args_schema": {
            "type": "object",
            "properties": {
                "indices": {
                    "kind": "data",
                    "type": "object",
                    "additionalProperties": True,
                    "description": "The indices dict load_data returned, passed by reference to that result.",
                },
            },
            "required": ["indices"],
        },
        "returns": {
            "$stdout": "measured",
            "/n_spectra": "measured",
            "/n_groups": "measured",
            "/model_expression": "constant",
            "/fit_stat": "measured",
            "/dof": "measured",
            "/stat_per_dof": "measured",
        },
    },

    # ── Plots ──────────────────────────────────────────────────────────────
    "research_toolkit.xspec_utils.plot_fit": {
        "module": "xspec_utils.skills.session",
        "fn": "plot_fit",
        "description": (
            "Save a broadband spectrum+residuals panel for the current XSPEC session. "
            "Accepts the indices dict from load_data to build per-instrument groups; it draws only while "
            "the session holds the data they name. Produces exactly one PNG. "
            "Call after load_data and at least one fit step."
        ),
        "args_schema": {
            "type": "object",
            "properties": {
                "indices": {
                    "kind": "data",
                    "type": "object",
                    "additionalProperties": True,
                    "description": "The indices dict load_data returned, passed by reference to that result.",
                },
                "save_path": {
                    "kind": "output",
                    "shape": "file",
                    "default": "fit.png",
                    "type": "string",
                    "description": "The PNG the panel is written to; '.png' is appended when the name lacks it.",
                },
                "title": {"kind": "setting", "type": "string"},
                "plot_type": {
                    "kind": "setting",
                    "type": "string",
                    "description": "'ufspec' or 'data'. Default 'ufspec'.",
                    "default": "ufspec",
                },
                "residuals": {
                    "kind": "setting",
                    "type": "array",
                    "items": {"type": "string"},
                    "description": "Residual types, e.g. [\"delchi\"]. Default ['delchi'].",
                },
                "xlim": {
                    "kind": "setting",
                    "type": "array",
                    "items": {"type": "number"},
                    "description": "[xmin, xmax] in keV, e.g. [1, 79]. Default: the full range of the data.",
                },
            },
            "required": ["indices"],
        },
        "returns": {"$stdout": "log", "$products": "log"},
    },

    "research_toolkit.xspec_utils.plot_iqu": {
        "module": "xspec_utils.skills.session",
        "fn": "plot_iqu",
        "description": (
            "Save per-DU Stokes I/Q/U decomposition panels for the current XSPEC session. "
            "Accepts the indices dict from load_data; requires IXPE data; it draws only while the session "
            "holds the data they name. Produces one PNG per DU (DU1, DU2, DU3). "
            "Returns a figures list with one entry per DU. "
            "Call after load_data and at least one fit step."
        ),
        "args_schema": {
            "type": "object",
            "properties": {
                "indices": {
                    "kind": "data",
                    "type": "object",
                    "additionalProperties": True,
                    "description": (
                        "The indices dict load_data returned (it contains 'IXPE'), passed by "
                        "reference to that result."
                    ),
                },
                "e_bins": {
                    "kind": "parameter",
                    "type": "array",
                    "items": {"type": "number"},
                    "description": "Energy bin edges in keV. Default [2,3,4,5,6,8].",
                    "default": [2.0, 3.0, 4.0, 5.0, 6.0, 8.0],
                },
                "save_path_prefix": {
                    "kind": "output",
                    "shape": "prefix",
                    "default": "iqu",
                    "type": "string",
                    "description": "The PNGs' name prefix; '_DU1.png', '_DU2.png', etc. are appended per DU.",
                },
                "title_prefix": {
                    "kind": "setting",
                    "type": "string",
                    "description": "Prepended to each figure suptitle.",
                },
            },
            "required": ["indices"],
        },
        "returns": {"$stdout": "log", "$products": "log"},
    },

    # ── PHA grouping (no XSPEC required) ──────────────────────────────────
    "research_toolkit.xspec_utils.group_pha": {
        "module": "xspec_utils.lib.xspec_help",
        "fn": "group_pha",
        "description": (
            "Write a grouped copy of one PHA file of a stored product with custom energy bin edges "
            "derived from the file's own RMF EBOUNDS. No XSPEC session required. The product is copied "
            "from the data store into the working folder, checked against its recorded hashes. "
            "Returns the grouped file as a product; a relative RESPFILE, ANCRFILE or "
            "BACKFILE name that resolves next to the file in the product is written as that absolute "
            "path, so the copy loads from any working folder. A response under an ixpeobssim CALDB is "
            "read from the installed ixpeobssim's CALDB, written into the copy and named in stdout."
        ),
        "args_schema": {
            "type": "object",
            "properties": {
                "pha": {
                    "kind": "record",
                    "description": (
                        "The record of the product holding the PHA file, as the data catalog lists it "
                        "(its key ends in recipe.json)."
                    ),
                },
                "member": {
                    "kind": "setting",
                    "type": "string",
                    "description": (
                        "The PHA file's path inside the product, as its folder lays it out, e.g. "
                        "'event_l2/ixpe01002901_det1_evt2_v01_src_pha1q.fits'; a wrong name is answered "
                        "with the product's files."
                    ),
                },
                "outfile": {
                    "kind": "output",
                    "shape": "file",
                    "default": "grouped.pha",
                    "type": "string",
                    "description": "The grouped PHA file.",
                },
                "e_edges": {
                    "kind": "parameter",
                    "type": "array",
                    "items": {"type": "number"},
                    "description": "Bin edges in keV, e.g. [2.0,3.0,4.0,5.0,6.0,8.0]. This argument is named 'e_edges' — not 'bin_edges' or 'edges'.",
                },
            },
            "required": ["pha", "member", "e_edges"],
        },
        "returns": {"$stdout": "log", "$products": "measured"},
    },

    # ── NICER level-2 reduction and spectral products (no XSPEC session) ──
    "research_toolkit.xspec_utils.nicer_l2": {
        "module": "xspec_utils.lib.NICER",
        "fn": "nicer_l2",
        "writes": ["db"],
        "algorithm_version": "1",
        "description": (
            "Reduce one stored NICER archive download to level 2 with nicerl2, the NICER team's standard "
            "calibration and screening, and store the cleaned events and the revised filter file as a "
            "product nicer_spect takes. Call this once per NICER ObsID after acquire, before nicer_spect. "
            "No XSPEC session required."
        ),
        "args_schema": {
            "type": "object",
            "description": (
                "METHOD: runs nicerl2 on the download's unfiltered events, housekeeping and auxiliary files "
                "with the current HEASoft and calibration, every setting at the NICER team's default, the "
                "archive's files read-only and a working copy of its filter file revised (as nicerl2's help "
                "does for read-only archive data). HEASARC does not reprocess old NICER data, so this "
                "reduction, never the archive's own cleaned events, is what a NICER spectrum reads. Stores "
                "one product of kind l2 in the nicer bucket: xti/event_cl/ni<obsid>_0mpu7_cl.evt (the "
                "cleaned events, with their good time intervals and detector selection inside) and "
                "auxil/ni<obsid>.mkf (the revised filter file). The ufa event files are not stored: they "
                "serve only the 3C50 background model, which these tools do not support; NICER's background "
                "here is SCORPEON (nicer_spect).\n"
                "ONE PRODUCT PER RECIPE: the download's record, the HEASoft release, the NICER calibration "
                "and the geomagnetic data identify the product; when the store holds it, the call returns "
                "its record at once ('made': false).\n"
                "FAILS loudly, storing nothing, when the record names no NICER archive download (an "
                "earlier acquire's download, which lacks the unfiltered events, included: acquire again), "
                "the download lacks its filter file, or nicerl2 fails or writes no cleaned events (its exit "
                "status and output are in the error)."
            ),
            "properties": {
                "raw": {
                    "kind": "record",
                    "description": (
                        "The record of the NICER observation's archive download (its key "
                        "raw/<obsid>/.../recipe.json), as acquire returns it or the data catalog lists it."
                    ),
                },
            },
            "required": ["raw"],
        },
        "returns": {
            "$stdout": "log",
            "/obsid": "measured",
            "/record": "measured",
            "/made": "measured",
            "/files": "measured",
        },
    },
    "research_toolkit.xspec_utils.nicer_spect": {
        "module": "xspec_utils.lib.NICER",
        "fn": "nicer_spect",
        "writes": ["db"],
        "algorithm_version": "2",
        "description": (
            "Make the NICER team's standard spectral products of one NICER level-2 product with the "
            "SCORPEON background model, and store them as a product load_data takes. Call this once per "
            "NICER ObsID after nicer_l2, before load_data. No XSPEC session required."
        ),
        "args_schema": {
            "type": "object",
            "description": (
                "METHOD: runs nicerl3-spect, the NICER team's spectral pipeline, on the level-2 product's "
                "cleaned events and filter file with the SCORPEON background model as an XSPEC model "
                "script (bkgmodeltype=scorpeon bkgformat=script outlang=python), every other setting "
                "at the NICER team's default: the spectrum (optimal grouping, systematic errors and "
                "quality flags as nicerl3-spect sets them), the target and sky ARFs, the RMF, the "
                "background RMF and the SCORPEON background script, stored as one product of kind "
                "spect in the nicer bucket, laid out as nicerl3-spect writes them "
                "(xti/event_cl/ni<obsid>mpu7_sr.pha, ...).\n"
                "ONE PRODUCT PER RECIPE: the level-2 product's record, the HEASoft release and the NICER "
                "calibration identify the product; when the store holds it, the call returns its record "
                "at once ('made': false).\n"
                "FAILS loudly, storing nothing, when the record names an archive download (reduce it with "
                "nicer_l2 first) or no NICER level-2 product, the product lacks its cleaned event or "
                "filter file, or nicerl3-spect fails (its exit status and output are in the error; status "
                "218 means it made no usable spectrum or response, e.g. no good exposure)."
            ),
            "properties": {
                "l2": {
                    "kind": "record",
                    "description": (
                        "The record of the NICER observation's level-2 product (its key "
                        "l2/<obsid>/.../recipe.json), as nicer_l2 returns it or the data catalog lists it."
                    ),
                },
            },
            "required": ["l2"],
        },
        "returns": {
            "$stdout": "log",
            "/obsid": "measured",
            "/record": "measured",
            "/made": "measured",
            "/files": "measured",
        },
    },
}
