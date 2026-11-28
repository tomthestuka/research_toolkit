"""XSPEC session wrappers for the auto_research sandbox REPL subprocess.

Imported ONLY inside the persistent REPL subprocess (where xspec and HEASoft libs
are on the Python path). Never imported in the orchestration environment.

Wraps PyXSPEC calls that return serializable dicts for the sandbox JSON-line
protocol. Each plotting function produces exactly one PNG per call (or one per DU
for plot_iqu) so figure refs map cleanly to single paths.
matplotlib objects never cross the subprocess boundary.
"""

from __future__ import annotations

import hashlib
import os
import time as _time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from xspec import AllData, AllModels, Fit, Xset

import xspec_help  # human-authored lib; on sys.path via xspec_utils/__init__.py


def run_fit(indices: dict, n_iterations: int = 100, log_path: str | None = None) -> dict:
    """Run XSPEC Fit.perform() on the current session and return fit statistics.

    Call after load_data + fit_tbfeo_hss to refine convergence. May be called
    multiple times until stat/dof stabilises.

    Parameters
    ----------
    indices : dict
        Return value of load_data; the fit runs only while the session holds the
        data it names (``xspec_help.check_mark``).
    n_iterations : int
        XSPEC Fit.nIterations. Default 100.
    log_path : str or None
        If given, write verbose XSPEC fit output to this file.

    Returns
    -------
    dict with fit_stat, dof, stat_per_dof, free (``xspec_help.free_parameters``),
    stdout, exit_code, and products naming the log when log_path is given.
    """
    xspec_help.check_mark(indices)
    if log_path:
        Xset.openLog(log_path)
    try:
        Fit.nIterations = n_iterations
        Fit.perform()
    finally:
        if log_path:
            Xset.closeLog()

    dof = Fit.dof
    stat = Fit.statistic
    per_dof = stat / dof if dof > 0 else None
    free = xspec_help.free_parameters()
    result = {
        "stdout": f"Fit complete: stat={stat} dof={dof} stat/dof={per_dof}\n{xspec_help.free_lines(free)}",
        "fit_stat": stat,
        "dof": dof,
        "stat_per_dof": per_dof,
        "free": free,
        "exit_code": 0,
    }
    if log_path:
        result["stdout"] += f"\nFit log in {log_path}"
        result["products"] = [{"path": str(log_path), "caption": "XSPEC Fit.perform() log"}]
    return result


def xspec_status(indices: dict) -> dict:
    """Return the current XSPEC session state: loaded spectra, model, fit statistics.

    Call at any point after load_data to verify session progress; it answers only
    while the session holds the data *indices* (load_data's result) names.
    Returns a structured dict. Use xspec_help.audit_paths() for the full file-path /
    count-rate table.

    Returns
    -------
    dict with n_spectra, n_groups, model_expression, fit_stat, dof, stat_per_dof,
    stdout, exit_code.
    """
    xspec_help.check_mark(indices)
    n_groups = AllData.nGroups
    n_spectra = AllData.nSpectra
    if n_groups == 0:
        return {
            "stdout": "No spectra loaded.",
            "n_spectra": 0,
            "n_groups": 0,
            "model_expression": None,
            "fit_stat": None,
            "dof": None,
            "exit_code": 0,
        }

    try:
        model_expr = AllModels(1).expression
    except Exception:
        model_expr = None

    try:
        stat = Fit.statistic
        dof = Fit.dof
    except Exception:
        stat = None
        dof = None

    lines = [f"Loaded spectra: {n_spectra} in {n_groups} data group(s)"]
    if model_expr:
        lines.append(f"Model: {model_expr}")
    else:
        lines.append("No model set yet.")
    if stat is not None and dof and dof > 0:
        lines.append(f"Fit: stat={stat:.4f}  dof={dof}  stat/dof={stat/dof:.4f}")

    return {
        "stdout": "\n".join(lines),
        "n_spectra": n_spectra,
        "n_groups": n_groups,
        "model_expression": model_expr,
        "fit_stat": stat,
        "dof": dof,
        "stat_per_dof": stat / dof if (stat is not None and dof and dof > 0) else None,
        "exit_code": 0,
    }


def plot_fit(
    indices: dict,
    save_path: str | None = None,
    title: str | None = None,
    plot_type: str = "ufspec",
    residuals: list | None = None,
    xlim: list | None = None,
) -> dict:
    """Save a broadband spectrum + residuals panel for the current XSPEC session.

    Wraps xspec_help.inspect_fit. Accepts the indices dict returned by load_data
    to build the per-instrument spectrum groups (IXPE I-only, NICER, NuSTAR).
    Produces exactly one PNG. Call after load_data and at least one fit step.

    Parameters
    ----------
    indices : dict
        Return value of load_data; the plot is drawn only while the session holds
        the data it names (``xspec_help.check_mark``).
    save_path : str or None
        Full output PNG path ('.png' appended when missing). Auto-generated
        timestamped file if None.
    title : str or None
        Figure suptitle.
    plot_type : str
        XSPEC plot type: 'ufspec' or 'data'. Default 'ufspec'.
    residuals : list of str or None
        Residual panel types ('delchi' or 'ratio'). Default ['delchi'].
    xlim : list [xmin, xmax] or None
        Energy range in keV for the shared x-axis.

    Returns
    -------
    dict with figures (one entry), stdout, exit_code.
    """
    xspec_help.check_mark(indices)
    if AllData.nGroups == 0:
        return {"exit_code": 1, "stderr": "No spectra loaded. Call load_data first.", "stdout": ""}

    # Build spec_groups from indices (IXPE I-only, then NICER, then NuSTAR)
    spec_groups: dict = {}
    if "IXPE" in indices:
        ixpe = [dus[du][0] for dus in indices["IXPE"].values()
                for du in ("DU1", "DU2", "DU3") if du in dus]
        if ixpe:
            spec_groups["IXPE Det"] = ixpe
    if "NICER" in indices:
        nicer = [s for dets in indices["NICER"].values() for specs in dets.values() for s in specs]
        if nicer:
            spec_groups["NICER"] = nicer
    if "NuSTAR" in indices:
        nustar = [s for dets in indices["NuSTAR"].values()
                  for det in ("FPMA", "FPMB") if det in dets for s in dets[det]]
        if nustar:
            spec_groups["NuSTAR"] = nustar

    if not spec_groups:
        return {"exit_code": 1, "stderr": "No instruments found in indices.", "stdout": ""}

    if save_path is None:
        ts = _time.strftime("%Y%m%dT%H%M%S")
        save_path = os.path.join(os.getcwd(), f"fit_{ts}.png")
    if not save_path.lower().endswith(".png"):
        save_path += ".png"  # matplotlib picks the format from the extension
    os.makedirs(os.path.dirname(os.path.abspath(save_path)), exist_ok=True)

    fig, _axes = xspec_help.inspect_fit(
        spec_groups,
        plot_type=plot_type,
        residuals=tuple(residuals) if residuals else ("delchi",),
        title=title or "",
        xlim=tuple(xlim) if xlim else None,
    )
    fig.savefig(save_path, bbox_inches="tight", dpi=150)
    plt.close(fig)

    sha = hashlib.sha256(Path(save_path).read_bytes()).hexdigest()
    return {
        "stdout": f"Figure saved: {save_path}",
        "figures": [{
            "path": save_path,
            "caption": title or "Broadband spectrum and residuals",
            "mime_type": "image/png",
            "produced_by": "xspec_utils.skills.session.plot_fit",
            "created_at": _time.strftime("%Y-%m-%dT%H:%M:%SZ", _time.gmtime()),
            "sha256": sha,
        }],
        "exit_code": 0,
    }


def plot_iqu(
    indices: dict,
    e_bins: list = [2.0, 3.0, 4.0, 5.0, 6.0, 8.0],
    save_path_prefix: str | None = None,
    title_prefix: str | None = None,
) -> dict:
    """Save per-DU Stokes I/Q/U decomposition panels for the current XSPEC session.

    Wraps xspec_help.plot_iqu_decomp. Accepts the indices dict returned by
    load_data to build per-DU IQU groups. Produces one PNG per IXPE DU present
    (DU1, DU2, DU3). Call after load_data and at least one fit step.

    Parameters
    ----------
    indices : dict
        Return value of load_data (must contain 'IXPE'); the plot is drawn only
        while the session holds the data it names (``xspec_help.check_mark``).
    e_bins : list of float
        Energy bin edges in keV. Default [2, 3, 4, 5, 6, 8], the manifest's declared default.
    save_path_prefix : str or None
        Base path; '_DU1.png', '_DU2.png', etc. are appended per DU.
        Auto-generated timestamped prefix if None.
    title_prefix : str or None
        Prepended to each figure suptitle.

    Returns
    -------
    dict with figures (one entry per DU), stdout, exit_code.
    """
    xspec_help.check_mark(indices)
    if AllData.nGroups == 0:
        return {"exit_code": 1, "stderr": "No spectra loaded. Call load_data first.", "stdout": ""}

    # Build iqu_groups from indices (one [I, Q, U] list per DU)
    iqu_groups: dict = {}
    if "IXPE" in indices:
        for dus in indices["IXPE"].values():
            for du in ("DU1", "DU2", "DU3"):
                if du in dus:
                    iqu_groups[du] = dus[du]

    if not iqu_groups:
        return {"exit_code": 1, "stderr": "No IXPE data found in indices.", "stdout": ""}

    _title_prefix = title_prefix or ""

    if save_path_prefix is None:
        ts = _time.strftime("%Y%m%dT%H%M%S")
        save_path_prefix = os.path.join(os.getcwd(), f"iqu_{ts}")
    if save_path_prefix.lower().endswith(".png"):
        save_path_prefix = save_path_prefix[:-4]
    os.makedirs(os.path.dirname(os.path.abspath(save_path_prefix)), exist_ok=True)

    du_figs = xspec_help.plot_iqu_decomp(iqu_groups, e_bins, title_prefix=_title_prefix)
    du_names = list(iqu_groups.keys())

    figures = []
    saved = []
    for i, (du_fig, _axes) in enumerate(du_figs):
        du_label = du_names[i] if i < len(du_names) else f"DU{i + 1}"
        path = f"{save_path_prefix}_{du_label}.png"
        du_fig.savefig(path, bbox_inches="tight", dpi=150)
        plt.close(du_fig)
        sha = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        caption = f"Stokes IQU — {du_label}" + (f" ({_title_prefix})" if _title_prefix else "")
        figures.append({
            "path": path,
            "caption": caption,
            "mime_type": "image/png",
            "produced_by": "xspec_utils.skills.session.plot_iqu",
            "created_at": _time.strftime("%Y-%m-%dT%H:%M:%SZ", _time.gmtime()),
            "sha256": sha,
        })
        saved.append(path)

    return {
        "stdout": f"Saved {len(saved)} IQU figure(s): {', '.join(saved)}",
        "figures": figures,
        "exit_code": 0,
    }
