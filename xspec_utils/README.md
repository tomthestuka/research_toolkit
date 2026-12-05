# xspec_utils

A Python/Bash toolkit for joint spectro-polarimetric analysis of X-ray binary data from **IXPE**, **NICER**, and **NuSTAR**, built on top of [HEASoft/XSPEC](https://heasarc.gsfc.nasa.gov/xanadu/xspec/) and [ixpeobssim](https://ixpeobssim.readthedocs.io/). Developed for the Cyg X-1 campaign but designed to be reusable for other bright X-ray binaries. The current instrument set (IXPE + NICER + NuSTAR) is a starting point — the loader, reduction scripts, and epoch definitions are all designed to be extended modularly to additional missions (e.g. Chandra, XMM, Swift) by adding a new file locator module and a matching branch in `xspec_help.load_data`.

## Features

- **Batch data reduction** shell scripts for IXPE, NICER, and NuSTAR pipelines
- **Automated point-source detection** via image centroiding (`find_src.py`) with DS9 region output
- **Unified data loader** that assigns XSPEC data groups across instruments in a single call (`xspec_help.load_data`), extensible to new instruments
- **Stokes I/Q/U spectral extraction** for IXPE polarization cubes and PHA spectra
- **Joint fitting helpers**: multi-panel plotting with model component decomposition, fit-state freezing for snapshotting
- **Fully customisable epoch management** for multi-observation campaigns, applicable to any source

## Repository layout

```
lib/                        # Python library modules
  xspec_help.py             # Core: data loading, fitting, inspection, rebinning
  red_ixpe.py               # IXPE reduction: PCUBE, PHA1/Q/U extraction, MJD, hardness ratio
  NICER.py                  # NICER reduction: the nicer_l2 (nicerl2) and nicer_spect (nicerl3-spect) tools
  NuSTAR.py                 # NuSTAR file locators (PHA grouped, RMF, ARF)
  find_src.py               # Automated source centroiding and region file generation
  src_pos.py                # Catalogue of IXPE source coordinates (RA, Dec)
  epoch.py                  # Epoch definitions: obs-ID groupings and spectral states

IXPE/
  filter_inst_bkg_IXPE.sh   # Batch unzip + instrumental background rejection

NICER/
  nicer_red.sh              # Batch nicerl2 + nicerl3-spect reduction (SCORPEON background model)

NuSTAR/
  nustar_red.sh             # Batch nuproducts (FPMA/FPMB) + source detection
  nustar_grp.sh             # Batch optimal grouping via ftgrouppha

Joint_data_ana/
  spec_decomp.ipynb         # Example: joint spectro-polarimetric fitting across epochs
```

## Prerequisites

| Dependency | Version tested | Purpose |
|---|---|---|
| [HEASoft](https://heasarc.gsfc.nasa.gov/lheasoft/) | 6.37.1 | XSPEC, `nicerl2`/`nicerl3-spect`, `nuproducts`, `ftgrouppha` |
| [CALDB](https://heasarc.gsfc.nasa.gov/docs/heasarc/caldb/) | current | Calibration files for NICER, NuSTAR, IXPE |
| Python | >= 3.10 | Type hint syntax (`X | None`, `tuple[...]`) |
| [ixpeobssim](https://ixpeobssim.readthedocs.io/) | latest | IXPE pipeline (`xpselect`, `xpbin`), IRFs, polarization cubes |
| [PyXSPEC](https://heasarc.gsfc.nasa.gov/xanadu/xspec/python/html/) | (bundled with HEASoft) | Scripted spectral fitting |
| [relxill](http://www.sternwarte.uni-erlangen.de/~dauser/research/relxill/) | latest | Relativistic reflection model (loaded via `AllModels.lmod`) |
| astropy, numpy, scipy, matplotlib | standard | FITS I/O, numerics, plotting |

### Environment setup

Source the HEASoft and CALDB environment before launching Python/Jupyter:

```bash
# HEASoft (HEASARC's conda build: HEADAS is the heasoft/ folder inside its conda prefix)
conda activate /path/to/heasoft-prefix
export HEADAS=/path/to/heasoft-prefix/heasoft
. "$HEADAS/headas-init.sh"

# CALDB
export CALDB=/path/to/CALDB
export CALDBCONFIG="$CALDB/software/tools/caldb.config"
export CALDBALIAS="$CALDB/software/tools/alias_config.fits"
export GEOMAG_PATH="$CALDB/data/gen/pcf/geomag"
```

## Quick start

### 1. Data reduction (shell)

Run from within each instrument's data directory:

```bash
# IXPE: unzip + instrumental background filtering
cd IXPE/ && nohup ./filter_inst_bkg_IXPE.sh > filter_inst_bkg_IXPE.out 2>&1 &

# NICER: Level 2 (nicerl2), then Level 3 spectral products
cd NICER/ && nohup ./nicer_red.sh > nicer_red.out 2>&1 &

# NuSTAR: source detection + nuproducts + optimal grouping
cd NuSTAR/ && nohup ./nustar_red.sh > nustar_red.out 2>&1 &
cd NuSTAR/ && nohup ./nustar_grp.sh > nustar_grp.out 2>&1 &
```

> **Important — do not parallelise.** The reduction shell scripts loop over observations sequentially by design. Running multiple obs-IDs of the same instrument in parallel causes race conditions and CALDB cache corruption. Launch one script per instrument at a time, and let each complete before starting another pass.
>
> **CALDB must be reliable and local.** These pipelines read calibration files intensively; remote / FTP-mounted CALDB is very likely to break the run mid-way. Keep CALDB on local disk and do **not** schedule cron jobs that update or sync CALDB while a reduction is in flight.

### 2. Joint spectral fitting (Python / Jupyter)

```python
import sys
sys.path.append("/path/to/lib")

from xspec import AllModels, Fit, Xset
AllModels.lmod("relxill", "/path/to/relxill/")
Fit.query = "no"
Xset.allowPrompting = False

import xspec_help, epoch
from src_pos import SRC_COORD

# Load one epoch (NuSTAR + NICER + IXPE Stokes I/Q/U) from the data store: one record per ObsID,
# in the epoch's order, as catalog_utils.data_catalog lists them (the process holds store keys)
idx = xspec_help.load_data(
    epoch=epoch.epoch["E5"],
    ixpe=ixpe_record,
    nicer=[nicer_record_1, nicer_record_2],
    nustar=[nustar_record],
)

# Fit a model
xspec_help.fit_tbabs_polconst_diskbb_polconst_relxillCp(
    indices=idx,
    log_path="fit_E5.log",
)

# Inspect: broadband spectrum + per-DU Stokes decomposition
fig, ax, figs = xspec_help.inspect_epoch(
    indices=idx,
    e_bins=[2., 3., 4., 5., 6., 8.],
    title="Epoch E5",
)
```

### 3. Source detection (CLI)

```bash
python3 lib/find_src.py event_file.evt --outdir regions/ \
    --src_rad 1.0 --bkg_inner_rad 2.0 --bkg_outer_rad 3.0
# Outputs: src.reg, bkg.reg, verify.png in regions/
```

## API reference

---

### `xspec_help` — core fitting and visualisation

---

#### `xspec_help.load_data(epoch, ixpe=None, nicer=None, nustar=None, ...)`

Loads all instruments for one epoch into XSPEC from the data store and returns a nested index dict.

```python
def load_data(
    epoch: dict,
    ixpe: dict | list | None = None,
    nicer: dict | list | None = None,
    nustar: dict | list | None = None,
    ixpe_erange: list[float] = [2.0, 8.0],
    nicer_erange: list[float] = [0.22, 15.0],
    nustar_erange: list[float] = [4.0, 50.0],
    nustar_use_bkg: bool = False,
    clear_existing: bool = True,
    chatter: bool = False,
    staged: str | None = None,
) -> dict
```

**Parameters**

| Parameter | Type | Default | Description |
|---|---|---|---|
| `epoch` | `dict` | — | Single-epoch sub-dict from `epoch.epoch`, e.g. `epoch.epoch['E5']`. Expected keys: `'IXPE'`, `'NICER'`, `'NuSTAR'` (each a list of obs-ID strings) and `'STATE'`. Instruments absent from the dict are silently skipped.|
| `ixpe` | record | `None` | The record (`{store, bucket, key, version_id}`, a product's `recipe.json`) of the product holding the IXPE ObsID's Stokes I/Q/U source and background PHA1 files found by `red_ixpe.spectra` anywhere in the product. Required when `'IXPE'` is in `epoch`. |
| `nicer` | record(s) | `None` | One record per NICER ObsID, in the epoch's order: `nicer_spect`'s product (`spect/<obsid>/...`, `nicerl3-spect`'s outputs in `xti/event_cl/` with the SCORPEON model script, made from `nicer_l2`'s level-2 product) and no other: another kind is refused before staging; `NICER.products` finds them. Required when `'NICER'` is in `epoch`. |
| `nustar` | record(s) | `None` | One record per NuSTAR ObsID, in the epoch's order: products holding `products/*sr_grp.pha`, `*bk.pha`, `*rmf`, `*arf` (FPMA, FPMB). Required when `'NuSTAR'` is in `epoch`. |
| `ixpe_erange` | `list[float]` | `[2.0, 8.0]` | Energy range `[lo, hi]` in keV to *notice* for IXPE spectra. |
| `nicer_erange` | `list[float]` | `[0.22, 15.0]` | Energy range `[lo, hi]` in keV to *notice* for NICER spectra: by default the NICER thread's recommended range for a SCORPEON background (user ruling 2026-11-30), within `NICER.BAND` (0.22–15.01 keV, the channels `nicerl3-spect` marks good), else `ValueError` before staging. |
| `nustar_erange` | `list[float]` | `[4.0, 50.0]` | Energy range `[lo, hi]` in keV to *notice* for NuSTAR spectra. |
| `nustar_use_bkg` | `bool` | `False` | Load NuSTAR background spectrum. Disabled by default because clean background regions are often unavailable for bright sources like Cyg X-1. |
| `clear_existing` | `bool` | `True` | Call `AllData.clear()` and `AllModels.clear()` before loading. With `False` the spectra are added after those the session holds (new indices and data groups), so the first instrument is data group 1 only on a cleared session. |
| `chatter` | `bool` | `False` | Print file paths and per-instrument loading summaries. |
| `staged` | `str \| None` | `None` | Where records are staged (`storelib.stage_in`, every file checked against its recorded sha256); default a new temporary folder (`load_data-staged-*`), kept for the session, whose files XSPEC and the mark read (scratch in the CI pipeline's classes). |

Before staging, each record is checked: one per ObsID, a product's `recipe.json`, and a key whose
subject is that ObsID (`<kind>/<obsid>/...`); otherwise `ValueError`. The IXPE copies are read-only;
the NICER and NuSTAR copies are writable, since `load_data` sets their `XFLT0001` keyword.

**Data-group assignment**

Data groups are assigned **first-come-first-served with respect to the epoch definition**: the loader iterates over the keys of the epoch dict in insertion order, and the first instrument encountered starts at group 1. The `epoch.py` convention lists `NuSTAR → NICER → IXPE`. Reorder the keys in `epoch.py` and the data-group numbering changes accordingly. Each NuSTAR FPM (FPMA and FPMB) occupies its own data group, so one NuSTAR observation contributes two groups and two observations contribute four groups; each NICER observation occupies one group; each IXPE detector unit gets one group.

**IXPE Stokes gain linking**

For each IXPE DU the three spectra (Stokes I, Q, U) are loaded into consecutive XSPEC indices within the same data group. The gain slope of Q and U are linked to the I gain slope of the same DU (`r.gain.slope.link = AllData(I_idx).response.gain.slope`) to enforce a shared energy-scale calibration. The gain offset is frozen to zero for all three.

**Returns**

A uniform nested dict keyed by `instrument → obsid → detector → list of XSPEC spectrum indices`. Only instruments present in `epoch` appear. Data groups are not returned explicitly; recover a spectrum's data group via `AllData(spec_idx).dataGroup`. One more key, `'mark'`, holds `session_mark()` as the call left the session (see below): pass the dict unchanged to the fit, status and plot functions, which run only while the session still holds that data.

```python
# example: 2 NuSTAR obs (FPMA+FPMB each), 2 NICER obs, 1 IXPE obs
{
    'NuSTAR': {
        '<nustar_obsid_1>': {'FPMA': [1], 'FPMB': [2]},
        '<nustar_obsid_2>': {'FPMA': [3], 'FPMB': [4]},
    },
    'NICER': {
        '<nicer_obsid_1>': {'mpu7': [5]},
        '<nicer_obsid_2>': {'mpu7': [6]},
    },
    'IXPE': {
        '<ixpe_obsid>': {
            'DU1': [7,  8,  9],   # I, Q, U
            'DU2': [10, 11, 12],
            'DU3': [13, 14, 15],
        },
    },
}
```

Per-detector lists are always ordered by spectrum index; IXPE DU lists are ordered `[I, Q, U]`. NuSTAR FPM labels follow sorted filename order.

**Allowed keys**

| Level | Instrument | Allowed keys |
|---|---|---|
| `instrument` | — | `'NuSTAR'`, `'NICER'`, `'IXPE'` |
| `detector`   | `NuSTAR` | `'FPMA'`, `'FPMB'` |
| `detector`   | `NICER`  | `'mpu7'` |
| `detector`   | `IXPE`   | `'DU1'`, `'DU2'`, `'DU3'` |

The NICER `'mpu7'` key is not a physical detector — it is the conventional label for the co-added, MPU-averaged spectrum produced by the standard NICER pipeline (`nicerl3-spect`) after good-detector screening. It is the **only** allowed detector key under NICER, so `indices['NICER'][obs]['mpu7']` is always a single-element list of one XSPEC spectrum index. The key is kept to preserve the uniform `instrument → obsid → detector → [spec_idx, ...]` shape across all instruments.

**The session mark.** `session_mark()` hashes what the XSPEC session holds: for each loaded spectrum, in index order, its data group, its noticed channels and the bytes of its spectrum, background, RMF and ARF files (a name that reads no file is hashed as its name). `check_mark(indices)` raises `ValueError` unless `indices` holds a `'mark'` equal to the session's now: `fit_tbfeo_plabs_polconst_diskbb_polconst_relxillCp` and the `skills/session.py` tools (`run_fit`, `xspec_status`, `plot_fit`, `plot_iqu`) call it first, so a fit, a status or a plot is always of the data the `load_data` result it was given names (a later `load_data`, a cleared session or a changed noticed range is refused: load again). The model is not part of the mark.

**IXPE responses from the installed ixpeobssim.** ixpeobssim writes its own CALDB path into the `RESPFILE`/`ANCRFILE` of the PHA files it bins, so a PHA names the CALDB of whichever ixpeobssim binned it (here a human environment's, or a pip --user install since removed, in which case XSPEC loads the spectrum with no response). A toolkit call runs in its package's environment, so its responses are that environment's: for each IXPE source spectrum (XSPEC uses the source's response for its background), `load_data` and `red_ixpe.HR` read both names through `xspec_help.assign_responses`, and an absolute name under an `ixpeobssim/caldb/` tree is read at the same relative path inside the installed ixpeobssim's CALDB (`ixpeobssim.IXPEOBSSIM_CALDB`, `xspec_help.resolve_response`), whether or not the named file exists. Each file read in place of the header's is assigned to the spectrum and named in a printed `Response: <file> <key>: <path inside the CALDB>` line, under one line naming the installed CALDB root. The installed file named under another spelling of its path (a symlinked mount) is kept as named. A file the installed CALDB lacks raises `FileNotFoundError` naming both paths. The PHA files are left as they are.

---

#### `xspec_help.fit_tbfeo_plabs_polconst_diskbb_polconst_relxillCp(indices, ...)` (the `fit_tbfeo_hss` tool)

Defines and fits `constant * tbfeo * plabs * (polconst*diskbb + polconst*relxillCp)` for Cyg X-1 in the HSS (the same scope warning as below applies).

```python
def fit_tbfeo_plabs_polconst_diskbb_polconst_relxillCp(
    indices: dict,
    spec_pref: list[str] = ['NuSTAR', 'NICER', 'IXPE'],
    audit_data: bool = True,
    log_path: str | None = None,
    chatter_level: int = 10,
    start: dict = TBFEO_HSS_START,
    n_iterations: int = 10,
) -> dict
```

- `indices`: `load_data`'s result; `check_mark(indices)` runs first.
- `spec_pref`: picks the reference data group as below.
- `start`: every value the fit starts from, `{'group1', 'reference_group', 'other_groups'}`, each
  `{"<component>.<parameter>": {"values": v, "frozen": f}}` (either key optional; `v` a number or
  XSPEC's `[value, delta, min, bot, top, max]`), set by `set_start(model, start, unlink=False)`:
  every group but the reference gets `other_groups`, each named parameter unlinked first (by default
  `constant.factor` freed and `plabs.index` freed from `[0, 0.1, -3, -3, 3, 3]`); the reference gets
  `reference_group` (by default `constant.factor` frozen at 1, `plabs.index` frozen); then data group
  1's model gets `group1` (by default `plabs.coef` frozen at 1 and Fit 5 of thermal_emission.ipynb:
  `TBfeo.nH` 0.40 frozen, `polconst.psi` 63 free, `polconst_6.psi` -27 frozen, `polconst_6.A` 0.03,
  `diskbb.Tin` 0.43, `diskbb.norm` 1.3e5, `relxillCp` `Incl` 37, `a` 0.998, `Index1` 3, `logN` 15,
  `Afe` 7 and `kTe` 100 frozen, `Rin` -2.5 and `gamma` 2.05 free, `logxi` 3, `refl_frac` 1). The
  default `TBFEO_HSS_START` equals the manifest's declared default of `start` (a test reads both), so
  each tool call's receipt records the start it ran with. Each group must name at least the
  parameters the default names (a start leaving one out would fit from XSPEC's own default):
  otherwise `ValueError` listing the missing ones, before anything is set.
- `n_iterations`: `Fit.nIterations` for the fit (default 10, XSPEC's own), set before it, so the
  result does not depend on an earlier `run_fit`'s setting.
- `log_path`: the model and fit summary go to the log at `chatter_level` (`Xset.logChatter`, restored
  afterwards); the console keeps its chatter, so the call's printed text holds only what it returns.

Returns `{'fit_stat', 'dof', 'free', 'stdout', 'exit_code'}` and, with `log_path`, `products` naming
the log. `free` is `free_parameters()`: every parameter neither frozen nor linked at the best fit with
XSPEC's sigma, `{"model": {data group: {"<component>.<parameter>": {"value", "sigma"}}}, "response":
{spectrum: {"gain.<parameter>": {"value", "sigma"}}}}` (groups and spectra as text; a spectrum's gain
parameters while its gain is on, `Response.gain.isOn`); `stdout` prints it (`free_lines(free)`), one
`<data group|spectrum> <n> <name> = <value> +/- <sigma>` line each.

---

#### `xspec_help.fit_tbabs_polconst_diskbb_polconst_relxillCp(indices, ...)`

Defines and fits the model `constant * tbabs * (polconst*diskbb + polconst*relxillCp)` with physically motivated initial values for Cyg X-1.

> **Scope warning.** This helper is **specifically tuned for Cyg X-1 in its high/soft state (HSS)**. The initial values (nH, `diskbb` `Tin`/`norm`, `relxillCp` geometry, polarisation angles) encode HSS-appropriate priors and will not converge sensibly on other sources or other spectral states. Use it as a template, not as a black box: for new sources, states, or model compositions, prototype interactively first, validate the fit, and only then wrap the recipe into its own `fit_*` function following the same pattern.

```python
def fit_tbabs_polconst_diskbb_polconst_relxillCp(
    indices: dict,
    spec_pref: list[str] = ['NuSTAR', 'NICER', 'IXPE'],
    audit_data: bool = True,
    log_path: str | None = None,
    chatter_level: int = 10,
) -> None
```

**Parameters**

| Parameter | Type | Default | Description |
|---|---|---|---|
| `indices` | `dict` | — | Return value of `load_data`. Used to look up data-group numbers. |
| `spec_pref` | `list[str]` | `['NuSTAR', 'NICER', 'IXPE']` | Instrument preference list for the reference cross-calibration constant. See below. |
| `audit_data` | `bool` | `True` | If `True`, print file paths and count rates for every loaded spectrum at the top of the log. |
| `log_path` | `str \| None` | `None` | If given, the verbose `AllModels.show` / `Fit.show` output is written to this file. If `None`, output goes to the notebook/terminal. |
| `chatter_level` | `int` | `10` | XSPEC chatter level used for the logged model/fit summary. Restored to 5 afterwards. |

**The `spec_pref` parameter in detail**

`spec_pref` controls which instrument's cross-calibration `constant` factor is designated as the reference (frozen to 1.0). All other data groups have their constants freed to float. This is the standard approach when jointly fitting multi-instrument spectra: one instrument anchors the flux scale and the others absorb residual calibration offsets.

The selection algorithm walks through `spec_pref` left-to-right and picks the **first entry that is a key in `indices`**, then uses the first obs / first detector / first spectrum under that instrument as the reference:

```python
for inst in spec_pref:
    if inst in indices:
        first_obs = next(iter(indices[inst]))
        first_det = next(iter(indices[inst][first_obs]))
        first_idx = indices[inst][first_obs][first_det][0]
        ref_grp  = AllData(first_idx).dataGroup
        break
```

Then every data group is iterated; the reference group gets `constant.frozen = True, value = 1.0` and all others get `constant.link = "", constant.frozen = False`.

**Practical examples**

- Default `['NuSTAR', 'NICER', 'IXPE']`: NuSTAR is preferred. If the epoch has NuSTAR, the constant on its first FPM is frozen to 1; every other NuSTAR FPM, NICER obs, and IXPE DU constant is free.
- IXPE-only epoch (e.g. E3, E4): NuSTAR and NICER are absent from `indices`, so the search falls through to IXPE and DU1's group becomes the reference.
- NuSTAR + IXPE epoch (no NICER, e.g. E6): NuSTAR is found first; the remaining NuSTAR FPMs and all IXPE DUs are freed relative to the first NuSTAR FPM.
- To override and use NICER as reference: pass `spec_pref=['NICER', 'NuSTAR', 'IXPE']`.

**Initial parameter values set by this function**

| Component | Parameter | Value | Frozen? |
|---|---|---|---|
| `tbabs` | `nH` | 0.45 | no |
| `polconst` (diskbb) | `psi` | 63.0° | no |
| `polconst` (relxillCp) | `psi` | −27.0° | yes |
| `polconst` (relxillCp) | `A` | 0.03 | no |
| `diskbb` | `Tin` | 0.43 keV | no |
| `diskbb` | `norm` | 1.3×10⁵ | no |
| `relxillCp` | `Incl` | 37° | yes |
| `relxillCp` | `a` | 0.998 | yes |
| `relxillCp` | `Rin` | −2.5 (RISCO units) | no |
| `relxillCp` | `Index1` | 3.0 | yes |
| `relxillCp` | `gamma` | 2.4 | no |
| `relxillCp` | `logxi` | 3.0 | no |
| `relxillCp` | `logN` | 15.0 | yes |
| `relxillCp` | `Afe` | 1.0 | yes |
| `relxillCp` | `kTe` | 300.0 keV | yes |
| `relxillCp` | `refl_frac` | 1.0 | no |

---

#### `xspec_help.robust_fit(verbose=True, max_iter_simplex=10, max_iter_leven=100)`

> ⚠ **Not currently working.** This helper is presently broken and should not be relied on — the Simplex → Levenberg-Marquardt chain does not behave as intended. Use XSPEC's `Fit.perform()` directly until this is fixed.

Intended design: two-stage fitting — Simplex (derivative-free global exploration) followed by Levenberg-Marquardt (gradient polish) — with the fit method restored to Levenberg-Marquardt on exit.

**Returns** `(stat, dof)` — final fit statistic and degrees of freedom.

---

#### `xspec_help.inspect_fit(spec_groups, ...)`

Multi-instrument spectrum + residual plot.

```python
def inspect_fit(
    spec_groups: dict,          # {'label': [spec_idx, ...], ...}
    plot_type: str = 'ufspec',
    residuals: tuple = ('delchi',),
    title: str = '',
    xlim: tuple | None = None,
    xscale: str = 'log',
    yscale: str = 'log',
    figsize: tuple | None = None,
    legend: bool = True,
    show_model: bool = True,
    show_components: bool = True,
) -> tuple[Figure, list[Axes]]
```

`spec_groups` maps a label string to a list of XSPEC spectrum indices, e.g. `{'IXPE Det': [7, 10, 13], 'NICER': [5, 6], 'NuSTAR': [1, 2, 3, 4]}`. Each spectrum index produces one error-bar series. When `show_components=True`, `Plot.add = True` is set temporarily and every additive model component is overlaid as a dashed line (one copy, from the first spectrum of the first group). Returns `(fig, axes)`.

---

#### `xspec_help.inspect_epoch(indices, e_bins, ...)`

One-call wrapper: broadband spectrum + residuals panel **and** per-DU Stokes I/Q/U decomposition figures. Builds `spec_groups` and `iqu_groups` automatically from the `load_data` return dict, so only instruments present in the epoch appear.

```python
def inspect_epoch(
    indices: dict,
    e_bins,
    title: str = '',
    xlim: tuple[float, float] = (1.0, 79.0),
    xscale: str = 'log',
    yscale: str = 'log',
    plot_type: str = 'ufspec',
    residuals: tuple = ('delchi', 'ratio'),
) -> tuple[Figure, list[Axes], list[tuple]]
```

**Returns** `(fig, axes, figs)` where `figs` is the list of per-DU `(fig, (ax_i, ax_q, ax_u))` tuples from `plot_iqu_decomp` (empty if IXPE is absent).

---

#### `xspec_help.plot_iqu_decomp(iqu_groups, e_bins, ...)`

Per-DU Stokes I/Q/U three-panel figures with additive component overlays, rebinned to `e_bins` using inverse-variance weighting.

```python
def plot_iqu_decomp(
    iqu_groups: dict,       # {'DU1': [I_idx, Q_idx, U_idx], ...}
    e_bins,
    show_components: bool = True,
    title_prefix: str = '',
    figsize: tuple = (14, 4),
) -> list[tuple[Figure, tuple[Axes, Axes, Axes]]]
```

Returns one `(fig, (ax_i, ax_q, ax_u))` tuple per DU label.

---

#### `xspec_help.rebin_plot(spec_idx, e_edges, plot_type='ufspec')`

Extracts XSPEC plot data for one spectrum and rebins to coarser energy edges using inverse-variance weighting. For visualisation only — does not affect the fit.

**Returns** `(e_cen, y, yerr)` — band-centre energies, weighted mean y values, and propagated 1σ errors.

---

#### `xspec_help.group_pha(pha, member, outfile, e_edges, staged=None)` and `group_pha_file(infile, outfile, e_edges)`

`group_pha` (the tool) groups one file of a stored product: `pha` is the product's record (its key
ends in `recipe.json`), staged with `storelib.stage_in` below `staged` (default a new temporary folder,
`group_pha-staged-*`, kept: the grouped copy names its response there; apart from `load_data`'s staged copies, whose NICER and NuSTAR copies it edits), each
file checked against its recorded hash; `member` is the file's path inside the product. A record of
one object, or a member that is no file of the product, raises
`ValueError`, the latter naming the product's files: a member is one of the files the product's
`recipe.json` lists, so a file lying beside them in the staged folder is none. It then calls
`group_pha_file`.

`group_pha_file` writes a grouped copy of a PHA file with custom energy bin edges derived from the file's own RMF EBOUNDS. Load `outfile` into XSPEC instead of `infile` when coarser binning is needed. A relative `RESPFILE`, `ANCRFILE` or `BACKFILE` name that resolves next to `infile` is written as that absolute path: XSPEC reads a relative name against its working directory, so the copy then loads from any folder.

```python
group_pha(pha: dict, member: str, outfile: str, e_edges: sequence[float], staged: str | None = None) -> dict
group_pha_file(infile: str, outfile: str, e_edges: sequence[float]) -> dict
```

Returns `{'products': [{'path': outfile, 'caption': ...}], 'stdout', 'exit_code'}`.

Example:
```python
e_bins = [2., 3., 4., 5., 6., 8.]
q_src = red_ixpe.get_pha_q(f_src)
q_grp = q_src.replace('.fits', '_grp.fits')
xspec_help.group_pha_file(q_src, q_grp, e_bins)
AllData(f'{grp}:{idx} {q_grp}')
```

---

#### `xspec_help.freeze_all(thaw=False)`

Freezes (or thaws when `thaw=True`) every non-linked parameter across all data groups. Handy for **snapshotting the current fit**: call `freeze_all()` once you're happy with a set of best-fit values so you can save them. Unfreezing later with `freeze_all(thaw=True)` is not preferred but workable: it will break the frozen const=1 on the reference spectrum.

---

#### `xspec_help.audit_paths()`

Prints a formatted table of file paths (PHA, background, RMF, ARF) and count rates over the noticed channels for every currently loaded XSPEC spectrum: `net ± its standard deviation`, `total` (without background subtraction) and, while a model is defined, `current model` (the folded model's rate), from `Spectrum.rate`. Called automatically by the `fit_*` helpers when `audit_data=True`, before they set their model, so their audit block names a model only when the session already had one.

---

### `red_ixpe` — IXPE reduction

---

#### `red_ixpe.get_all_file_list(obs_dir, obs, chatter=False)`

Lists the Level-2 event files (`event_l2/*evt2_v??_rej.fits`) of one observation in its folder `obs_dir` (its product staged from the store). Handles the special cases `01002901_picorr` (pi-corrected files) and `03002599` (non-`_rej` files). Raises `ValueError` if no files are found.

**Returns** `list[str]` — paths to the event files, sorted.

#### `red_ixpe.spectra(folder, obs)`

The Stokes I source and background PHA1 spectra of `obs` below `folder` (`ixpe<obs>_det<n>_evt2_v<NN>[_rej]_{src,bkg}_pha1.fits`), DU1 to DU3; where a detector unit has spectra of both the rejected and the plain events (`03002599`), the rejected ones (as the earlier loader read them, first in its list); `ValueError` unless one is left per role and detector unit. The working copy `01002901_picorr` of the earlier layout is a folder name, not an ObsID: in the store its spectra are a product of ObsID `01002901`. `load_data` finds the IXPE spectra with it.

---

#### `red_ixpe.pcube(obs, file_list, ...)`

Extracts an IXPE polarization cube (PCUBE) for one observation, background-subtracts it, and returns both.

```python
def pcube(
    obs: str,
    file_list: list[str],
    ebinning: list[float] | None = None,
    src_rad: float | None = None,
    bkg_inner_rad: float | None = None,
    bkg_outer_rad: float | None = None,
    ra: float | None = None,
    dec: float | None = None,
    irf_date: str | None = None,
    changes: bool = True,
    overwrite: bool = True,
    chatter: bool = False,
    *,
    outdir: str,
    products: list | None = None,
) -> tuple[xBinnedPolarizationCube, xBinnedPolarizationCube]
```

A PCUBE depends on the chosen binning and regions, so it is a science artifact: `pcube` links the observation's level-2 files into `outdir` and runs the pipeline on the links (ixpeobssim writes each product beside the file it reads), so every file it writes lands in `outdir` and the observation database is only read. A `products` list, when given, is extended with one `{"path", "caption"}` per PCUBE file the call wrote (`changes=True`, with the selected event lists) or read (`changes=False`). When `changes=False` only `obs`, `file_list` and `outdir` are required; the `_src_pcube` / `_bkg_pcube` files an earlier call wrote in `outdir` are read, and their absence raises `FileNotFoundError` naming them. When `changes=True` all spatial and IRF parameters are required and the full `ixpeobssim` pipeline (`xpselect` → `xpbin PCUBE`) is re-run. Background scaling is applied as `bkg_pcube *= src_pcube.backscal() / bkg_pcube.backscal()` before subtraction.

**Returns** `(src_pcube, bkg_pcube)` as `xBinnedPolarizationCube` objects.

---

#### `red_ixpe.pha(obs, file_list, ...)`

Extracts IXPE PHA1 Stokes I spectra (plus matching PHA1Q and PHA1U files) for one observation via `ixpeobssim`.

```python
def pha(
    obs: str,
    file_list: list[str],
    src_rad: float | None = None,
    bkg_inner_rad: float | None = None,
    bkg_outer_rad: float | None = None,
    ra: float | None = None,
    dec: float | None = None,
    irf_date: str | None = None,
    changes: bool = True,
    overwrite: bool = True,
    chatter: bool = False,
    *,
    outdir: str | None = None,
    products: list | None = None,
) -> tuple[list[str], list[str]]
```

Same `changes` toggle as `pcube`. When `changes=True`, runs `xpselect` + `xpbin PHA1/PHA1Q/PHA1U` with IRF name `ixpe:obssim{irf_date}_alpha075:v13` on links to the level-2 inputs in `outdir` (required), so the selected event lists and the 18 spectra (I/Q/U, source and background, per DU) land in `outdir` and the inputs are only read; `products`, when given, is extended with one `{"path", "caption"}` per spectrum. Library code writes no store (ruling: only a manifest tool writes the store); a tool wrapping `pha` would store the spectra as a product. Inputs that are not `ixpe<obs>_det<n>_evt2_v<NN>[_rej].fits`, `changes=True` without `outdir`, and `overwrite=False` raise `ValueError` before anything runs. When `changes=False` the spectra beside the inputs are read. The Q and U files are derived from the I paths by `red_ixpe.get_pha_q` / `red_ixpe.get_pha_u`.

**Returns** `(src_pha_list, bkg_pha_list)` — each a list of three paths ordered DU1, DU2, DU3.

---

#### `red_ixpe.get_pha_q(pha_path)` / `red_ixpe.get_pha_u(pha_path)`

Derive the Stokes Q or U PHA path from the Stokes I PHA path by replacing the first occurrence of `pha1` with `pha1q` or `pha1u` in the filename.

---

#### `red_ixpe.get_mjd(obs, file_list)`

Reads `TSTART`, `TSTOP`, `MJDREFI`, `MJDREFF`, and `TIMEZERO` from the EVENTS header of the first event file for `obs`.

**Returns** `(mjd_start, mjd_stop, mjd_mid)` as floats.

---

#### `red_ixpe.HR(obs, src_pha_file_list, bkg_pha_file_list, s_bin, h_bin, chatter=False)`

Computes the hardness ratio `H/S` for a given observation by loading PHA files into XSPEC, noticing the soft (`s_bin`) and hard (`h_bin`) energy bands, and summing net count rates.

**Returns** `(hr, hr_err)`. Raises `ValueError` if either band has a non-positive net rate.

---

### `NICER` — NICER's level-2 reduction (`nicer_l2`) and spectral products (`nicer_spect`)

**Download and reduction are separate steps** (user ruling 2026-12-05). HEASARC does not reprocess old
NICER data ("improvements are not regularly applied to old data in the archive ... it is always
recommended to run nicerl2 on fresh data that you obtain from the NICER archive",
[NICER thread](https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/nicerl2/)): an old processing's
cleaned events lack the `FPM_SEL` extension `nicerarf` reads (`nicerl3-spect` fails with "column INDEF
not found" in `NicerUtils.pm`) and its filter file the `SOLAR_PHI` column SCORPEON reads (1200120103,
5100320104, 1133010132; 2026-12-04). So `heasarc_utils.acquire` stores what `nicerl2` reads (unfiltered
events, housekeeping, `auxil/`), `nicer_l2` reduces it to the level-2 product, and `nicer_spect` reads only
that product, never the archive's cleaned files or products.

NICER's background is the NICER team's **SCORPEON** model (user ruling 2026-11-30, replacing 3C50),
used as the HEASARC threads describe it
([overview](https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/scorpeon-overview/),
[XSPEC](https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/scorpeon-xspec/),
[versions](https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/scorpeon-versions/),
[`nicerl3-spect`](https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/help/nicerl3-spect.html)), as a
fittable XSPEC background model (the recommended form). 3C50, which reads the ufa events, is not
supported.

**Where the products are** (user ruling 2026-11-30: the archive's layout and the threads', not a
hand-built one). `nicerl2` writes the cleaned events into `cldir`, by default `<obsid>/xti/event_cl/`, and
revises the filter file `auxil/ni<obsid>.mkf`; the level-2 product keeps both at those paths.
`nicerl3-spect` writes every output beside the cleaned events, `<obsid>/xti/event_cl/` by default, named
after `ni<obsid>`: `mpu7_sr.pha`, `mpu7.rmf`, `mpu7.arf`, `mpu7_sk.arf` (sky ARF), `mpu7_bg.rmf`
(background RMF; the online help says `_bk`, the installed parameter file and the SCORPEON thread `_bg`),
and `mpu7_bg.py` (the SCORPEON model, `bkgformat=script outlang=python`).

- `NICER.nicer_l2(raw)` (the `nicer_l2` tool) — runs `nicerl2 indir=<obsid folder> cldir=<production>/xti/event_cl
  mkfile=<production>/auxil/ni<obsid>.mkf clobber=YES`, every other parameter its default (the NICER team's
  standard calibration and screening; `filtcolumns=NICERV6`), on a stored NICER archive download (`raw`,
  acquire's record): the download is staged read-only into a temporary folder, removed afterwards, linked
  as `<obsid>` in the folder `nicerl2` runs from, and its filter file copied writable into the production,
  as `nicerl2`'s help does for read-only archive data ("Make working copy of .mkf file in output directory;
  Run nicerl2 with mkfile and cldir options"). Stored as the product `l2/<obsid>/<short hash>/` in the
  `nicer` bucket: `xti/event_cl/ni<obsid>_0mpu7_cl.evt` (GTI, per-MPU GTI and `FPM_SEL` extensions inside)
  and `auxil/ni<obsid>.mkf` (`L2_TOOL`, `L2_ALGORITHM_VERSION` "1", `L2_KIND` "l2"); the ufa files, 3C50's
  input, are left in the production's scratch (main's ruling: 2.9 GB for 1200120103 against 0.88 GB of
  cleaned events). The recipe's settings are the HEASoft release, the NICER CALDB index's SHA-256 and the
  SHA-256 of the geomagnetic files `filtcolumns=NICERV6` reads (`GEOMAG_FILES` in `$GEOMAG_PATH`:
  `kp_potsdam.fits`, `solarphi_oulu.fits`), so a release, calibration or geomagnetic update is a new
  product. No setting of its own (main's ruling): a store product is the mission team's standard
  reduction. Returns `{"obsid", "record", "made", "files", "stdout", "exit_code"}`. A run ending with a
  non-zero status, or one writing no cleaned events, raises `RuntimeError` naming it and its output; a
  missing `GEOMAG_PATH` or geomagnetic file raises before the run; nothing is stored. Bounded by
  `NICERL2_TIMEOUT_S` (3600 s); call ceiling 7200 s. Measured: `nicerl2` took 65 s on 1133010132 and 224 s on 1200120103; the whole
  call on 1200120103 took 357 s against a CI store (staging 2.3 GB, storing 0.93 GB; then `nicer_spect` 36 s,
  EXPOSURE 11028; 2026-12-04).
- Both tools run their HEASoft task through `NICER._run`, in a session of its own: a task past its bound
  is ended with its whole process group (`nicerl2`'s Perl runs its subtasks as child processes) and
  `RuntimeError` names the bound and the output's tail. Each production claims its recipe for `LEASE_S`
  (3 h), above both call ceilings, so a claim never lapses while its call runs (stateless review F1).
  `nicer_l2`'s scratch peaks near three times the gunzipped download (the staged download, `nicerl2`'s ufa
  events, the outputs; about 7 GB for 1200120103).
- `NICER.check_spect(record)` — `ValueError` unless the product's `recipe.json` names the tool `TOOL` at
  `algorithm_version` 2 or above (version 1 read an archive download's cleaned events); `load_data` calls it
  on every NICER record before staging (review F2).
- `NICER.names(obs)` — `nicerl3-spect`'s default output names.
- `NICER.products(obs, obs_dir)` — the products in `obs_dir`'s `xti/event_cl/` (a staged `nicer_spect`
  product); returns `{"folder", "pha", "rmf", "arf", "background"}`, `background` the SCORPEON model
  script. Raises `ValueError` naming where it looked when the folder holds no spectrum or lacks a response,
  the sky ARF, the background RMF or the script.
- `NICER.BAND` — (0.22, 15.01) keV, the channels `nicerl3-spect` marks good (default `noticerange`
  22:1500; QUALITY bad elsewhere); `load_data` refuses a `nicer_erange` outside it.
- `NICER.download_observation(record)` — the ObsID the unfiltered events `xti/event_uf/ni<obsid>_0mpu<n>_uf.evt`
  of a `nicer` product's `recipe.json` name (one ranged read); `NICER.observation(record)` — the ObsID of the
  one `xti/event_cl/ni<obsid>_0mpu7_cl.evt` a level-2 product lists, refusing a `raw/` download naming
  `nicer_l2`. A data set seeded for a test serves both. `ValueError` for another bucket, a non-product
  record, or none or several ObsIDs.
- `NICER.nicer_spect(l2)` (the `nicer_spect` tool) — runs `nicerl3-spect <obsid>
  bkgmodeltype=scorpeon bkgformat=script outlang=python ufafile=NONE clobber=YES` (`NICER.SETTINGS`;
  every other parameter its default; HEASoft's batch settings `HEADASNOQUERY`, `HEADASPROMPT=/dev/null`,
  [scripting](https://heasarc.gsfc.nasa.gov/lheasoft/scripting.html)) on a stored NICER level-2 product
  (`l2`, `nicer_l2`'s record): the product is staged into a temporary folder, removed afterwards; a
  production folder holds its `xti/event_cl/ni<obsid>_0mpu7_cl.evt` and `auxil/ni<obsid>.mkf` as links,
  and `nicerl3-spect` runs from a folder of its own where a link named `<obsid>` reaches it, as the threads
  run it, so its scripts name files `<obsid>/xti/event_cl/...`. What it wrote (not the links) is stored as
  the product `spect/<obsid>/<short hash>/` in the `nicer` bucket at `xti/event_cl/...` (`TOOL`,
  `ALGORITHM_VERSION` "2", `KIND` "spect"). The recipe's settings are `SETTINGS`, the HEASoft release
  (`fversion`) and the SHA-256 of the CALDB's NICER index (`$CALDB/data/nicer/xti/caldb.indx`), so a new
  release or calibration is a new product. Returns `{"obsid", "record", "made", "files", "stdout",
  "exit_code"}`, `stdout` ending in a line naming the product's record. A run ending with a non-zero status
  raises `RuntimeError` naming it and its output (218: no usable spectrum or response, e.g. no good
  exposure); nothing is stored. Bounded by `SPECT_TIMEOUT_S` (3000 s); call ceiling 3600 s
  (`tool_config.yaml`).

**In `load_data`** (the threads' load order): data, response, ARF, then the SCORPEON model
(`xspec_help.load_scorpeon`): `nicer_bkgspect` set to
the spectrum's index and the script executed with `from xspec import *`'s names, from a folder beside
the staged product (`.<hash>.nicerl3/`) where a link named `<obsid>` reaches it ("you must run both from
the same working directory"). The script defines two models as XSPEC sources of their own, source 99
`nxb` (non-X-ray background and noise peak) and source 98 `sky` (X-ray sky), with their responses (background RMF; RMF
and sky ARF) on that spectrum and their a priori values, ranges and frozen flags; the source model stays
source 1 (`Model(...)` leaves them alone). XSPEC keeps such a model only for the data group of a
spectrum holding its source's response, so other instruments' groups carry no background parameters; a
second NICER spectrum's script sets its own group and leaves the first's (both checked on 6643010101).
The spectrum then fits with cstat (`Fit.statMethod = "cstat <n>"`, that spectrum alone; the thread:
"Use the Poisson statistics ("cstat" or "pgstat")", and pgstat needs a background spectrum; user ruling
2026-11-30), named in a printed line. Then the noticed range, and, per the thread, for a range
starting at or above 0.5 keV the noise norm, `lhb_em` and `gal_nh` are frozen, at or above 1.0 keV also
`halo_em` (`xspec_help.freeze_scorpeon_low_energy`, `SCORPEON_LOW_ENERGY`), named in a printed line;
the default range, the thread's 0.22–15 keV, freezes nothing. The thread's "ignore bad" is the noticed
range here: PyXspec 6.37.1 refuses the per-spectrum `ignore("bad")` of `nicerl3-spect`'s own load script
("Invalid ignore/notice string: 1:bad"), and `AllData.ignore("bad")` would reach every instrument.
**XSPEC model data:** the SCORPEON sky model's halo and local hot bubble are apec plasmas; HEASoft 6.37
ships no model data files (`ftgetmodeldata` help), and without the apec files (`ftgetmodeldata
modelname=apec modelversion=latest`, 1.3 GB) every evaluation prints "Cannot find any APEC files" and the
fit stalls. Installed 2026-11-30 (user ruling) into `$HEADAS/spectral/modelData`: apec 3.1.3 (coco, line,
nei_comp, nei_line) and 3.1.0 (eigen, ionbal), 1.31 GB, each SHA-256 as `spectral/manager/modelDataFiles.csv`
lists it.
**Validated 2026-11-30** (before `nicer_l2`: `nicer_spect` version 1 read the archive's cleaned events,
whose 2023 processing already carries `FPM_SEL` and `SOLAR_PHI`; `load_data` no longer takes the archive's
static file) on NICER 6643010101 (Cyg X-1, 4746.5 s; acquire `raw/6643010101/44c8810b`,
`nicer_spect` `spect/6643010101/6307662d.3`, both through `store produce`): `tbabs*(diskbb+nthcomp)`, `kT_e`
50 keV frozen, cstat. 1–10 keV, SCORPEON parameters frozen at their a priori values: C 7354.4 / 150,
`Gamma` 2.815 ± 0.006; the archive's static SCORPEON v22 file: pgstat 7397.8 / 150, `Gamma` 2.812 ± 0.006;
predicted background 0.3905 ct/s (model) vs 0.3902 ct/s (archive file), data 10364 ct/s. With the
SCORPEON parameters free as the script sets them, `cor_norm` ends at its lower limit (3.327; a priori
3.914) and `trel_norm` at 0 (a priori 5.954), and XSPEC pegs `Gamma` at its start ("zero alpha-matrix
diagonal element"): C 12390.9 / 147 at 1–10 keV, 154535.8 / 204 at 0.22–15 keV. Cause (main's
investigation): XSPEC 13.0's analytic gradient; with `xset DISABLE_ANALYTIC_GRAD yes`, now set by
`envs/xspec/boot.py` for every analyst session, the free fit converges through `store produce`: 1–10 keV
C 7285.0 / 147, `Gamma` 2.8826 ± 0.0099, `nH` 0.614, with `cor_norm` at its lower limit (3.327), `trel_norm`
0 and `leel_norm` 1120 (its range is wide by design: the thread leaves LEEL free); 0.22–15 keV C 126787.4 /
204, `Gamma` 3.271 ± 0.004 (frozen SCORPEON 127204.7 / 210; archive static file 125279.3 / 210). The
real-data test runs the boot file and asks the fit to converge.
**Host gap** (main, 2026-11-30): this change edits `tests/test_outputs.py` (its staging), so the CI
pipeline counts its `cygx1_ixpe`/`cygx1_nustar` data tests as the change's; those data sets are absent on
this host, so `layer_b.data` fails here until they are placed. `free_parameters` names a named model's
parameters `<model>:<component>.<parameter>` (`nxb:niscorpv23_nxb.cor_norm`), so the fit tools report
the background parameters fitted with the source.

---

### `NuSTAR` — NuSTAR file locators

All three functions share the same signature pattern: `(obs: str, obs_dir: str, chatter=False)`, `obs_dir` the observation's folder (its product staged from the store). They glob under `<obs_dir>/products/` and raise `ValueError` if exactly two matches are not found (one per focal-plane module).

#### `NuSTAR.pha(obs, obs_dir)`
Locates optimally-grouped source (`*sr_grp.pha`) and background (`*bk.pha`) PHA files for FPMA and FPMB.
**Returns** `tuple[list[str], list[str]]` — `(src_phas, bkg_phas)`, each a two-element list.

#### `NuSTAR.rmf(obs, obs_dir)`
Locates RMF files for FPMA and FPMB (sorted alphabetically, giving FPMA first).
**Returns** `list[str]`.

#### `NuSTAR.arf(obs, obs_dir)`
Locates ARF files for FPMA and FPMB (sorted alphabetically).
**Returns** `list[str]`.

---

> **Adding a new instrument.** `NICER.py` and `NuSTAR.py` are deliberately thin: each is just a small set of `pha` / `rmf` / `arf` glob helpers with raise-on-ambiguity behaviour. To support a new mission (Chandra, XMM, Swift XRT, ...), drop in an analogous `<INST>.py` module exposing the same trio, then add a matching `elif inst == '<INST>':` branch in `xspec_help.load_data` that calls those helpers, sets `XFLT0001` if needed, handles energy noticing, and appends to the returned index dict. No other code needs to change.

---

### `find_src` — automated point-source centroiding

---

#### `find_src.run_extraction(evt_path, outdir, src_rad, bkg_inner_rad, bkg_outer_rad)`

Centroiding pipeline for a single FITS event file. Constructs a 1000×1000 pixel histogram of the X/Y event coordinates, identifies the brightest pixel, and refines the centroid within a 20-pixel window using `scipy.ndimage.center_of_mass`. Converts the pixel centroid to sky coordinates using either table-column WCS (NuSTAR) or standard image WCS (IXPE).

> **Point sources only.** The centroiding assumes a single dominant peak in the event image. It is not appropriate for extended sources, crowded fields, or targets that are not the brightest emitter in the FOV — in those cases, build regions by hand in DS9 instead.

```python
def run_extraction(
    evt_path: str,
    outdir: str,
    src_rad: float,           # arcminutes
    bkg_inner_rad: float,     # arcminutes
    bkg_outer_rad: float,     # arcminutes
) -> dict
```

The regions depend on the chosen radii, so they are science artifacts. Writes into `outdir`:
- `src.reg` — DS9 `fk5; circle(RA, Dec, radius")` region
- `bkg.reg` — DS9 `fk5; annulus(RA, Dec, r_in", r_out")` region
- `verify.png` — log-scale event image with source and background overlays

Returns `{"ra", "dec", "products": [src.reg, bkg.reg], "figures": [verify.png], "stdout", "exit_code"}`; a failure returns `exit_code` 1 with the error under `stderr`, and the CLI exits with that code.

**CLI usage:**
```bash
python3 lib/find_src.py event_file.evt --outdir regions/ \
    --src_rad 1.0 --bkg_inner_rad 2.0 --bkg_outer_rad 3.0
# outputs: src.reg, bkg.reg, verify.png in regions/
```

`NuSTAR/nustar_red.sh` calls the upstream copy of `find_src.py` (`/data/fzhou/XSPEC/Cyg_X-1/lib/`), which still writes into `event_cl/`.

---

### `epoch` — observing epoch definitions

`epoch.epoch` is a `dict[str, dict]`. The shipped version holds 12 entries (E1–E12) for the Cyg X-1 campaign, but the structure is **fully customisable and source-agnostic**: you can rename the epoch keys, change the number of epochs, drop or add instruments, and define whatever `STATE` labels fit your target (e.g. orbital phases, outburst stages, flare/quiescent, spectral hardness bins). The loader only reads the instrument keys present in each entry, so adapting the file is the main integration point for a new source.

Each entry has the structure:

```python
{
    'IXPE':    ['XXXXXXXXX'],          # list of 9-digit obs IDs (optional)
    'NICER':   ['XXXXXXXXXX', ...],    # one or more obs IDs (optional)
    'NuSTAR':  ['XXXXXXXXXXX', ...],   # one or more obs IDs (optional)
    'STATE':   'LHS' | 'HSS' | ...,    # arbitrary user-defined label
}
```

Any subset of the instrument keys may be present; the loader silently skips absent ones. The order of keys is also the data-group ordering — see [Data-group assignment](#xspec_helpload_dataepoch-ixpenone-nicernone-nustarnone-).

| Epoch | State | IXPE obs | NICER | NuSTAR |
|---|---|---|---|---|
| E1 | LHS | 01002901 | yes | yes |
| E2 | LHS | 01250101 | yes | yes |
| E3 | HSS | 02008201 | — | — |
| E4 | HSS | 02008301 | — | — |
| E5 | HSS | 02008401 | yes (×2) | yes |
| E6 | HSS | 02008501 | — | yes (×2) |
| E7 | HSS | 02008601 | yes | yes |
| E8 | LHS | 03002201 | yes | yes |
| E9 | LHS | 03003101 | — | — |
| E10 | LHS | 03010001 | — | — |
| E11 | LHS | 03010101 | yes (×3) | — |
| E12 | HSS | 03002599 | — | — |

---

### `src_pos` — IXPE source coordinates

`SRC_COORD: dict[str, tuple[float, float]]` maps IXPE observation IDs to manually determined `[RA, Dec]` in degrees (J2000 / FK5). Currently covers all 12 Cyg X-1 observations. Coordinates are determined from the IXPE event data; the pi-corrected variant `01002901_picorr` has a slightly different centroid.

In principle this catalogue is superseded by the on-the-fly centroiding in `find_src.py`, but `find_src` has not been tested on IXPE event files and `src_pos` remains the operational source for IXPE reductions.

## AI tool interface: what each tool writes

`skills/__init__.py` (`TOOL_MANIFEST`) is what `auto_research` reads. A file a tool writes is a
science artifact, a store product or scratch. The files the xspec_utils tools below write are
artifacts: each goes under an argument of kind `output`, which names its `shape` (`file` or
`prefix` here) and a `default` file name, and the runtime places it in the call's own folder. The
tool returns each file a report may cite under `products` (`{"path", "caption"}`) or, for a PNG,
under `figures`. `plot_fit` appends `.png` to a name without it; `plot_iqu` drops a trailing
`.png` from its prefix.

| Tool | Output argument | Default name | Returned |
|---|---|---|---|
| `group_pha` | `outfile` (file) | `grouped.pha` | `products`: the grouped PHA |
| `nicer_l2` | — (a store product) | — | `record` of the product `l2/<obsid>/...` |
| `nicer_spect` | — (a store product) | — | `record` of the product `spect/<obsid>/...` |
| `fit_tbfeo_hss` | `log_path` (file) | `fit_tbfeo_hss.log` | `products`: the fit log; `fit_stat`, `dof`, `free` |
| `run_fit` | `log_path` (file) | `run_fit.log` | `products`: the fit log; `fit_stat`, `dof`, `stat_per_dof`, `free` |
| `plot_fit` | `save_path` (file) | `fit.png` | `figures`: one PNG |
| `plot_iqu` | `save_path_prefix` (prefix) | `iqu` | `figures`: `<prefix>_DU<n>.png` per DU |

`load_data` reads the data store: its `ixpe`, `nicer` and `nustar` arguments are records (kind
`record`), staged into a temporary folder kept for the session and checked; it tags the NICER and NuSTAR
copies (`XFLT0001 = 'Stokes:0'`) so XSPEC tells them from IXPE Stokes spectra; the stored objects stay
as they are.

**Return roles** (each entry's `returns`): what each returned key and text output is, for the
runtime's value boxes. `load_data`: `/IXPE`, `/NICER`, `/NuSTAR` echo `epoch` (the indices are
computed from it alone), `/mark` measured, `$stdout` log. `fit_tbfeo_hss`, `run_fit`: `/fit_stat`,
`/dof`, `/stat_per_dof`, `/free` measured, `$stdout` measured (it prints those values; the XSPEC
summary goes to the log only), `$products` log (the fit log mixes fitted values with the start's
constants). `xspec_status`: statistics, `/n_spectra` (`AllData.nSpectra`) and `/n_groups` measured,
`/model_expression` constant, `$stdout` measured. `plot_fit`, `plot_iqu`:
`$stdout` and `$products` log (a figure carries no value). `group_pha`: `$stdout` log, `$products`
measured. `nicer_l2`, `nicer_spect`: `/obsid` (read from the stored product's listing), `/record`, `/made`,
`/files` measured, `$stdout` log (`nicerl2`'s or `nicerl3-spect`'s own output); each declares
`writes: ["db"]`, `algorithm_version` "1" and "2".

**Declared defaults.** Every code value that shapes a result is an argument with a manifest
`default` equal to the function's signature default (`tests/test_manifest.py` reads both from the
source): `load_data`'s three energy ranges (parameters) and `nustar_use_bkg`, `clear_existing`,
`chatter` (settings); `fit_tbfeo_hss`'s `start` (a parameter) and `spec_pref`, `audit_data`,
`n_iterations`;
`run_fit`'s `n_iterations`; `plot_iqu`'s `e_bins`; `plot_fit`'s `plot_type`.

`fit_tbfeo_hss`, `run_fit`, `xspec_status`, `plot_fit` and `plot_iqu` take `load_data`'s result as
`indices` (kind `data`, passed by reference to that result) and check its mark first.
`group_pha` takes a store record (`pha`) and the member's path (`member`); it reads no path argument.

`group_pha` reads its input's `RESPFILE` and `ANCRFILE` through `resolve_response`, writes the
files it reads into the copy's header, and names each one read in place of the header's in
stdout. It raises on a spectrum whose `RESPFILE` is `none` (the NICER spectra here) or names a
response found nowhere.

Tests (`tests/test_outputs.py`) write under a folder of their own (`tmp_path / "out"`) and read the
data sets only; those that load or reduce spectra store them in a throwaway store first (the root
conftest's `store` fixture), as does `group_pha`'s record test. `tests/test_staged_layout.py` checks the
readers on a staged ObsID folder and `load_data`'s record checks. `tests/test_manifest.py` (no XSPEC)
checks every entry's `returns` and that every declared default is the function's own.

## IXPE background filtering

Instrumental background rejection follows the method described in [Di Marco et al. (IXPE background)](https://github.com/aledimarco/IXPE-background). The script `filter_inst_bkg_IXPE.sh` applies `filter_background.py` from that repository to all observations.

## Notes

- The `epoch.py` file defines 12 observing epochs (E1--E12) for Cyg X-1, spanning both the low/hard state (LHS) and the high/soft state (HSS). Adapt this file for other sources.
- `src_pos.py` stores manually determined IXPE source coordinates. In principle this should be depreciated and be replaced by `find_src.py`, but I haven't tested it on IXPE event files. For NuSTAR, centroids are computed on-the-fly by `find_src.py`.
- IXPE Stokes Q and U PHA files are derived from the I file path by replacing `pha1` with `pha1q`/`pha1u`.
- NuSTAR background loading is disabled by default (`nustar_use_bkg=False`) because clean background regions are often unavailable for bright sources like Cyg X-1.

## Changelog

- 2026-11-04 — Output arguments (auto_research plan B5). `group_pha.outfile`, `run_fit.log_path`,
  `fit_tbfeo_hss.log_path`, `plot_fit.save_path` and `plot_iqu.save_path_prefix` declare kind
  `output` with a `shape` and a default file name. `group_pha` and the fit log writers return their
  files under `products`; `group_pha` writes relative response, ARF and background names as
  absolute paths; `run_fit`'s stdout carries the returned values as returned; `plot_fit` appends
  `.png` to a name without it and `plot_iqu` drops a trailing `.png` from its prefix. New
  `tests/test_outputs.py`.
- 2026-11-04 — `xspec_help.resolve_response`: a response a PHA header names under a removed
  ixpeobssim install is read inside the installed ixpeobssim's CALDB at the same relative path;
  `xspec_help.assign_responses` gives it to a loaded spectrum (`load_data`'s IXPE path,
  `red_ixpe._sum_counts`/`HR`) and returns a `Response:` line each caller prints; `group_pha`
  reads it and writes it into the copy. Data files are left as they are. Tests in `tests/test_outputs.py`.
- 2026-11-04 — Every response under an `ixpeobssim/caldb/` tree is read from the installed
  ixpeobssim's CALDB, not only a missing one (a call's responses belong to its environment's
  fingerprint); `Response:` lines name only files read in place of the header's.
  `red_ixpe._sum_counts` summed spectra `1 .. n-1` and left out the last one loaded, so
  `red_ixpe.HR`'s soft and hard rates (and the hardness ratio and its error) left out the last
  spectrum of its file list (DU3's for a DU1-DU3 list); it now sums all `n`. It also summed
  `Spectrum.rate[1]`, the net rate's standard deviation (PyXspec's docstring calls it a variance;
  it equals the `STAT_ERR` sum in quadrature), as a variance, so `HR`'s rate errors (and the
  hardness-ratio error) were too large (on 02008201, 2-8 keV: about 4 times); they now add in
  quadrature. `HR` is not a manifest tool, so no runtime receipt carries the old values.
- 2026-11-04 — `xspec_help.audit_paths` labelled `Spectrum.rate` wrongly: it printed `net=rate[2]`
  (the total rate) `± rate[3]` (the model rate), `total=rate[0]` (the net rate) and
  `bkg=rate[1]` (the net rate's standard deviation). It now prints net = rate[0] ± rate[1],
  total = rate[2] and, while a model is defined, current model = rate[3], checked against the
  source and background PHAs' `RATE`/`STAT_ERR`/`BACKSCAL` and the folded model. Affected: the
  audit block that `fit_tbfeo_hss` (`fit_tbfeo_plabs_polconst_diskbb_polconst_relxillCp`) and
  `fit_tbabs_bknpower_polconst_diskbb_polconst_relxillCp` write at the top of their fit log (or
  print, with no log) when `audit_data` is on, its default, and any direct `audit_paths()` call.
  `fit_tbfeo_hss` is a manifest tool, so fit logs and results receipted in earlier runs carry the
  old labels: there read `net=` as the total rate, `±` as the model rate, `total=` as the net rate
  and `bkg=` as the net rate's standard deviation.
- 2026-11-04 — The human reduction functions follow the output classes. `red_ixpe.pcube` takes a
  keyword `outdir`, links the level-2 inputs there and writes every product there (artifacts),
  listing them in an optional `products`; `red_ixpe.pha` records every Stokes I spectrum it writes
  beside its inputs through `obsdb_catalog.neutral.advance` with the radii, position and response
  set (obs-db items), and refuses an input outside the obs-db layout or `overwrite=False` before
  writing; `find_src.run_extraction(evt_path, outdir, ...)` and its CLI (`--outdir`, required)
  write `src.reg`, `bkg.reg` and `verify.png` into a folder of their own and return them.
- 2026-11-04 — Readers find an observation through `obsdb_catalog.locate`, so an obs-db laid out
  as HEASARC's archive (`<root>/<mission>/data/obs/.../<obsid>/`) or flat both work: `NICER.pha/
  rmf/arf` and `NuSTAR.pha/rmf/arf` (via `_obs_dir`), `red_ixpe.get_all_file_list` (via
  `obsdb_catalog._domain.obsid_dirs`), and `red_ixpe.pha`'s catalog record (the ObsID folder must
  be the one `locate` finds below the nearest `ixpe` folder; paths relative to that mission
  folder). `load_data` reads through these. Tests: `tests/test_obsdb_layout.py`; the `pha` test's
  fixture is laid out as HEASARC's archive.
- 2026-11-04 — The batch shell scripts (`IXPE/filter_inst_bkg_IXPE.sh`, `NICER/nicer_red.sh`,
  `NuSTAR/nustar_red.sh`, `NuSTAR/nustar_grp.sh`) still loop over flat `<obsid>/` folders in the
  current directory (the NuSTAR ones under `/data/fzhou/XSPEC/Cyg_X-1/NuSTAR`): they work on a
  flat obs-db only, and in a HEASARC-tree mission folder they find no ObsID and do nothing.
- 2026-11-10 — **The data store** (auto_research Phase 3 step 0b, S8). `load_data(epoch, ixpe=,
  nicer=, nustar=, ..., staged=)` takes records (manifest kind `record`) and stages them with
  `storelib.stage_in`; the path arguments, `ixpe_changes` and the IXPE reduction parameters are gone
  (the reduction path needed a position it was never given). `NICER`/`NuSTAR` locators take the
  ObsID's folder; `red_ixpe.get_all_file_list(obs_dir, obs)`; new `red_ixpe.spectra(folder, obs)`;
  `red_ixpe.pha(changes=True, source=, staged=)` stores its 18 spectra as one product through
  `storelib.produce` (kind `pha`), its selected events left in the temporary folder; the
  `obsdb_catalog` record and its layout check are gone. `envs/xspec/` gains boto3 + awscrt, s3fs,
  psycopg (lock re-solved with every earlier package pinned to its version). Tests:
  `tests/test_staged_layout.py` replaces `tests/test_obsdb_layout.py`; the IXPE loading and `pha`
  data tests store their inputs in a throwaway store. Note: `lib/` diverges from the mirrored working
  directory (`sync_from_src.sh` would revert these edits).
- 2026-11-10 — Stateless review fixes: `red_ixpe.pha(changes=True)` stages `source` and reduces its copies
  of the named inputs (the recipe's input is what is read); `red_ixpe.spectra` reads the rejected
  events' spectra where plain ones lie beside them (`03002599`, as the earlier loader did).
- 2026-11-10 — Ruling: only a manifest tool writes the store; library code never calls `storelib.produce`.
  `red_ixpe.pha(changes=True, outdir=, products=)` writes its spectra (and the selected event lists)
  into `outdir` and returns them, like `pcube`; `PHA_TOOL`/`PHA_VERSION`/`source`/`staged` are gone. Its
  data test checks the local outputs; the IXPE spectra the loading tests read are seeded through the
  CI seed channel (`seed`).
- 2026-11-28 — **Return roles and declared defaults** (auto_research value boxes, row 2). Every
  manifest entry declares `returns` (the role of each returned key and of `$stdout`/`$products`).
  `load_data`'s energy ranges become `parameter`s with declared defaults (`[2, 8]`, `[1, 10]`,
  `[4, 50]` keV; signature defaults now lists), `nustar_use_bkg` a setting; its settings declare their
  defaults. `fit_tbfeo_hss` takes `spec_pref` and `start` (every initial value and frozen flag, the old
  hard-coded values as its default `TBFEO_HSS_START`, set by `set_start`) and returns and prints
  `free`, the best-fit value of every free parameter (`free_parameters`, `free_lines`); `run_fit` does
  too. **Session mark:** `load_data` returns `mark` (`session_mark`); `fit_tbfeo_hss`, `run_fit`,
  `xspec_status` (now taking `indices`), `plot_fit` and `plot_iqu` refuse indices whose mark is not the
  session's (`check_mark`), so their receipts' chain through `indices` reaches the stored data they
  ran on. `run_fit` and `xspec_status` take `indices` (required). **`group_pha` takes a store
  record** (`pha`) and the member's path (`member`), staged into `group_pha_staged/`; the old function
  is `group_pha_file`. `plot_iqu`'s `e_bins` default moves into its signature. New
  `tests/test_manifest.py`; `tests/test_outputs.py` covers the mark, `free` and `group_pha`'s record.
  `lib/` diverges further from the mirrored working directory (`sync_from_src.sh` would revert this).
- 2026-11-28 — Stateless review fixes (row 2). `fit_tbfeo_hss` writes its model and fit summary to the
  log at `Xset.logChatter` and leaves the console's chatter alone (the console table of start values
  landed in its `$stdout`, declared measured); it takes `n_iterations` (default 10, XSPEC's own; an
  earlier `run_fit` left its own on the session) and refuses a `start` that leaves out a parameter the
  default names. `free` carries each value's `sigma` and the free gain parameters of each spectrum
  (`{"model", "response"}`). `xspec_status`'s `n_spectra` is `AllData.nSpectra` (it was the number of
  data groups) and `n_groups` is new. `load_data(clear_existing=False)` adds after the spectra the
  session holds (it overwrote spectrum 1 and data group 1). Ungated tests on a faked spectrum
  (`dummyrsp` + `fakeit`): the mark, `free_parameters`, `run_fit`, `xspec_status`, a linked parameter,
  the start refusal, `set_start`'s order; each tool's returned keys checked against its declared roles.
- 2026-11-30 — **NICER: SCORPEON, the archive's layout** (user rulings). `NICER.py`: `pha`/`rmf`/`arf`
  (globs in `xti/event_cl/`) replaced by `names`/`products` (nicerl3-spect's default names, in
  `xti/event_cl/` or the archive's `xti/products/`, either background form) and the new tool
  `nicer_spect` (manifest entry, `writes`, `algorithm_version` "1", call ceiling 3600 s): `nicerl3-spect`
  with the SCORPEON model script in PyXspec form on a stored download, stored as kind `spect`.
  `load_data`'s `nicer` takes that product (or a raw download's archive products); the SCORPEON model
  attaches by `load_scorpeon`, and the thread's low-energy freezes apply (`freeze_scorpeon_low_energy`).
  `free_parameters` reports named models' parameters (`nxb:`, `sky:`). `NICER/nicer_red.sh`: SCORPEON
  script form, `ufafile=NONE`, no hardcoded HEASoft or CALDB paths. NICER CALDB installed on this host
  (`goodfiles_nicer_xti_20240206`). Tests: `test_staged_layout.py` (the products' paths and refusals,
  `observation`), `test_nicer_spect.py` (a stand-in `nicerl3-spect` through the CI store).
- 2026-11-30 — CI pipeline and stateless review (`auto_research/tmp_review_nicer_scorpeon.md`), user
  rulings: a SCORPEON spectrum fits with cstat (set per spectrum by `load_data`); `nicer_erange`
  defaults to the thread's 0.22–15 keV and is refused outside `NICER.BAND`; a static background must be a
  SCORPEON one (`check_scorpeon_file`). `nicer_spect` stages into a temporary folder (its `staged`
  argument removed) and prints the stored record; `load_data` stages into a temporary folder by default;
  `_models` re-raises any XSPEC error but a group's missing named model; background RMF `_bg.rmf`; `/obsid`
  measured. Tests: the manifest entry against the code, the static-file check, the range refusal, the
  failed run storing nothing, two NICER spectra and the freezes in the real-data test.
- 2026-12-05 — **NICER: download and reduction are separate steps** (user ruling; main's rulings 1–5). New
  tool `nicer_l2` (`NICER.nicer_l2`, manifest entry, `writes`, `algorithm_version` "1", call ceiling
  7200 s): `nicerl2` on a stored archive download, read-only, a writable filter-file copy, every setting at
  the team's default; stores the cleaned events and the revised filter file as `l2/<obsid>/...` (no ufa
  events: 3C50 is not supported); the recipe holds the HEASoft release, the NICER CALDB index and the
  geomagnetic files' SHA-256. `nicer_spect` takes the level-2 product (`l2`, `algorithm_version` "2"),
  refusing an archive download naming `nicer_l2`. `load_data` takes for NICER only `nicer_spect`'s `spect`
  product, refused otherwise before staging; the archive's `xti/products/` branch and
  `NICER.check_scorpeon_file` removed (`NICER.products` reads `xti/event_cl/` alone, `background` the
  model script's path). `NICER/nicer_red.sh` runs `nicerl2` before `nicerl3-spect`. Tests:
  `test_nicer_spect.py` renamed `test_nicer.py` (both tools; a stand-in `nicerl2` checks read-only inputs
  and the writable filter-file copy; the data test `nicer_l2_raw`, NICER 1133010132, runs the real
  `nicerl2` and `nicerl3-spect`: `FPM_SEL` and `SOLAR_PHI` present, the spectrum made); removed with their
  code: `test_the_archives_own_products_with_a_static_background_are_found_in_xti_products`,
  `test_a_static_background_loads_only_when_scorpeon_made_it` and the `products` refusal cases for both
  folders and both background forms.
- 2026-12-05 — Stateless review (`auto_research/logs/dev/reviews/nicer_l2.md`) fixes: each NICER
  production claims for `LEASE_S` (3 h, above both call ceilings; F1); `load_data` refuses a NICER
  spectrum not made by `nicer_spect` version 2 or above (`NICER.check_spect`, F2); a task past its bound is
  ended with its subtasks (`NICER._run`, F4). Tests: the lease reaches `storelib.produce` and outlasts
  both ceilings, a hanging stand-in `nicerl2` and its child are ended within the bound, a seeded `spect`
  product is refused by `check_spect` and by `load_data` before staging. Residuals: a NICER download still
  GPG-encrypted is refused as holding no unfiltered events (not as locked); the leap-second table and
  HEASoft fixes that leave `fversion` unchanged are not in `nicer_l2`'s recipe; the geomagnetic files are
  hashed whole, so each update of them makes a new product.
