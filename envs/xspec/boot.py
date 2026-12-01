# XSPEC session setup for an analyst REPL in this environment (run once at REPL start).
# A failure is reported on stderr; the REPL still starts, and a tool needing XSPEC fails visibly.
import sys

try:
    from xspec import AllModels, Fit, Plot, Xset

    Fit.query = "no"
    Xset.allowPrompting = False
    Xset.chatter = 5
    Plot.xAxis = "keV"
    # Fits use finite-difference gradients: "xset DISABLE_ANALYTIC_GRAD yes forces every fit (and HMC
    # trajectory) onto the FD path" (XSPEC manual, https://heasarc.gsfc.nasa.gov/docs/software/xspec/manual/
    # node422.html). XSPEC 13.0's (HEASoft 6.37.1) analytic gradient gave a NICER source model's parameter 4
    # a zero gradient beside the SCORPEON background sources, so the fit never moved it (6643010101).
    Xset.addModelString("DISABLE_ANALYTIC_GRAD", "yes")
except Exception as exc:
    print(f"boot.py: XSPEC session setup failed: {exc!r}", file=sys.stderr)
else:
    try:
        AllModels.lmod("relxill", "/data/fzhou/XSPEC/relxill/")
    except Exception as exc:
        print(f"boot.py: relxill local models not loaded: {exc!r}", file=sys.stderr)
