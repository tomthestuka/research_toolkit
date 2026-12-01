#!/usr/bin/env bash
# NICER spectral products for every ObsID folder here, with the SCORPEON background model (the NICER
# team's default), as the toolkit's nicer_spect tool makes them for one stored observation.
#
# Run from the folder holding the ObsID folders (each laid out as HEASARC's: xti/event_cl/, auxil/),
# with HEASoft and CALDB set up (xspec_utils/README.md, "Environment setup"):
#   nohup ./nicer_red.sh > nicer_red.out 2>&1 &
#
# nicerl3-spect writes its outputs beside the cleaned events, <obsid>/xti/event_cl/ (its help): the
# spectrum ni<obsid>mpu7_sr.pha, ni<obsid>mpu7.rmf/.arf, the sky ARF _sk.arf, the background RMF _bk.rmf,
# the SCORPEON background model as a PyXspec script _bg.py (bkgformat=script outlang=python) and a load
# script _load.py. The scripts name the files <obsid>/xti/event_cl/..., so load them in XSPEC from this
# folder (NICER thread "Using SCORPEON Models in XSPEC"). For a static background spectrum (_bg.pha) instead,
# pass bkgformat=file. ufafile=NONE: the ufa events serve only the 3C50 model (nicerl3-spect help).

set -u
: "${HEADAS:?source headas-init.sh of HEASoft first}"
: "${CALDB:?set CALDB, CALDBCONFIG and CALDBALIAS first}"
# No console: https://heasarc.gsfc.nasa.gov/lheasoft/scripting.html
export HEADASNOQUERY=
export HEADASPROMPT=/dev/null

LOG_L3="nicer_l3.log"
: > "$LOG_L3"   # truncate existing

# One ObsID at a time (README: the reductions are not run in parallel).
for obsid in [0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9]; do
  [[ -d "$obsid" ]] || continue

  echo "processing nicerl3-spect for $obsid"
  nicerl3-spect "$obsid" bkgmodeltype=scorpeon bkgformat=script outlang=python ufafile=NONE \
    clobber=YES >> "$LOG_L3" 2>&1 || echo "nicerl3-spect failed for $obsid (status $?); see $LOG_L3"

  echo "" >> "$LOG_L3"
done

echo "Done; see $LOG_L3 for details."
