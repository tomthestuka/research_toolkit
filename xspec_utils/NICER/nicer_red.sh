#!/usr/bin/env bash
# NICER level-2 reduction and spectral products for every ObsID folder here, with the SCORPEON background
# model (the NICER team's default), as the toolkit's nicer_l2 and nicer_spect tools make them for one stored
# observation.
#
# Run from the folder holding the ObsID folders (each laid out as HEASARC's: xti/event_uf/, xti/hk/, auxil/),
# with HEASoft, CALDB and GEOMAG_PATH set up (xspec_utils/README.md, "Environment setup"):
#   nohup ./nicer_red.sh > nicer_red.out 2>&1 &
#
# nicerl2 first: HEASARC does not reprocess old NICER data ("it is always recommended to run nicerl2 on
# fresh data that you obtain from the NICER archive", https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/nicerl2/).
# It writes the cleaned events into <obsid>/xti/event_cl/ and revises <obsid>/auxil/ni<obsid>.mkf in place
# (its help; these folders must be writable), every setting at the NICER team's default.
#
# nicerl3-spect writes its outputs beside the cleaned events, <obsid>/xti/event_cl/ (its help): the
# spectrum ni<obsid>mpu7_sr.pha, ni<obsid>mpu7.rmf/.arf, the sky ARF _sk.arf, the background RMF _bg.rmf,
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

LOG_L2="nicer_l2.log"
LOG_L3="nicer_l3.log"
: > "$LOG_L2"   # truncate existing
: > "$LOG_L3"

# One ObsID at a time (README: the reductions are not run in parallel).
for obsid in [0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9]; do
  [[ -d "$obsid" ]] || continue

  echo "processing nicerl2 for $obsid"
  if ! nicerl2 "$obsid" clobber=YES >> "$LOG_L2" 2>&1; then
    echo "nicerl2 failed for $obsid; see $LOG_L2"
    echo "" >> "$LOG_L2"
    continue
  fi
  echo "" >> "$LOG_L2"

  echo "processing nicerl3-spect for $obsid"
  nicerl3-spect "$obsid" bkgmodeltype=scorpeon bkgformat=script outlang=python ufafile=NONE \
    clobber=YES >> "$LOG_L3" 2>&1 || echo "nicerl3-spect failed for $obsid (status $?); see $LOG_L3"

  echo "" >> "$LOG_L3"
done

echo "Done; see $LOG_L2 and $LOG_L3 for details."
