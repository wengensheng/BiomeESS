#!/bin/bash
# -----------------------------------------------------------------------------
# Global/regional run in parallel blocks, for both run modes with ONE parameter file
# (para_files/parameters_GlobalBlockRun.nml, shared model parameters):
#
#   EQ : spin-up run. Cycles the forcing years, CO2 fixed at CO2_yr0, and WRITES the
#        restart files at the end of the run (Restart_<TestID>_EQ1901/).
#   TD : CO2 trend run (history CO2 over the whole forcing period, then post years at
#        the final CO2). READS the restart files of the EQ run of the same TestID.
#
# Usage:   ./Script/runGlobalBlocks.x EQ [TestID]      # 1st: spin-up
#          ./Script/runGlobalBlocks.x TD [TestID]      # 2nd: CO2 trend, after EQ finished
# Options (environment variables):
#          DRYRUN=1     check the settings and show the run lines of the namelist; do not
#                       compile, create directories or start the model
#          OVERWRITE=1  allow writing into a run directory that already has outputs
# -----------------------------------------------------------------------------
# Run from the project root, whether this script sits there or in ./Script/
SCRIPTDIR="$(dirname "$(readlink -f "$0")")"
case "$SCRIPTDIR" in
  */Script) ROOTDIR="$SCRIPTDIR/.." ;;
  *)        ROOTDIR="$SCRIPTDIR" ;;
esac
cd "$ROOTDIR" || exit 1
set -euo pipefail

# ------------------------- Run mode and test ID ------------------------------
RunMode="${1:-}"
TestID="${2:-HighFire}"
DRYRUN="${DRYRUN:-0}"
OVERWRITE="${OVERWRITE:-0}"
if [ "$RunMode" != "EQ" ] && [ "$RunMode" != "TD" ]; then
  echo "Usage: $0 EQ|TD [TestID]   (EQ: spin-up, TD: CO2 trend run)" >&2
  exit 1
fi

# ------------------------- Settings shared by both modes ---------------------
fp1='./para_files/parameters_GlobalBlockRun.nml'   # the one parameter file
BaseDir='/media/eweng/HD2/weng/GlobalBiomeETests'
GridRS='1'     # Grid resolution, 1 for grid by grid (1x1), 2 for skipping one for each lon and lat (2x2)
YrStart=1901   # Forcing data start year (yr_start in the namelist)

# Spin-up (EQ) tag; its restart files feed the TD run
EQ_ID='EQ1901'

# ------------------------- Settings of each run mode -------------------------
# YrEnd: forcing end year; RunYears: model_run_years; CO2Yr0/CO2Yr1: CO2 history years;
# PostYrs: years after the CO2 history (a multiple of the forcing years)
case "$RunMode" in
  EQ)
    CO2ID="$EQ_ID"
    YrEnd=1930;   RunYears=900     # 30-yr forcing cycle, 900 years of spin-up
    CO2Yr0=1901;  CO2Yr1=1901      # CO2 fixed at the 1901 level
    PostYrs=0
    RestartWrite='.True.';  RestartRead='.False.'
    ;;
  TD)
    CO2ID='TD2025'
    YrEnd=2025;   RunYears=125     # forcing 1901-2025, CO2 trend over the whole period
    CO2Yr0=1901;  CO2Yr1=2025
    PostYrs=500                    # CO2 held at CO2Yr1; multiple of 125 keeps CO2 and climate years aligned
    RestartWrite='.False.'; RestartRead='.True.'
    ;;
esac

runTag="${TestID}_${CO2ID}"
HOMEDIR="${BaseDir}/${runTag}"
RunDIR="${HOMEDIR}/Run_${runTag}"
RestartDIR="${HOMEDIR}/Restart_${runTag}"
ResultsDIR="${RunDIR}/Yearly"

# Restart directory that the model reads: the spin-up's restart files for TD
if [ "$RestartRead" = '.True.' ]; then
  RestartReadDIR="${BaseDir}/${TestID}_${EQ_ID}/Restart_${TestID}_${EQ_ID}"
else
  RestartReadDIR="$RestartDIR"   # not used (do_restart_read = .False.)
fi

# ------------------------- Grid blocks ---------------------------------------
#! Total grids are 56395 when Lat 61~320 and Lon 1~720 at 0.5x0.5 grid
START_VAL=1
MAXGRID=57134
MAXJOBS=12       # number of blocks AND max concurrent jobs (here they match)

N=$(( MAXGRID - START_VAL + 1 ))
INCREMENT=$(( (N + MAXJOBS - 1) / MAXJOBS ))   # ceil(N/MAXJOBS)

Grid1=()
Grid2=()
for ((b=0; b<MAXJOBS; b++)); do
  g1=$(( START_VAL + b*INCREMENT ))
  if (( g1 > MAXGRID )); then
    break
  fi
  g2=$(( g1 + INCREMENT - 1 ))
  if (( g2 > MAXGRID )); then
    g2=$MAXGRID
  fi
  Grid1+=("$g1")
  Grid2+=("$g2")
done

# ------------------------- Checks --------------------------------------------
fail () { echo "ERROR: $*" >&2; exit 1; }

[ -f "$fp1" ] || fail "Parameter file $fp1 does not exist"

DATA_YRS=$(( YrEnd - YrStart + 1 ))
echo "Run mode: $RunMode | tag: $runTag | forcing ${YrStart}-${YrEnd} (${DATA_YRS} yr)"
echo "Model years: ${RunYears} + ${PostYrs} post | CO2 history ${CO2Yr0}-${CO2Yr1}"

# The model runs whole forcing cycles. For a CO2 trend run, the CO2 history must cover the
# whole model_run_years, and the post years must be whole cycles, otherwise the model adds
# spin-up years and the CO2 years no longer match the climate years.
if [ "$CO2Yr1" -gt "$CO2Yr0" ]; then
  [ "$RunYears" -eq $(( CO2Yr1 - CO2Yr0 + 1 )) ] || \
    fail "RunYears ($RunYears) must equal the CO2 history length ($(( CO2Yr1 - CO2Yr0 + 1 )))"
  [ $(( RunYears % DATA_YRS )) -eq 0 ] || \
    fail "RunYears ($RunYears) must be a multiple of the forcing years ($DATA_YRS)"
  [ $(( PostYrs % DATA_YRS )) -eq 0 ] || \
    fail "PostYrs ($PostYrs) must be a multiple of the forcing years ($DATA_YRS)"
fi

# TD reads the restart files of the spin-up: all grids must be there
if [ "$RestartRead" = '.True.' ]; then
  [ -d "$RestartReadDIR" ] || fail "Spin-up restart directory $RestartReadDIR does not exist. Run '$0 EQ $TestID' first."
  nrst=$(find "$RestartReadDIR" -maxdepth 1 -name 'BiomeE_restart_*.bin' | wc -l)
  [ "$nrst" -ge "$N" ] || fail "Only $nrst restart files in $RestartReadDIR, $N grids needed. Has the spin-up finished?"
  echo "Restart files found: $nrst in $RestartReadDIR"
fi

# Do not overwrite earlier outputs or restart files by accident
if [ "$OVERWRITE" != "1" ] && [ "$DRYRUN" != "1" ]; then
  for d in "$ResultsDIR" "$RestartDIR"; do
    if [ -d "$d" ] && [ -n "$(ls -A "$d" 2>/dev/null)" ]; then
      fail "$d already has files. Set OVERWRITE=1 to write into it, or change TestID."
    fi
  done
fi

# ------------------------- sed substitutions for the namelist ----------------
# The directory substitutions come first (and DirRestartRead before DirRestart, which is part
# of it), because "RestartRead" is also part of the word DirRestartRead
make_nml () { # $1 first grid, $2 last grid; reads $fp1, writes to stdout
  sed -e "s#DirResults#$ResultsDIR#g" \
      -e "s#DirRestartRead#$RestartReadDIR#g" \
      -e "s#DirRestart#$RestartDIR#g" \
      -e "s/StartGrid/$1/g" \
      -e "s/EndGrid/$2/g" \
      -e "s/ResGrid/$GridRS/g" \
      -e "s/TestPrefix/$TestID/g" \
      -e "s/YrEnd/$YrEnd/g" \
      -e "s/RunYears/$RunYears/g" \
      -e "s/CO2Yr0/$CO2Yr0/g" \
      -e "s/CO2Yr1/$CO2Yr1/g" \
      -e "s/PostYrs/$PostYrs/g" \
      -e "s/RestartWrite/$RestartWrite/g" \
      -e "s/RestartRead/$RestartRead/g" \
      "$fp1"
}

if [ "$DRYRUN" = "1" ]; then
  echo "---- DRYRUN: run settings in the namelist of block 0 (${Grid1[0]}-${Grid2[0]}) ----"
  make_nml "${Grid1[0]}" "${Grid2[0]}" | grep -E "^(yr_end|grid_No|StepLatLon|output_path|runID|model_run_years|CO2_yr|post_yrs|do_restart|restart_)"
  # Any placeholder left?
  if make_nml "${Grid1[0]}" "${Grid2[0]}" | grep -nE "StartGrid|EndGrid|ResGrid|TestPrefix|YrEnd|RunYears|CO2Yr[01]|PostYrs|RestartWrite|RestartRead|DirRes"; then
    fail "placeholders left in the namelist"
  fi
  echo "No placeholders left. Blocks: ${#Grid1[@]} | Grid1: ${Grid1[*]}"
  exit 0
fi

# ------------------------- Compile the model ---------------------------------
FSRCS="src/datatypes.F90 \
       src/model_utils.F90 \
       src/restart_mod.F90 \
       src/io_mod.F90 \
       src/netcdf_io.F90 \
       src/soil.F90 \
       src/vegetation.F90 \
       src/BiomeE.F90 \
       src/main.F90"

CPPFLAGS=''
CPPFLAGS+=' -DGlobalRun'
CPPFLAGS+=' -DDO_Climate_VEG'
CPPFLAGS+=' -DUse_GridCellData'
CPPFLAGS+=' -DUse_6hourlyData'
#CPPFLAGS+=' -DZippedNCfiles'
#CPPFLAGS+=' -DHydro_test'
#CPPFLAGS+=' -DSingleTreeTest'
CPPFLAGS+=' -DHistCO2'

NETCDFFLAG='-I/usr/local/include -L/usr/local/lib -lnetcdff'

# A running model blocks re-linking ess_global ("Text file busy")
if pgrep -f '^b[0-9]+_[0-9]+' > /dev/null; then
  fail "Model blocks are still running. Wait for them to finish before starting the next run."
fi

echo $FSRCS
echo $CPPFLAGS
echo $NETCDFFLAG
gfortran $FSRCS $CPPFLAGS -o ess_global $NETCDFFLAG || { echo "Compile failed"; exit 1; }
[ -x "./ess_global" ] || fail "ess_global was not created or is not executable."
rm -f *.mod

# ------------------------- Output directories --------------------------------
for d in "$RunDIR" "$ResultsDIR" "$RestartDIR"; do
  mkdir -p "$d" || fail "Cannot create directory $d"
  echo "Directory $d is ready."
done

# ------------------------- Generate namelists and launch blocks --------------
echo "Total grids: $N  MAXJOBS: $MAXJOBS  INCREMENT: $INCREMENT  Blocks: ${#Grid1[@]}"
pids=()
for iB in "${!Grid2[@]}"; do
  runID='Block'$iB
  nmlID='Block'${Grid2[$iB]}
  fp2=$RunDIR'/parameters_'$nmlID'.nml'

  if [ "${Grid1[$iB]}" -le "${Grid2[$iB]}" ]; then
    echo "Block ${Grid1[$iB]}-${Grid2[$iB]}: nml $fp2"
    make_nml "${Grid1[$iB]}" "${Grid2[$iB]}" > "$fp2"

    # Process name b<block>_<first grid>, shown by ps (keep under 15 chars)
    PROCNAME="b${iB}_${Grid1[$iB]}"
    nohup bash -c "exec -a '${PROCNAME}' ./ess_global '${fp2}'" \
      > "${RunDIR}/${runTag}_${runID}.out" 2>&1 &
    pids+=($!)
    echo "Launched PID $! as $PROCNAME"
    sleep 2
  fi
done

echo "All blocks submitted: $RunMode run $runTag (MAXJOBS=${MAXJOBS})."
# all blocks, with PID, CPU, memory, elapsed time
ps -eo pid,etime,pcpu,pmem,comm,args | grep -E ' b[0-9]+_[0-9]+' | grep -v grep
# count of running blocks
pgrep -fc '^b[0-9]+_[0-9]+'
