#!/bin/bash
# Run from the project root, whether this script sits there or in ./Script/
SCRIPTDIR="$(dirname "$(readlink -f "$0")")"
case "$SCRIPTDIR" in
  */Script) ROOTDIR="$SCRIPTDIR/.." ;;
  *)        ROOTDIR="$SCRIPTDIR" ;;
esac
cd "$ROOTDIR" || exit 1
set -euo pipefail
# -----------------------------------------------------------------------------
# --------- Compile the model --------------------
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
#CPPFLAGS+=' -DScreenOutput'
CPPFLAGS+=' -DZip_outputs'
CPPFLAGS+=' -DHistCO2'

NETCDFFLAG='-I/usr/local/include -L/usr/local/lib -lnetcdff'

echo $FSRCS
echo $CPPFLAGS
echo $NETCDFFLAG

gfortran $FSRCS $CPPFLAGS -o ess_global $NETCDFFLAG || { echo "Compile failed"; exit 1; }

# Ensure executable built
if [ ! -x "./ess_global" ]; then
  echo "ERROR: ess_global was not created or is not executable." >&2
  exit 1
fi
rm -f *.mod

# ----------------- Test settings ---------------------------
TestID='HighFire'
CO2ID='TD2025' # 'EQ1901'
runTag=$TestID'_'$CO2ID #'N2gCO2_2025' #'N3gWmu0Low' #'BaseN2gThnG' #'GrassThn'
#fp1='./para_files/parameters_GlobalBlockEQ.nml'
fp1='./para_files/parameters_GlobalBlockCO2Trend.nml'
GridRS='1' # Grid resolution, 1 for grid by grid (1x1), 2 for skipping one for each lon and lat (2x2)

echo "Test ID: " $TestID
echo "Para file: " $fp1

# ----------------- Setup output directory path ------------
HOMEDIR="/media/eweng/HD2/weng/GlobalBiomeETests/"$runTag
RunDIR=$HOMEDIR"/Run_"$runTag
RestartDIR=$HOMEDIR"/Restart_"$runTag
ResultsDIR=$HOMEDIR"/Run_"$runTag"/Yearly"

# Check if the $RunDIR exists. If not, create it.
if [ ! -d "$RunDIR" ]; then
    echo "Directory $RunDIR does not exist. Creating it now..."
    mkdir -p "$RunDIR"
    if [ $? -eq 0 ]; then
        echo "Directory $RunDIR created successfully."
    else
        echo "Failed to create directory $RunDIR."
        exit 1 # Exit with an error code if creation fails
    fi
else
    echo "Directory $RunDIR already exists."
fi


# Check if the $ResultsDIR exists. If not, create it.
if [ ! -d "$ResultsDIR" ]; then
    echo "Directory $ResultsDIR does not exist. Creating it now..."
    mkdir -p "$ResultsDIR"
    if [ $? -eq 0 ]; then
        echo "Directory $ResultsDIR created successfully."
    else
        echo "Failed to create directory $ResultsDIR."
        exit 1 # Exit with an error code if creation fails
    fi
else
    echo "Directory $ResultsDIR already exists."
fi


# Check if the $RestartDIR exists. If not, create it.
if [ ! -d "$RestartDIR" ]; then
    echo "Directory $RestartDIR does not exist. Creating it now..."
    mkdir -p "$RestartDIR"
    if [ $? -eq 0 ]; then
        echo "Directory $RestartDIR created successfully."
    else
        echo "Failed to create directory $RestartDIR."
        exit 1 # Exit with an error code if creation fails
    fi
else
    echo "Directory $RestartDIR already exists."
fi

# -----------------------------------------------------------------------------
# ----------- Create block arrays using command substitution with 'seq' ------
#! Total grids are 56395 when Lat 61~320 and Lon 1~720 at 0.5x0.5 grid
#Grid1=(1    3001 6001 9001  12001 15001 18001 21001 24001 27001 30001 33001 36001 39001 42001 45001 48001 51001 54001)
#Grid2=(3000 6000 9000 12000 15000 18000 21000 24000 27000 30000 33000 36000 39000 42000 45000 48000 51000 54000 57500)
#Grid1=(1   801  1601 2401 3201 4001 4801 5601 6401 7201 8001 8801 9601  10401 11201 12001 12801 13601)
#Grid2=(800 1600 2400 3200 4000 4800 5600 6400 7200 8000 8800 9600 10400 11200 12000 12800 13600 14400)

# --- user settings ---
START_VAL=1
#MAXGRID=56395
MAXGRID=57134
MAXJOBS=12       # number of blocks AND max concurrent jobs (here they match)

# --- derived settings ---
N=$(( MAXGRID - START_VAL + 1 ))
INCREMENT=$(( (N + MAXJOBS - 1) / MAXJOBS ))   # ceil(N/MAXJOBS)

echo "Total grids: $N  MAXJOBS: $MAXJOBS  INCREMENT: $INCREMENT"

# --- build exactly MAXJOBS blocks (or fewer if N < MAXJOBS) ---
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
echo "Blocks created: ${#Grid1[@]}"

echo "Grid1: ${Grid1[@]}"
echo "Grid2: ${Grid2[@]}"

# Access individual elements
#echo "First element: ${Grid1[0]}"

# -----------------------------------------------------------------------------
# ----------- Generate runscript and parameter files for each block -----------
pids=()
for iB in "${!Grid2[@]}"; do
  runID='Block'$iB
  nmlID='Block'${Grid2[$iB]}
  fp2=$RunDIR'/parameters_'$nmlID'.nml'

  echo "Block ${Grid1[$iB]}-${Grid2[$iB]}"

  if [ "${Grid1[$iB]}" -le "${Grid2[$iB]}" ]; then

    # namelist file (Parameter and model setting file)
    echo "nml file ID: " $nmlID
    sed -e "s/StartGrid/${Grid1[$iB]}/g" \
        -e "s/EndGrid/${Grid2[$iB]}/g" \
        -e "s/ResGrid/$GridRS/g" \
        -e "s/TestPrefix/$TestID/g" \
        -e "s#DirResults#$ResultsDIR#g" \
        -e "s#DirRestart#$RestartDIR#g" \
           $fp1 > $fp2

    # Run the model with newly generated runscript and parameter file
    echo "Run block ${Grid1[$iB]}-${Grid2[$iB]}"

    # run ess_global
    # nohup ./ess_global $fp2 > $runTag'_'$runID'.out' 2>&1 &
    PROCNAME="b${iB}_${Grid1[$iB]}"   # keep under 15 chars
    echo $PROCNAME
    nohup bash -c "exec -a '${PROCNAME}' ./ess_global '${fp2}'" \
      > "${RunDIR}/${runTag}_${runID}.out" 2>&1 &
    pids+=($!)
    echo "Launched PID $! for block $iB"

    sleep 2
  fi

done

echo "All blocks submitted (MAXJOBS=${MAXJOBS})."

# all blocks, with PID, CPU, memory, elapsed time
ps -eo pid,etime,pcpu,pmem,comm,args | grep -E ' b[0-9]+_[0-9]+' | grep -v grep

# count of running blocks
pgrep -fc '^b[0-9]+_[0-9]+'

