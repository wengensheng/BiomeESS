#!/bin/bash
# Run from the project root, whether this script sits there or in ./Script/
SCRIPTDIR="$(dirname "$(readlink -f "$0")")"
case "$SCRIPTDIR" in
  */Script) ROOTDIR="$SCRIPTDIR/.." ;;
  *)        ROOTDIR="$SCRIPTDIR" ;;
esac
cd "$ROOTDIR" || exit 1

FSRCS="src/datatypes.F90 \
       src/io_mod.F90 \
       src/soil.F90 \
       src/vegetation.F90 \
       src/BiomeE.F90 \
       src/main.F90"
CPPFLAGS=''
#CPPFLAGS+=' -DScreenOutput'
#CPPFLAGS+=' -DFixedFireRisk'
#CPPFLAGS+=" -DHydro_test"

#gfortran $FSRCS -o ess -I/opt/local/include -L/opt/local/lib -lnetcdff
#gfortran $FSRCS -o ess -I/Users/eweng/MACPORTS/gcc49-python3/include -L/Users/eweng/MACPORTS/gcc49-python3/lib -lnetcdff
#gfortran src/datatypes.F90 src/io_mod.F90 src/soil.F90 src/vegetation.F90 src/BiomeE.F90 src/main.F90 -DHydro_test -o ess
echo 'gfortran' $FSRCS $CPPFLAGS '-o ess'
gfortran $FSRCS $CPPFLAGS -o ess

# Model run setting
OutDir='/media/eweng/HD2/weng/NfixationRuns/'
runTag='FacuR0NFLeafRLCNW' #'EGNF' #'FcuNfix.2' # 'BaseC0Nfix9' # 'BaseFcuNfix' # 'FcuNfxLN1.2' # 'NfxLN1.5'

# Directory for the simulation results
DIRECTORY=$OutDir$runTag

# Check if the directory exists. If not, create it.
if [ ! -d "$DIRECTORY" ]; then
    echo "Directory $DIRECTORY does not exist. Creating it now..."
    mkdir -p "$DIRECTORY"
    if [ $? -eq 0 ]; then
        echo "Directory $DIRECTORY created successfully."
    else
        echo "Failed to create directory $DIRECTORY."
        exit 1 # Exit with an error code if creation fails
    fi
else
    echo "Directory $DIRECTORY already exists."
fi
fp1='./para_files/parameters_BCI_N-fixer.nml'
echo $fp1

## Check if this group runs are finished
PROCESS_NAME="ess"
## While the process name is found in the process list
while pgrep -x "$PROCESS_NAME" > /dev/null; do
    echo 'Jobs ess are running...'
    sleep 30  # Wait 30 seconds before checking again
done

#for iK0 in 0.02 .05 .10 .15 .20 .25; do
#for iNdep in 0.0 0.2 0.4 0.6 0.8 1.0 1.2 1.4 1.6 1.8 2.0 2.2 2.4 2.6 2.8 3.0; do
# 0.0 0.4 0.8 1.2 1.6 2.0 2.4 2.8 3.2 3.6 4.0 4.4 4.8 5.2 5.6 6.0
# iR0 in .020 .025 .030 .035 .040 .045 .050 # Nitrogne fixation
#for iFacu in .0 .2 1.0; do
#for iR0 in .025 .030 .035; do
#for iLMA in .04 .05 .06; do
#for iRL in 1.2 1.5 1.8; do
#for iMu in .020 .025 .030; do
#for iLAI in 3.6 3.8 4.0; do
#for iDen in 300 350 400; do
#for iCNW in 300 350; do

#for iFacu in .0 .2; do
for iFacu in 1.; do
for iR0 in .030 .025 .035; do
for iLMA in .05 .06 .04; do
for iLAI in 4.0 3.8 3.6; do
for iRL in 1.5 1.2 1.8; do
for iMu in .030; do
for iDen in 400; do
for iCNW in 350 400; do
for iNdep in 0.0 0.2 0.4 0.6 0.8 1.0 1.2 1.4 1.6 1.8 2.0 2.2 2.4 2.6 2.8; do
   expID='BCI_'$runTag'_Fc'$iFacu'R0NF'$iR0'LMA'$iLMA'LAI'$iLAI'RL'$iRL'Mu'$iMu'WD'$iDen'CNW'$iCNW'Ndp'$iNdep
   echo $expID
   fp2=$DIRECTORY'/parameters_'$expID'.nml'

       #-e "s/K0SOC5/$iK0/g" \
   sed -e "s#TargetDir#$DIRECTORY#g" \
       -e "s/fexC/$iFacu/g" \
       -e "s/NfixR/$iR0/g" \
       -e "s/LMAt/$iLMA/g" \
       -e "s/ARL/$iRL/g" \
       -e "s/mort0/$iMu/g" \
       -e "s/maxL/$iLAI/g" \
       -e "s/denW/$iDen/g" \
       -e "s/CNr/$iCNW/g" \
       -e "s/Ndeposition/$iNdep/g" \
       -e "s/BCI_NfixTests/$expID/g" \
       $fp1 > $fp2

   cat $fp2 > ./para_files/input.nml
   #./ess
   nohup ./ess > $expID'.out' 2>&1 &
   echo $expID ' submitted'
   sleep 5 # seconds
   rm ./para_files/input.nml
done
done

## Check if this group runs are finished
PROCESS_NAME="ess"
## While the process name is found in the process list
jobStr='BCI_'$runTag'_Fc'$iFacu'R0NF'$iR0'LMA'$iLMA'RL'$iRL'Mu'$iMu'LAI'$iLAI'WD'$iDen
while pgrep -x "$PROCESS_NAME" > /dev/null; do
    echo 'Jobs '$jobStr ' are running...'
    sleep 30  # Wait 30 seconds before checking again
done
echo echo 'Jobs '$jobStr ' finished'

jobStr='BCI_'$runTag'_Fc'$iFacu'R0NF'$iR0'LMA'$iLMA'LAI'$iLAI'RL'$iRL'*.out'
rm $jobStr
## End of checking

done
done
done
done
done
done
done

#Clean up compiled files
rm ess
rm esdvm.mod
rm datatypes.mod
rm io_mod.mod
rm soil_mod.mod
rm biomee_mod.mod
