#!/bin/sh
# Run from the project root, whether this script sits there or in ./Script/
SCRIPTDIR="$(dirname "$(readlink -f "$0")")"
case "$SCRIPTDIR" in
  */Script) ROOTDIR="$SCRIPTDIR/.." ;;
  *)        ROOTDIR="$SCRIPTDIR" ;;
esac
cd "$ROOTDIR" || exit 1
FSRCS="src/datatypes.F90 \
       src/model_utils.F90 \
       src/io_mod.F90 \
       src/restart_mod.F90 \
       src/soil.F90 \
       src/vegetation.F90 \
       src/animal.F90 \
       src/BiomeE.F90 \
       src/main.F90"

CPPFLAGS=''
#CPPFLAGS+='-DHydro_test'
#CPPFLAGS+=' -DFixedFireRisk'
#CPPFLAGS+=' -DDO_ANIMAL'
#CPPFLAGS+=' -DSingleTreeTest'
#CPPFLAGS+=' -DHistCO2'

echo $FSRCS

#gfortran $FSRCS -o ess -I/opt/local/include -L/opt/local/lib -lnetcdff
#gfortran $FSRCS -o ess -I/Users/eweng/MACPORTS/gcc49-python3/include -L/Users/eweng/MACPORTS/gcc49-python3/lib -lnetcdff
#gfortran src/datatypes.F90 src/io_mod.F90 src/soil.F90 src/vegetation.F90 src/BiomeE.F90 src/main.F90 -DHydro_test -o ess

gfortran $FSRCS $CPPFLAGS -cpp -o ess

# namelist file (Parameter and model setting file)
#fparameter='./para_files/parameters_BCI_EG_DC.nml'
#fparameter='./para_files/parameters_BCItest.nml'
#fparameter='./para_files/parameters_ORNL_animal_test.nml'
fparameter='./para_files/parameters_Konza_test.nml'

echo $fparameter

# Write to the file that will be read by the model
#cat $fparameter > ./para_files/input.nml

# Run model
./ess $fparameter

#rm ./para_files/input.nml
rm ess
rm *.mod

# all blocks, with PID, CPU, memory, elapsed time
ps -eo pid,etime,pcpu,pmem,comm,args | grep -E ' b[0-9]+_[0-9]+' | grep -v grep

# count of running blocks
pgrep -fc '^b[0-9]+_[0-9]+'
