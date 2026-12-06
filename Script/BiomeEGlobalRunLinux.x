#!/bin/bash
# Run from the project root, whether this script sits there or in ./Script/
SCRIPTDIR="$(dirname "$(readlink -f "$0")")"
case "$SCRIPTDIR" in
  */Script) ROOTDIR="$SCRIPTDIR/.." ;;
  *)        ROOTDIR="$SCRIPTDIR" ;;
esac
cd "$ROOTDIR" || exit 1
FSRCS="datatypes.F90 \
       model_utils.F90 \
       io_mod.F90 \
       netcdf_io.F90 \
       soil.F90 \
       vegetation.F90 \
       BiomeE.F90 \
       main.F90"

CPPFLAGS=''
CPPFLAGS+=' -DGlobalRun'
CPPFLAGS+=' -DDO_Climate_VEG'
CPPFLAGS+=' -DUse_GridCellData'
#CPPFLAGS+=' -DHydro_test'
#CPPFLAGS+=' -DSingleTreeTest'
#CPPFLAGS+=' -DScreenOutput'
#CPPFLAGS+=' -DZippedNCfiles'

echo $FSRCS
echo $CPPFLAGS

#gfortran $FSRCS -o ess -I/opt/local/include -L/opt/local/lib -lnetcdff
#gfortran $FSRCS -o ess -I/Users/eweng/MACPORTS/gcc49-python3/include -L/Users/eweng/MACPORTS/gcc49-python3/lib -lnetcdff
#gfortran src/datatypes.F90 src/io_mod.F90 src/soil.F90 src/vegetation.F90 src/BiomeE.F90 src/main.F90 -DHydro_test -o ess
#gfortran -fopenmp $FSRCS $CPPFLAGS -o ess_global -I/usr/local/include -L/usr/local/lib -lnetcdff
COMPILE='gfortran $FSRCS $CPPFLAGS -o ess0 -I/usr/local/include -L/usr/local/lib -lnetcdff'
echo $COMPILE
cd src
#gfortran $FSRCS $CPPFLAGS -o ess0 -I/usr/local/include -L/usr/local/lib -lnetcdff
eval $COMPILE

rm *.mod
mv ess0 ../

# namelist file (Parameter and model setting file)
cd ../
fparameter='./para_files/parameters_Global_test.nml'

echo $fparameter

# Write to the file that will be read by the model
#cat $fparameter > ./para_files/input.nml

# Run model
#./ess0 $fparameter

#rm ess0
#rm ./para_files/input.nml

