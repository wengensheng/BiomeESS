#!/bin/bash
# Run from the project root, whether this script sits there or in ./Script/
SCRIPTDIR="$(dirname "$(readlink -f "$0")")"
case "$SCRIPTDIR" in
  */Script) ROOTDIR="$SCRIPTDIR/.." ;;
  *)        ROOTDIR="$SCRIPTDIR" ;;
esac
cd "$ROOTDIR" || exit 1

# Tag a block ID to the model run
G2='Grid2'
nmlID='Block'$G2
echo "Model run: " $nmlID

# Run model
./ess_global
