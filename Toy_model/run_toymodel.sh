#!/bin/bash
# run_toymodel.sh

# 1. Handle Job ID
JOB_ID=$1
if [ -z "$JOB_ID" ]; then
    echo "Error: No Job ID provided!"
    exit 1
fi

echo "Starting Toy Job ${JOB_ID} on $(hostname)"

# 2. Setup CMS Environment (MANDATORY for Condor)
export SCRAM_ARCH=el9_amd64_gcc11
source /cvmfs/cms.cern.ch/cmsset_default.sh
# If you are using a specific CMSSW version, cd into it and run 'cmsenv' here.

# 3. Setup Variables
MACRO_NAME="proSTEGv2_tree.C"
OUTFILE="ToyResult_Job${JOB_ID}.root"
BASE_DIR="/eos/user/d/dyadav/Lambda_C_2025/Efficiency/Condor_Job/Toy_model/toy_4_6GeV"

# 4. Execute ROOT (COMPILE MODE for speed)
# RUTHLESS FIX: Pass $OUTFILE (the full name), not just $1 (the number)
# The '+' triggers ACLiC compilation which is necessary for 10,000 events.
root -l -b -q "${MACRO_NAME}+(\"${OUTFILE}\")"

# 5. Move result to EOS
# Ensure directory exists
mkdir -p ${BASE_DIR}

if [ -f "$OUTFILE" ]; then
    echo "Success: $OUTFILE created. Moving to EOS..."
    mv "${OUTFILE}" "${BASE_DIR}/"
    echo "Move complete."
else
    echo "Error: ROOT did not produce ${OUTFILE}"
    # List files to debug what ROOT actually named it
    ls -p
    exit 1
fi
