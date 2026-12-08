#!/bin/bash
# ============================================================
# RUTHLESS PRODUCTION SCRIPT - Turn #547
# ============================================================

JOB_ID=$1
if [ -z "$JOB_ID" ]; then
    echo "LOUD ERROR: No Job ID provided!"
    exit 1
fi

echo "Starting Toy Job ${JOB_ID} on $(hostname)"

# 1. SETUP ENVIRONMENT
# Ensure we have ROOT 6.x from a stable LCG release
source /cvmfs/sft.cern.ch/lcg/views/LCG_105/x86_64-el9-gcc11-opt/setup.sh

# 2. DEFINE PATHS
#MACRO_NAME="proSTEGv2_poison.C"
MACRO_NAME="proSTEGv2_mass_only.C"
OUTFILE="ToyResult_Job${JOB_ID}.root"
# Use XRootD path for stability
#EOS_PATH="/eos/user/d/dyadav/Lambda_C_2025/Efficiency/Condor_Job/Toy_model/toy_4_6GeV"
EOS_PATH="/eos/user/d/dyadav/Lambda_C_2025/Efficiency/Condor_Job/Toy_model/toy_4_6GeV_mass"


# 3. EXECUTE ROOT
echo ">>> Executing ROOT Macro for Job ${JOB_ID}..."
# Using '+' for compilation. Using '-q -b -l' for batch execution.
root -l -b -q "${MACRO_NAME}+(\"${OUTFILE}\", ${JOB_ID})"

# 4. ERROR CHECKING
if [ ! -f "$OUTFILE" ]; then
    echo "LOUD ERROR: ROOT failed to produce $OUTFILE"
    ls -l
    exit 1
fi

# 5. TRANSFER DATA (The Nashville-Standard)
echo ">>> Transferring $OUTFILE to EOS via xrdcp..."
xrdcp -f "$OUTFILE" "${EOS_PATH}/${OUTFILE}"

if [ $? -eq 0 ]; then
    echo ">>> Transfer Successful. Cleaning up local directory..."
    rm "$OUTFILE"
    # Clean up compilation artifacts so they don't clog the node
    rm -f "${MACRO_NAME%.*}_C.so" "${MACRO_NAME%.*}_C.d" "${MACRO_NAME%.*}_C_ACLiC_dict_rdict.pcm"
else
    echo "LOUD ERROR: xrdcp failed for Job ${JOB_ID}!"
    exit 1
fi

echo "JOB ${JOB_ID} COMPLETE."