#!/bin/bash

rm -rf *.C~
rm -rf *.h~
rm -rf *.sh~
rm -rf *.txt~

root -l -b -q "file_write_copy_MAOD.C(false, \"MC_ptthat0_5.txt\", \"$1\", \"workday\", 1, \"/eos/user/d/dyadav/Lc_2023/CMSSW/MC/MC_signal/Output\", \"$2\")"

condor_submit Submission_Files/$1/$2/Submission_$1_$2.sub
