#!/bin/bash

rm -rf *.C~
rm -rf *.h~
rm -rf *.sh~
rm -rf *.txt~

#job flavour (espresso=20min, microcentury=1h, longlunch=2h, workday=8h, tomorrow=1d, testmatch=3d, nextweek=1w)
# Arguments: 1 --> Test run, 2 --> input txt file, 3-->Specific directory name, 4--> job flavour, 5--> number of cpus(cores),  6--> path to save root files, 7-->Sub directory

root -l -b -q "file_write_copy_MAOD.C(true, \"MC_ptthat0_5.txt\", \"$1\", \"workday\", 1, \"/eos/user/d/dyadav/Lc_2023/prompt_extraction/Output\", \"$2\")"
#root -l -b -q "file_write_copy_MAOD.C(true, \"MC_non_prompt_7M.txt\", \"$1\", \"workday\", 1, \"/eos/user/d/dyadav/Lc_2023/prompt_extraction/Output\", \"$2\")"

condor_submit Submission_Files/$1/$2/Submission_$1_$2.sub
