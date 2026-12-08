#!/bin/bash

rm -rf *.C~
rm -rf *.h~
rm -rf *.sh~
rm -rf *.txt~

#job flavour (espresso=20min, microcentury=1h, longlunch=2h, workday=8h, tomorrow=1d, testmatch=3d, nextweek=1w)
# Arguments: 1 --> Test run, 2 --> input txt file, 3-->Specific directory name, 4--> job flavour, 5--> number of cpus(cores),  6--> path to save root files, 7-->Sub directory

#root -l -b -q "file_write_copy_MAOD.C(false, \"HIMB_DATA_Combined.txt\", \"$1\", \"workday\", 1, \"/eos/user/d/dyadav/Lc_2023/Flow/Output\", \"$2\")"
#root -l -b -q "file_write_copy_MAOD.C(false, \"HIMB_DATA_Combined.txt\", \"$1\", \"workday\", 1, \"/eos/user/d/dyadav/Lc_2023/Flow/Output\", \"$2\")"
#root -l -b -q "file_write_copy_MAOD.C(false, \"MC_Combined.txt\", \"$1\", \"workday\", 1, \"/eos/user/d/dyadav/Lc_2023/Flow/Output\", \"$2\")"
root -l -b -q "file_write_copy_MAOD.C(false, \"Lc_2023_prompt_cent30to50.txt\", \"$1\", \"workday\", 1, \"/eos/user/d/dyadav/Lc_2023/Flow/Output\", \"$2\")"
#root -l -b -q "file_write_copy_MAOD.C(false, \"HIMB_DATA_Combined_hundred_per.txt\", \"$1\", \"workday\", 1, \"/eos/user/d/dyadav/Lc_2023/Flow/Output\", \"$2\")"
#root -l -b -q "file_write_copy_MAOD.C(false, \"/afs/cern.ch/user/d/dyadav/LcAna_2023/Flow/text/HIMB_DATA_Part_8.txt\", \"$1\", \"workday\", 1, \"/eos/user/d/dyadav/Lc_2023/Flow/Output\", \"$2\")" 

condor_submit Submission_Files/$1/$2/Submission_$1_$2.sub
