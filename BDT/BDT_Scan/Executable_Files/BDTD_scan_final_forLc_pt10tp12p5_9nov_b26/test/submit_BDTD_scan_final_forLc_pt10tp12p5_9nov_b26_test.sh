#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDTD_scan_final_forLc_pt10tp12p5_9nov_b26/test/compile_BDTD_scan_final_forLc_pt10tp12p5_9nov_b26_test.out "$1" "$2" "$3"

