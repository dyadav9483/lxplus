#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_scan_final_forLc_30pt40_8nov_b26/test/compile_BDT_scan_final_forLc_30pt40_8nov_b26_test.out "$1" "$2" "$3"

