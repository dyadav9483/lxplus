#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDTF_scan_final_forLc_6pt8_0p6BDT_7nov_b11/test/compile_BDTF_scan_final_forLc_6pt8_0p6BDT_7nov_b11_test.out "$1" "$2" "$3"

