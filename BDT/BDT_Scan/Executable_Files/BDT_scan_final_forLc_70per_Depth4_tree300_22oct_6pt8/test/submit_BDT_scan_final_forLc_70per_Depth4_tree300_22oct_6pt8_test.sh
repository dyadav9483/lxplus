#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_scan_final_forLc_70per_Depth4_tree300_22oct_6pt8/test/compile_BDT_scan_final_forLc_70per_Depth4_tree300_22oct_6pt8_test.out "$1" "$2" "$3"

