#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_scan_final_forLc_pt10to12p5_1depth_600tree_b21_14oct/test/compile_BDT_scan_final_forLc_pt10to12p5_1depth_600tree_b21_14oct_test.out "$1" "$2" "$3"

