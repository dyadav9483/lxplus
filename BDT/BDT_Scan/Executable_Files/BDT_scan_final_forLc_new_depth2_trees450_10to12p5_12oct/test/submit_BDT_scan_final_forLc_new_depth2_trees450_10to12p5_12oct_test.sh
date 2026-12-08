#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_scan_final_forLc_new_depth2_trees450_10to12p5_12oct/test/compile_BDT_scan_final_forLc_new_depth2_trees450_10to12p5_12oct_test.out "$1" "$2" "$3"

