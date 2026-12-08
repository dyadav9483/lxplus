#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_scan_final_forLc_depth1_trees450_pTpT10to15_17oct_b23/test/compile_BDT_scan_final_forLc_depth1_trees450_pTpT10to15_17oct_b23_test.out "$1" "$2" "$3"

