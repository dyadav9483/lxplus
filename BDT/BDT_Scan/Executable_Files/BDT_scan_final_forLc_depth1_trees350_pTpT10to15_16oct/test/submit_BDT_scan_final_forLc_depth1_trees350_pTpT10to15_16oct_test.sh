#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_scan_final_forLc_depth1_trees350_pTpT10to15_16oct/test/compile_BDT_scan_final_forLc_depth1_trees350_pTpT10to15_16oct_test.out "$1" "$2" "$3"

