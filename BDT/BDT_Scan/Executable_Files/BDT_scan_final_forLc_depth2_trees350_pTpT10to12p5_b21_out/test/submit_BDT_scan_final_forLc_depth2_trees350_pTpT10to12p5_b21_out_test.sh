#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_scan_final_forLc_depth2_trees350_pTpT10to12p5_b21_out/test/compile_BDT_scan_final_forLc_depth2_trees350_pTpT10to12p5_b21_out_test.out "$1" "$2" "$3"

