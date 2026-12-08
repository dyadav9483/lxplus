#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_scan_final_forLc_depth1_trees550_pTpT10to12p5_b11_15oct_out/test/compile_BDT_scan_final_forLc_depth1_trees550_pTpT10to12p5_b11_15oct_out_test.out "$1" "$2" "$3"

