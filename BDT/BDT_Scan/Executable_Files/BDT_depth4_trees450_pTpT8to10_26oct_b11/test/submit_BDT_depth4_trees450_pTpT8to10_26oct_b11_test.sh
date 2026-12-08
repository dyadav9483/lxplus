#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_depth4_trees450_pTpT8to10_26oct_b11/test/compile_BDT_depth4_trees450_pTpT8to10_26oct_b11_test.out "$1" "$2" "$3"

