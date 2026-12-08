#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_depth4_trees550_pTpT8to10_allcut_25Oct_b26/test/compile_BDT_depth4_trees550_pTpT8to10_allcut_25Oct_b26_test.out "$1" "$2" "$3"

