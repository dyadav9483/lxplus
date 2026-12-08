#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_depth4_trees350_pTpT6to8_23oct/test/compile_BDT_depth4_trees350_pTpT6to8_23oct_test.out "$1" "$2" "$3"

