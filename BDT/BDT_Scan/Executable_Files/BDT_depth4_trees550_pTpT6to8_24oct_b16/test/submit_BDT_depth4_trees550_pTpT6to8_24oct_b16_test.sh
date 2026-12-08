#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/BDT/BDT_Scan/
echo "Submit skim jobs at "
echo PWD: $PWD

./Compiler_Files/BDT_depth4_trees550_pTpT6to8_24oct_b16/test/compile_BDT_depth4_trees550_pTpT6to8_24oct_b16_test.out "$1" "$2" "$3"

