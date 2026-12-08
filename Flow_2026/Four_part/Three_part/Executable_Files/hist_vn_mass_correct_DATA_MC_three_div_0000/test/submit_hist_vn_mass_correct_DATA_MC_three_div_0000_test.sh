#!/bin/bash

cd /afs/cern.ch/user/d/dyadav/LcAna_2023/Flow_2026/Four_part/Three_part
echo "Submit skim jobs at "
echo "PWD: $PWD"
echo "Arguments: $1 $2 $3"

./Compiler_Files/hist_vn_mass_correct_DATA_MC_three_div_0000/test/compile_hist_vn_mass_correct_DATA_MC_three_div_0000_test.out "$1" "$2" "$3"

