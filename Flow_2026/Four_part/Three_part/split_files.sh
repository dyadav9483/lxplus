#!/bin/bash                                                                                                        

# Define the input file name                                                                                           
INPUT_FILE="MC_ptthat0_5.txt"

# Check if the file exists                                                                                             
if [ ! -f "$INPUT_FILE" ]; then
    echo "Error: $INPUT_FILE not found."
    exit 1
fi

# Get the total number of lines in the file                                                                            
TOTAL_LINES=$(wc -l < "$INPUT_FILE")

# Calculate the number of lines per file for 3 parts
# Using (total + 3 - 1) / 3 logic for ceiling division                                                                 
LINES_PER_FILE=$(( (TOTAL_LINES + 3 - 1) / 3 ))

echo "Total lines: $TOTAL_LINES"
echo "Lines per split file: $LINES_PER_FILE"

# Split the file into 3 parts                                                                                          
# -l: Number of lines per file                                                                                         
# -d: Use numeric suffixes (00, 01, etc.)                                                                              
# --additional-suffix=.txt: add .txt to the end of new files                                                           
# Part_: Prefix for the new files                                                                                      
split -l "$LINES_PER_FILE" -d --additional-suffix=.txt "$INPUT_FILE" "Part_"

echo "Splitting complete. Created Part_00.txt, Part_01.txt, and Part_02.txt."
