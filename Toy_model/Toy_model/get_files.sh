#!/bin/bash

# 1. Define the source directory and the output text file
SOURCE_DIR="/eos/user/d/dyadav/Lambda_C_2025/Efficiency/Condor_Job/Toy_model/toy_4_6GeV"
OUTPUT_FILE="root_files_list.txt"

# 2. Check if the directory exists/is mounted
if [ ! -d "$SOURCE_DIR" ]; then
    echo "Error: Directory $SOURCE_DIR does not exist or is not mounted."
    exit 1
fi

# 3. Find all .root files and save their full paths to the text file
# Using 'find' is safer than 'ls' if there are thousands of files
find "$SOURCE_DIR" -maxdepth 1 -type f -name "*.root" > "$OUTPUT_FILE"

# 4. Print summary
COUNT=$(wc -l < "$OUTPUT_FILE")
echo "Done! Found $COUNT .root files."
echo "The list has been saved to: $OUTPUT_FILE"
