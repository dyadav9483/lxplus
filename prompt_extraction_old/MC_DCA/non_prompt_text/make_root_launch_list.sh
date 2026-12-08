#!/bin/bash

# XRootD host
XROOTD_HOST="xrootd-vanderbilt.sites.opensciencegrid.org"

# Directories to scan (all 3)
DIRS=(
    "/store/user/dyadav/Non-Prompt_Lambda_c/non_prompt/pthat0/Lc_2023_private_cent30to50_non_prompt_pthat10_ptgreat4_31Oct_1M_V_1core"
    #"/store/user/dyadav/Prompt_Lambda_c/prompt/pthat0/Lc_2023_private_cent30to50_prompt_pthat0_ptgreat4_9SeP_5M_V_1core"
    #"/store/user/dyadav/Prompt_Lambda_c/prompt/pthat0/Lc_2023_private_cent30to50_prompt_pthat5_ptgreat10_9SeP_1M_V_1core"
)

# Output file
OUTPUT_FILE="launch_commands.txt"

# Clear the output file before writing
> "$OUTPUT_FILE"

# Loop through each directory and collect root file paths
for DIR in "${DIRS[@]}"; do
    echo "🔍 Searching: $DIR"
    xrdfs $XROOTD_HOST ls -R "$DIR" | grep '\.root$' | while read -r filepath; do
        echo "root://$XROOTD_HOST//$filepath" >> "$OUTPUT_FILE"
    done
done

echo "✅ Done. All launch commands saved in: $OUTPUT_FILE"
echo "📁 Total ROOT files found: $(wc -l < "$OUTPUT_FILE")"
