#!/bin/bash

BINS=/scratch/bd2866/motif_scan/GreenTF_bins.bed
DAP_ROOT=/scratch/bd2866/motif_scan/gem07_shuffle03
OUT_ROOT=/scratch/bd2866/motif_scan/GreenTF_PWM

mkdir -p $OUT_ROOT

# --------------------------------------------------
# Sort bins once
# --------------------------------------------------
BINS_SORTED=$OUT_ROOT/bins.sorted.bed
sort -k1,1 -k2,2n $BINS > $BINS_SORTED

# --------------------------------------------------
# Find all FIMO files
# --------------------------------------------------
FIMO_LIST=$OUT_ROOT/all_fimo_files.txt
find $DAP_ROOT -name "fimo.bed.sorted" > $FIMO_LIST

echo "Starting processing..."

# --------------------------------------------------
# Loop over each FIMO file directly
# --------------------------------------------------
while read -r FIMO; do

    # Extract DAP_ID from path
    # Assumes structure like: .../DAPID_xxx/.../fimo.bed.sorted
    DAP_ID=$(basename "$(dirname "$FIMO")" | cut -d'_' -f1)

    echo "Processing $DAP_ID"
    echo "Using FIMO: $FIMO"

    TF_DIR=$OUT_ROOT/$DAP_ID
    mkdir -p $TF_DIR

    OUT_RAW=$TF_DIR/max_score.bed
    OUT_CLEAN=$TF_DIR/max_score_clean.bed
    FIMO_SORTED=$TF_DIR/fimo.sorted.bed

    if [ -f "$OUT_CLEAN" ]; then
        echo "Skipping $DAP_ID (already done)"
        continue
    fi

    # --------------------------------------------------
    # Sort FIMO file (local copy)
    # --------------------------------------------------
    sort -k1,1 -k2,2n $FIMO > $FIMO_SORTED

    # --------------------------------------------------
    # STEP 1: Compute minimum score from column 5
    # --------------------------------------------------
    MIN_SCORE=$(awk 'BEGIN{min=1e9} {if($5 < min) min=$5} END{print min}' $FIMO_SORTED)

    # Compute replacement = min - 1
    REPLACE=$(awk -v m="$MIN_SCORE" 'BEGIN{print m - 1}')

    echo "Min score: $MIN_SCORE | Replacement: $REPLACE"

    # --------------------------------------------------
    # STEP 2: Compute max score per bin
    # --------------------------------------------------
    bedtools map \
        -a $BINS_SORTED \
        -b $FIMO_SORTED \
        -c 5 \
        -o max \
        > $OUT_RAW

    # --------------------------------------------------
    # STEP 3: Replace missing (.) with (min - 1)
    # --------------------------------------------------
    awk -v rep="$REPLACE" '{
        if($NF == ".") $NF = rep;
        print
    }' $OUT_RAW > $OUT_CLEAN

done < $FIMO_LIST

echo "Done."