#!/bin/bash

BINS=/scratch/bd2866/GreenTF_dataset/GreenTF_bins.bed
DAP_ROOT=/scratch/bd2866/motif_scan/gem07_shuffle03
OUT_ROOT=/scratch/bd2866/motif_scan/GreenTF_PWM

mkdir -p $OUT_ROOT

# Sort bins
BINS_SORTED=$OUT_ROOT/bins.sorted.bed
sort -k1,1 -k2,2n $BINS > $BINS_SORTED

# Find FIMO files
FIMO_LIST=$OUT_ROOT/all_fimo_files.txt
find $DAP_ROOT -type f -name "fimo.bed.sorted" > $FIMO_LIST

echo "Total FIMO files: $(wc -l < $FIMO_LIST)"

while read -r FIMO; do

    # Extract TF (DAP_ID)
    DAP_ID=$(basename "$(dirname "$FIMO")" | sed 's/_[md][0-9]\+$//')
    echo "$DAP_ID"
    TF_DIR=$OUT_ROOT/$DAP_ID
    mkdir -p $TF_DIR

    OUT_RAW=$TF_DIR/max_score.beds
    OUT_CLEAN=$TF_DIR/max_score_clean.bed

    if [ -f "$OUT_CLEAN" ]; then
        echo "Skipping $DAP_ID"
        continue
    fi

    # Compute min score
    MIN_SCORE=$(awk 'BEGIN{min=1e9} {if($5 < min) min=$5} END{print min}' "$FIMO")
    REPLACE=$(awk -v m="$MIN_SCORE" 'BEGIN{print m - 1}')

    # Compute max per bin
    bedtools map \
        -a $BINS_SORTED \
        -b $FIMO \
        -c 5 \
        -o max \
        > $OUT_RAW

    # Replace missing
    awk -v rep="$REPLACE" '{
        if($NF == ".") $NF = rep;
        print
    }' $OUT_RAW > $OUT_CLEAN

done < $FIMO_LIST

echo "Done."