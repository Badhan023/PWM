**Installation**
```
# Create the environment from the yml file
micromamba create -f environment.yml

# Activate it
micromamba activate meme_env
```

**Input:** matrix_filtered_201_241.tsv (GreenTF dataset matrix)

**Matrix to bed conversion**
```
python3 matrix_to_bed.py
```
This creates GreenTF_bins.bed file in the same directory.

**FIMO score**: inputs - GreenTF_bins.bed and gem07_shuffle03 folder
```
bash motifscore.sh
```
This will create a GreenTF_PWM/ directory with one folder per DAP_ID. Each DAP_ID holds max_score.bed and max_score_clean.bed, where the max_core.bed holds the raw score, and the max_score_clean.bed replaces the no overlap(.) with (minimum score - 1).

**Evaluation of PWM scores**
```
python3 evaluation.py
```
