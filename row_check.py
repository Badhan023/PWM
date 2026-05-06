import pandas as pd

bed_file = "/scratch/bd2866/motif_scan/GreenTF_PWM/ABI3VP1_tnt.AT5G18090_col_a/max_score_clean.bed"
matrix_file = "/scratch/bd2866/GreenTF_dataset/matrix_filtered_201_241.tsv"

# Load BED (flexible whitespace)
bed_regions = pd.read_csv(bed_file, sep=r"\s+", header=None)[3].astype(str)

# Load matrix
matrix_regions = pd.read_csv(matrix_file, sep="\t", usecols=["region"])["region"].astype(str)

print("Length BED:", len(bed_regions))
print("Length matrix:", len(matrix_regions))

match = (bed_regions.values == matrix_regions.values)

print("All rows match:", match.all())

if not match.all():
    mismatch_idx = (~match).nonzero()[0][:10]
    for i in mismatch_idx:
        print(f"Mismatch at row {i}: BED={bed_regions[i]}, MATRIX={matrix_regions[i]}")