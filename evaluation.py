import os
import re
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score
import matplotlib.pyplot as plt

# ----------------------------
# Paths
# ----------------------------
PWM_DIR = "/scratch/bd2866/motif_scan/GreenTF_PWM"
MATRIX_FILE = "/scratch/bd2866/GreenTF_dataset/matrix_filtered_241.tsv"

# ----------------------------
# Load matrix
# ----------------------------
df = pd.read_csv(MATRIX_FILE, sep="\t")

# ----------------------------
# Normalize condition
# ----------------------------
def normalize_cond(cond):
    cond = cond.upper()
    if cond.replace("_", "") == "COL":
        return "COL_"
    return cond

# ----------------------------
# Build key: TF_NAME + condition (from matrix)
# ----------------------------
def matrix_key(col):
    parts = col.split("_")

    if len(parts) < 4:
        return None

    tf_name = parts[1].upper()
    cond = "_".join(parts[-3:-1]).upper()
    cond = normalize_cond(cond)

    return f"{tf_name}_{cond}"

# Build mapping
matrix_map = {}
for col in df.columns[1:]:
    k = matrix_key(col)
    if k:
        matrix_map[k] = col

print("Total matrix TFs:", len(matrix_map))

# ----------------------------
# Build key from PWM folder
# ----------------------------
def pwm_key(folder):
    f = folder.upper()

    # ---- TF name ----
    m = re.search(r"\.([A-Z0-9]+)_", f)
    if m:
        tf_name = m.group(1)
    else:
        m2 = re.search(r"AT[0-9]G[0-9]+", f)
        if not m2:
            return None
        tf_name = m2.group(0)

    # ---- condition ----
    m3 = re.search(r"\." + tf_name + r"_(.+)$", f)
    if not m3:
        return None

    cond = m3.group(1)
    cond = normalize_cond(cond)

    return f"{tf_name}_{cond}"

# ----------------------------
# Evaluation (per DAP_ID)
# ----------------------------
results = []

for tf_folder in os.listdir(PWM_DIR):

    tf_path = os.path.join(PWM_DIR, tf_folder)
    if not os.path.isdir(tf_path):
        continue

    key = pwm_key(tf_folder)

    if key is None or key not in matrix_map:
        continue

    col_name = matrix_map[key]

    bed_file = os.path.join(tf_path, "max_score_clean.bed")

    if not os.path.exists(bed_file):
        continue

    scores = np.loadtxt(bed_file, usecols=4)
    labels = (df[col_name].values > 0).astype(int)

    if len(scores) != len(labels):
        print("Mismatch:", tf_folder)
        continue

    try:
        auroc = roc_auc_score(labels, scores)
        auprc = average_precision_score(labels, scores)
    except:
        continue

    tf_name, condition = key.split("_", 1)

    results.append({
        "DAP_ID": col_name,
        "TF": tf_name,
        "AUROC": auroc,
        "AUPRC": auprc,
        "positives": int(labels.sum())
    })

# ----------------------------
# Results dataframe
# ----------------------------
res_df = pd.DataFrame(results)

if res_df.empty:
    print("\n No matches found")
    exit()

# Sort for readability
res_df = res_df.sort_values("DAP_ID")

# ----------------------------
# Summary
# ----------------------------
print("\nSummary:")
print("Total matched TFs:", len(res_df))
print("Mean AUROC:", res_df["AUROC"].mean())
print("Mean AUPRC:", res_df["AUPRC"].mean())
print("Median AUROC:", res_df["AUROC"].median())
print("Median AUPRC:", res_df["AUPRC"].median())

# ----------------------------
# Save summary
# ----------------------------
summary_file = "evaluation.txt"

with open(summary_file, "w") as f:
    f.write(f"Mean AUROC: {res_df['AUROC'].mean():.6f}\n")
    f.write(f"Mean AUPRC: {res_df['AUPRC'].mean():.6f}\n")
    f.write(f"Median AUROC: {res_df['AUROC'].median():.6f}\n")
    f.write(f"Median AUPRC: {res_df['AUPRC'].median():.6f}\n")

print(f"\nSummary saved to {summary_file}")

# ----------------------------
# Correlation
# ----------------------------
corr = res_df["AUROC"].corr(res_df["AUPRC"])
print("\nCorrelation (AUROC vs AUPRC):", corr)

# ----------------------------
# Scatter plot
# ----------------------------
plt.figure()
plt.scatter(res_df["AUROC"], res_df["AUPRC"])
plt.xlabel("AUROC")
plt.ylabel("AUPRC")
plt.title("PWM Performance per TF")
plt.grid(True)

plt.savefig("auroc_vs_auprc.png", dpi=300)
plt.show()


# ----------------------------
# Save
# ----------------------------
res_df.to_csv("pwm_per_tf_results.tsv", sep="\t", index=False)

# ----------------------------
# Per-TF aggregation (mean over columns of same TF)
# ----------------------------
tf_summary = (
    res_df.groupby("TF")[["AUROC", "AUPRC"]]
    .mean()
    .sort_values("AUROC", ascending=False)
)

print("\nPer-TF summary size:", tf_summary.shape[0])
print("Original rows (DAP_ID count):", res_df.shape[0])

# ----------------------------
# Heatmap 
# ----------------------------

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np


# ----------------------------
# Extract data
# ----------------------------
data = res_df[["AUROC", "AUPRC"]].values
labels = res_df["TF"].values   # or "DAP_ID" if you prefer

# Optional: sort by AUPRC for structure
order = np.argsort(res_df["AUPRC"].values)
data = data[order]
labels = labels[order]

# ----------------------------
# Plot heatmap
# ----------------------------
fig_height = len(labels) * 0.08   # 0.08-spacious
plt.figure(figsize=(6, fig_height))

plt.imshow(data, aspect='auto')

# Show some labels (not all)
step = max(1, len(labels) // 40)
plt.yticks(np.arange(len(labels)), labels, fontsize=4)

plt.xticks([0, 1], ["AUROC", "AUPRC"])

plt.xlabel("Metric")
plt.ylabel("TF names")
plt.title("PWM Performance (349 TFs)")

plt.colorbar()

plt.tight_layout()
plt.show()
plt.savefig("heatmap_per_tf.png", dpi=300)