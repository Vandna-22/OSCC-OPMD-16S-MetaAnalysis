import pandas as pd
import numpy as np
from sklearn.feature_selection import VarianceThreshold

INPUT_FILE = "ml_ready_dataset.csv"
OUTPUT_FILE = "clean_microbiome_ml_dataset.csv"

print("Loading dataset...")

df = pd.read_csv(INPUT_FILE)

# ------------------------------------------------
# 1. Fix sample_id column
# ------------------------------------------------
if df.columns[0] == "" or df.columns[0] == "Unnamed: 0":
    df = df.rename(columns={df.columns[0]: "sample_id"})

df = df.set_index("sample_id")

print("Samples:", df.shape[0])
print("Features:", df.shape[1]-1)

# ------------------------------------------------
# 2. Encode label
# ------------------------------------------------
print("Encoding labels...")

df["label"] = df["label"].map({
    "Control":0,
    "OSCC":1
})

# ------------------------------------------------
# 3. Separate X and y
# ------------------------------------------------
y = df["label"]
X = df.drop("label", axis=1)

# ------------------------------------------------
# 4. Replace missing values
# ------------------------------------------------
print("Handling missing values...")

X = X.fillna(0)

# ------------------------------------------------
# 5. Remove constant features
# ------------------------------------------------
print("Removing zero-variance features...")

selector = VarianceThreshold(threshold=0)

X = X.loc[:, selector.fit(X).get_support()]

print("Remaining features:", X.shape[1])

# ------------------------------------------------
# 6. Relative abundance normalization
# ------------------------------------------------
print("Applying relative abundance normalization...")

X = X.div(X.sum(axis=1), axis=0)

# ------------------------------------------------
# 7. Log transform
# ------------------------------------------------
print("Applying log transform...")

X = np.log10(X + 1e-6)

# ------------------------------------------------
# 8. Optional ratio features
# ------------------------------------------------
print("Creating useful microbiome ratios...")

if "phyla_Firmicutes" in X.columns and "phyla_Bacteroidota" in X.columns:
    X["ratio_Firmicutes_Bacteroidota"] = (
        X["phyla_Firmicutes"] / (X["phyla_Bacteroidota"] + 1e-6)
    )

if "genus_Prevotella" in X.columns and "genus_Streptococcus" in X.columns:
    X["ratio_Prevotella_Streptococcus"] = (
        X["genus_Prevotella"] / (X["genus_Streptococcus"] + 1e-6)
    )

# ------------------------------------------------
# 9. Combine dataset
# ------------------------------------------------
clean_df = X.copy()
clean_df["label"] = y

# ------------------------------------------------
# 10. Save cleaned dataset
# ------------------------------------------------
clean_df.to_csv(OUTPUT_FILE)

print("Clean dataset saved:", OUTPUT_FILE)

print("Final dataset shape:", clean_df.shape)
print("Cleaning complete.")