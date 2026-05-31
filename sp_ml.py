import pandas as pd
import numpy as np

from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import roc_auc_score
from sklearn.feature_selection import VarianceThreshold
from sklearn.preprocessing import StandardScaler

import xgboost as xgb


INPUT_FILE = "species.csv"

print("\n===== MICROBIOME SPECIES PIPELINE =====\n")

# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

df = pd.read_csv(INPUT_FILE)

print("Raw shape:", df.shape)

sample_cols = df.columns[1:-1]

print("Samples:", len(sample_cols))

# --------------------------------------------------
# LABEL EXTRACTION
# --------------------------------------------------

label_row = df.iloc[0]

labels = label_row[1:-1]

labels = labels.replace({
    "OSCC":1,
    "Control":0
})

y = labels.astype(int).values

print("\nLabel distribution:")

print(pd.Series(y).value_counts())

# --------------------------------------------------
# REMOVE LABEL ROW
# --------------------------------------------------

df = df.iloc[1:]

# --------------------------------------------------
# FILTER SPECIES
# --------------------------------------------------

print("\nFiltering species level rows")

df = df[df["Taxonomic_Level"] == "spp."]

print("Species rows:", df.shape[0])

# --------------------------------------------------
# SET FEATURE INDEX
# --------------------------------------------------

df = df.set_index("#OTU ID")

# --------------------------------------------------
# SELECT SAMPLE DATA
# --------------------------------------------------

X = df[sample_cols]

# --------------------------------------------------
# TRANSPOSE FOR ML
# --------------------------------------------------

X = X.T

print("\nDataset for ML:", X.shape)

# --------------------------------------------------
# CLEAN FEATURE NAMES
# --------------------------------------------------

X.columns = (
    X.columns
    .str.replace(r"\[|\]", "", regex=True)
    .str.replace("-", "_")
)

# --------------------------------------------------
# NUMERIC CONVERSION
# --------------------------------------------------

X = X.apply(pd.to_numeric, errors="coerce")

# --------------------------------------------------
# RELATIVE ABUNDANCE
# --------------------------------------------------

print("\nApplying relative abundance normalization")

row_sum = X.sum(axis=1)

X = X.div(row_sum, axis=0)

# --------------------------------------------------
# CLR TRANSFORM
# --------------------------------------------------

print("Applying CLR transform")

X = X + 1e-6

gm = np.exp(np.log(X).mean(axis=1))

X = np.log(X.div(gm, axis=0))

# --------------------------------------------------
# HANDLE NAN / INF
# --------------------------------------------------

X = X.replace([np.inf, -np.inf], np.nan)

X = X.fillna(0)

# --------------------------------------------------
# RARE SPECIES FILTER
# --------------------------------------------------

presence = (X != 0).sum(axis=0)

threshold = int(0.4 * len(X))  # stricter filter

X = X.loc[:, presence >= threshold]

print("Features after rare filter:", X.shape[1])

# --------------------------------------------------
# VARIANCE FILTER
# --------------------------------------------------

selector = VarianceThreshold(0.0001)

X = pd.DataFrame(
    selector.fit_transform(X),
    columns=X.columns[selector.get_support()]
)

print("Features after variance filter:", X.shape[1])

# --------------------------------------------------
# SCALE FEATURES
# --------------------------------------------------

scaler = StandardScaler()

X = pd.DataFrame(
    scaler.fit_transform(X),
    columns=X.columns
)

# --------------------------------------------------
# FEATURE SELECTION
# --------------------------------------------------

var = X.var().sort_values(ascending=False)

top_features = var.head(15).index

X = X[top_features]

print("Selected features:", len(top_features))

# --------------------------------------------------
# MODEL
# --------------------------------------------------

model = xgb.XGBClassifier(
    n_estimators=200,
    max_depth=3,
    learning_rate=0.05,
    eval_metric="logloss"
)

# --------------------------------------------------
# LOOCV
# --------------------------------------------------

print("\nRunning LOOCV")

loo = LeaveOneOut()

preds = []
true = []

for train, test in loo.split(X):

    model.fit(X.iloc[train].values, y[train])

    p = model.predict_proba(X.iloc[test].values)[:,1]

    preds.append(p[0])
    true.append(y[test][0])

auc = roc_auc_score(true, preds)

print("\nLOOCV ROC-AUC:", round(auc,3))

# --------------------------------------------------
# FINAL MODEL
# --------------------------------------------------

print("\nTraining final model")

model.fit(X.values, y)

importance = model.feature_importances_

imp = pd.DataFrame({
    "feature":X.columns,
    "importance":importance
}).sort_values("importance", ascending=False)

imp.to_csv("species_biomarkers.csv", index=False)

print("\nTop species biomarkers:\n")

print(imp.head(20))

print("\n===== PIPELINE COMPLETE =====")