import pandas as pd
import numpy as np

from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import roc_auc_score
from sklearn.feature_selection import VarianceThreshold
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler

import xgboost as xgb


INPUT_FILE = "species.csv"

print("\n===== MICROBIOME RAW PIPELINE =====\n")

# --------------------------------------------------
# LOAD RAW OTU TABLE
# --------------------------------------------------

df = pd.read_csv(INPUT_FILE)

print("Raw shape:", df.shape)

# --------------------------------------------------
# EXTRACT SAMPLE NAMES
# --------------------------------------------------

sample_cols = df.columns[1:-1]

print("Samples:", len(sample_cols))

# --------------------------------------------------
# EXTRACT LABELS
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
# REMOVE CLASS ROW
# --------------------------------------------------

df = df.iloc[1:]

# --------------------------------------------------
# TAXONOMY FILTER
# --------------------------------------------------

print("\nAvailable taxonomy levels:")

print(df["Taxonomic_Level"].unique())

# choose genus + species

df = df[df["Taxonomic_Level"] == "genus"]

print("Rows after taxonomy filter:", df.shape)

# --------------------------------------------------
# SET MICROBE NAME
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
# CONVERT TO NUMERIC
# --------------------------------------------------

X = X.apply(pd.to_numeric)

# --------------------------------------------------
# RELATIVE ABUNDANCE NORMALIZATION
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
# RARE TAXA FILTER
# --------------------------------------------------

presence = (X != 0).sum(axis=0)

threshold = int(0.2 * len(X))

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
# LOOCV MODEL
# --------------------------------------------------

print("\nRunning LOOCV")

loo = LeaveOneOut()

model = xgb.XGBClassifier(
    n_estimators=200,
    max_depth=3,
    learning_rate=0.05,
    eval_metric="logloss"
)

preds = []
true = []

for train,test in loo.split(X):

    model.fit(X.iloc[train], y[train])

    p = model.predict_proba(X.iloc[test])[:,1]

    preds.append(p[0])
    true.append(y[test][0])

auc = roc_auc_score(true,preds)

print("\nLOOCV ROC-AUC:",round(auc,3))

# --------------------------------------------------
# FINAL MODEL
# --------------------------------------------------

print("\nTraining final model")

model.fit(X,y)

importance = model.feature_importances_

imp = pd.DataFrame({

    "feature":X.columns,
    "importance":importance

}).sort_values("importance",ascending=False)

imp.to_csv("biomarker_ranking.csv",index=False)

print("\nTop microbes:\n")

print(imp.head(20))

print("\n===== PIPELINE COMPLETE =====")