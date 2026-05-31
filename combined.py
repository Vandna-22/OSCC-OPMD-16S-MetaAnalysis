import pandas as pd
import numpy as np
from sklearn.model_selection import LeaveOneOut
from sklearn.feature_selection import VarianceThreshold
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
from sklearn.ensemble import RandomForestClassifier
import xgboost as xgb
from scipy.stats import ranksums
import shap
import matplotlib.pyplot as plt

INPUT_FILE = "otu_table.csv"

print("\n===== MICROBIOME RESEARCH PIPELINE =====\n")

# ------------------------------
# LOAD DATA
# ------------------------------

df = pd.read_csv(INPUT_FILE)

print("Raw shape:", df.shape)

sample_cols = df.columns[1:-1]

print("Samples:", len(sample_cols))


# ------------------------------
# LABELS
# ------------------------------

labels = df.iloc[0][1:-1]

labels = labels.replace({
    "OSCC":1,
    "Control":0
})

y = labels.astype(int).values

print("\nLabel distribution:")
print(pd.Series(y).value_counts())


# ------------------------------
# REMOVE LABEL ROW
# ------------------------------

df = df.iloc[1:]


# ------------------------------
# FILTER GENUS + SPECIES
# ------------------------------

df = df[df["Taxonomic_Level"].isin(["genus","spp."])]

print("\nRows after taxonomy filter:", df.shape)


# ------------------------------
# SET TAXA INDEX
# ------------------------------

df = df.set_index("#OTU ID")

X = df[sample_cols]

# transpose
X = X.T

print("Dataset for ML:", X.shape)


# ------------------------------
# CLEAN FEATURE NAMES
# ------------------------------

X.columns = (
    X.columns
    .str.replace(r"\[|\]", "", regex=True)
    .str.replace("-", "_")
)

X = X.loc[:, ~X.columns.duplicated()]


# ------------------------------
# NUMERIC CONVERSION
# ------------------------------

X = X.apply(pd.to_numeric, errors="coerce")

X = X.fillna(0)


# ------------------------------
# RELATIVE ABUNDANCE
# ------------------------------

print("\nApplying relative abundance normalization")

row_sum = X.sum(axis=1)

X = X.div(row_sum, axis=0)


# ------------------------------
# CLR TRANSFORMATION
# ------------------------------

print("Applying CLR transform")

X = X + 1e-6

gm = np.exp(np.log(X).mean(axis=1))

X = np.log(X.div(gm, axis=0))


# ------------------------------
# RARE TAXA FILTER
# ------------------------------

presence = (X != 0).sum(axis=0)

threshold = int(0.3 * len(X))

X = X.loc[:, presence >= threshold]

print("Features after rare filter:", X.shape[1])


# ------------------------------
# VARIANCE FILTER
# ------------------------------

selector = VarianceThreshold(0.0001)

X = pd.DataFrame(
    selector.fit_transform(X),
    columns=X.columns[selector.get_support()]
)

print("Features after variance filter:", X.shape[1])


# ------------------------------
# SCALE FEATURES
# ------------------------------

scaler = StandardScaler()

X = pd.DataFrame(
    scaler.fit_transform(X),
    columns=X.columns
)


# ------------------------------
# DIFFERENTIAL TEST
# ------------------------------

print("\nRunning differential abundance test")

stats = []

for col in X.columns:

    group1 = X[y==1][col]
    group0 = X[y==0][col]

    stat,p = ranksums(group1, group0)

    stats.append([col,p])

diff = pd.DataFrame(stats, columns=["feature","pvalue"])

diff = diff.sort_values("pvalue")

diff.to_csv("differential_taxa.csv", index=False)

print("\nTop taxa:\n")

print(diff.head(10))


# ------------------------------
# SELECT FEATURES
# ------------------------------

top_features = diff.head(25)["feature"]

X = X[top_features]

print("\nSelected features:", len(top_features))


# ------------------------------
# ENSEMBLE MODEL
# ------------------------------

rf = RandomForestClassifier(
    n_estimators=200,
    random_state=42
)

xgb_model = xgb.XGBClassifier(
    n_estimators=200,
    max_depth=3,
    learning_rate=0.05,
    eval_metric="logloss"
)


# ------------------------------
# LOOCV
# ------------------------------

print("\nRunning LOOCV")

loo = LeaveOneOut()

preds = []
true = []

for train,test in loo.split(X):

    rf.fit(X.iloc[train], y[train])
    xgb_model.fit(X.iloc[train], y[train])

    p1 = rf.predict_proba(X.iloc[test])[:,1]
    p2 = xgb_model.predict_proba(X.iloc[test])[:,1]

    p = (p1 + p2) / 2

    preds.append(p[0])
    true.append(y[test][0])

auc = roc_auc_score(true,preds)

print("\nEnsemble ROC-AUC:", round(auc,3))


# ------------------------------
# FINAL MODEL
# ------------------------------

print("\nTraining final model")

xgb_model.fit(X, y)

importance = xgb_model.feature_importances_

imp = pd.DataFrame({
    "feature":X.columns,
    "importance":importance
}).sort_values("importance",ascending=False)

imp.to_csv("ml_biomarkers.csv",index=False)

print("\nTop biomarkers:\n")

print(imp.head(20))


# ------------------------------
# SHAP
# ------------------------------

print("\nRunning SHAP")

explainer = shap.TreeExplainer(xgb_model)

shap_values = explainer.shap_values(X)

shap.summary_plot(shap_values, X)


print("\n===== PIPELINE COMPLETE =====")

# import pandas as pd
# import numpy as np

# from sklearn.model_selection import LeaveOneOut
# from sklearn.metrics import roc_auc_score
# from sklearn.feature_selection import VarianceThreshold
# from sklearn.preprocessing import StandardScaler

# import xgboost as xgb
# import shap
# from scipy.stats import ranksums


# INPUT_FILE = "otu_table.csv"

# print("\n===== MICROBIOME BIOMARKER PIPELINE =====\n")

# # --------------------------------------------------
# # LOAD DATA
# # --------------------------------------------------

# df = pd.read_csv(INPUT_FILE)

# print("Raw shape:", df.shape)

# sample_cols = df.columns[1:-1]

# print("Samples:", len(sample_cols))


# # --------------------------------------------------
# # LABELS
# # --------------------------------------------------

# label_row = df.iloc[0]

# labels = label_row[1:-1]

# labels = labels.replace({
#     "OSCC":1,
#     "Control":0
# })

# y = labels.astype(int).values

# print("\nLabel distribution:")

# print(pd.Series(y).value_counts())


# # --------------------------------------------------
# # REMOVE LABEL ROW
# # --------------------------------------------------

# df = df.iloc[1:]


# # --------------------------------------------------
# # SPECIES FILTER
# # --------------------------------------------------

# df = df[df["Taxonomic_Level"] == "spp."]

# print("\nSpecies rows:", df.shape[0])


# # --------------------------------------------------
# # SET TAXA INDEX
# # --------------------------------------------------

# df = df.set_index("#OTU ID")

# X = df[sample_cols]

# # --------------------------------------------------
# # TRANSPOSE
# # --------------------------------------------------

# X = X.T

# print("Dataset for ML:", X.shape)


# # --------------------------------------------------
# # CLEAN FEATURE NAMES
# # --------------------------------------------------

# X.columns = (
#     X.columns
#     .str.replace(r"\[|\]", "", regex=True)
#     .str.replace("-", "_")
# )

# # remove duplicates
# X = X.loc[:, ~X.columns.duplicated()]


# # --------------------------------------------------
# # NUMERIC CONVERSION
# # --------------------------------------------------

# X = X.apply(pd.to_numeric, errors="coerce")


# # --------------------------------------------------
# # RELATIVE ABUNDANCE
# # --------------------------------------------------

# print("\nApplying relative abundance normalization")

# row_sum = X.sum(axis=1)

# X = X.div(row_sum, axis=0)


# # --------------------------------------------------
# # CLR TRANSFORM
# # --------------------------------------------------

# print("Applying CLR transform")

# X = X + 1e-6

# gm = np.exp(np.log(X).mean(axis=1))

# X = np.log(X.div(gm, axis=0))


# # --------------------------------------------------
# # CLEAN NAN / INF
# # --------------------------------------------------

# X = X.replace([np.inf, -np.inf], np.nan)

# X = X.fillna(0)


# # --------------------------------------------------
# # RARE TAXA FILTER
# # --------------------------------------------------

# presence = (X != 0).sum(axis=0)

# threshold = int(0.3 * len(X))

# X = X.loc[:, presence >= threshold]

# print("Features after rare filter:", X.shape[1])


# # --------------------------------------------------
# # VARIANCE FILTER
# # --------------------------------------------------

# selector = VarianceThreshold(0.0001)

# X = pd.DataFrame(
#     selector.fit_transform(X),
#     columns=X.columns[selector.get_support()]
# )

# print("Features after variance filter:", X.shape[1])


# # --------------------------------------------------
# # FEATURE SCALING
# # --------------------------------------------------

# scaler = StandardScaler()

# X = pd.DataFrame(
#     scaler.fit_transform(X),
#     columns=X.columns
# )


# # --------------------------------------------------
# # DIFFERENTIAL ABUNDANCE TEST
# # --------------------------------------------------

# print("\nRunning differential abundance test")

# stats = []

# for col in X.columns:

#     group1 = X[y==1][col]
#     group0 = X[y==0][col]

#     stat,p = ranksums(group1, group0)

#     stats.append([col,p])

# diff = pd.DataFrame(stats, columns=["feature","pvalue"])

# diff = diff.sort_values("pvalue")

# diff.to_csv("differential_species.csv", index=False)

# print("\nTop differential species:")

# print(diff.head(10))


# # --------------------------------------------------
# # FEATURE SELECTION
# # --------------------------------------------------

# top_features = diff.head(20)["feature"]

# X = X[top_features]

# print("\nSelected features:", len(top_features))


# # --------------------------------------------------
# # ML MODEL
# # --------------------------------------------------

# model = xgb.XGBClassifier(
#     n_estimators=200,
#     max_depth=3,
#     learning_rate=0.05,
#     eval_metric="logloss"
# )


# # --------------------------------------------------
# # LOOCV
# # --------------------------------------------------

# print("\nRunning LOOCV")

# loo = LeaveOneOut()

# preds = []
# true = []

# for train,test in loo.split(X):

#     model.fit(X.iloc[train].values, y[train])

#     p = model.predict_proba(X.iloc[test].values)[:,1]

#     preds.append(p[0])
#     true.append(y[test][0])

# auc = roc_auc_score(true,preds)

# print("\nLOOCV ROC-AUC:", round(auc,3))


# # --------------------------------------------------
# # FINAL MODEL
# # --------------------------------------------------

# print("\nTraining final model")

# model.fit(X.values, y)

# importance = model.feature_importances_

# imp = pd.DataFrame({
#     "feature":X.columns,
#     "importance":importance
# }).sort_values("importance",ascending=False)

# imp.to_csv("species_biomarkers.csv",index=False)

# print("\nTop ML biomarkers:\n")

# print(imp.head(20))


# # --------------------------------------------------
# # SHAP EXPLAINABILITY
# # --------------------------------------------------

# print("\nRunning SHAP analysis")

# explainer = shap.TreeExplainer(model)

# shap_values = explainer.shap_values(X)

# shap.summary_plot(shap_values, X)


# print("\n===== PIPELINE COMPLETE =====")