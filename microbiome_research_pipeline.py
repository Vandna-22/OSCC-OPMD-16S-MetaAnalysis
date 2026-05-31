import pandas as pd
import numpy as np

from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import roc_auc_score
from sklearn.feature_selection import VarianceThreshold
from sklearn.ensemble import RandomForestClassifier

import xgboost as xgb
import lightgbm as lgb

import shap

INPUT_FILE = "dataset.csv"

print("\n===== MICROBIOME RESEARCH PIPELINE =====\n")

# -----------------------------
# LOAD DATA
# -----------------------------

df = pd.read_csv(INPUT_FILE)

if df.columns[0] != "sample_id":
    df = df.rename(columns={df.columns[0]: "sample_id"})

print("Dataset shape:", df.shape)

# -----------------------------
# LABELS
# -----------------------------

y = df["label"].replace({
    "OSCC":1,
    "Control":0
}).astype(int)

print("\nLabel distribution:")
print(y.value_counts())

# -----------------------------
# FEATURES
# -----------------------------

X = df.drop(columns=["sample_id","label"])

X = X.apply(pd.to_numeric)

print("\nInitial feature count:", X.shape[1])

# -----------------------------
# RELATIVE ABUNDANCE
# -----------------------------

row_sum = X.sum(axis=1)

X = X.div(row_sum, axis=0)

# -----------------------------
# CLR TRANSFORM
# -----------------------------

print("\nApplying CLR transform")

X = X + 1e-6

geometric_mean = np.exp(np.log(X).mean(axis=1))

X = np.log(X.div(geometric_mean, axis=0))

# -----------------------------
# CLEAN FEATURE NAMES
# -----------------------------

X.columns = (
    X.columns
    .str.replace(r"\[|\]", "", regex=True)
    .str.replace("-", "_")
)

# -----------------------------
# RARE TAXA FILTER
# -----------------------------

presence = (X != 0).sum(axis=0)

threshold = int(0.2 * len(X))

X = X.loc[:, presence >= threshold]

print("Features after rare filter:", X.shape[1])

# -----------------------------
# VARIANCE FILTER
# -----------------------------

selector = VarianceThreshold(0.0001)

X = pd.DataFrame(
    selector.fit_transform(X),
    columns=X.columns[selector.get_support()]
)

print("Features after variance filter:", X.shape[1])

# -----------------------------
# FEATURE SELECTION
# -----------------------------

var = X.var().sort_values(ascending=False)

top_features = var.head(30).index

X = X[top_features]

print("Selected features:", len(top_features))

# -----------------------------
# MODELS
# -----------------------------

rf = RandomForestClassifier(
    n_estimators=300,
    random_state=42
)

xgb_model = xgb.XGBClassifier(
    n_estimators=300,
    max_depth=3,
    learning_rate=0.05,
    eval_metric="logloss"
)

lgb_model = lgb.LGBMClassifier(
    n_estimators=300
)

models = {
    "RandomForest": rf,
    "XGBoost": xgb_model,
    "LightGBM": lgb_model
}

# -----------------------------
# LOOCV EVALUATION
# -----------------------------

print("\nRunning LOOCV")

loo = LeaveOneOut()

results = {}

for name, model in models.items():

    preds = []
    true = []

    for train,test in loo.split(X):

        model.fit(X.iloc[train], y.iloc[train])

        p = model.predict_proba(X.iloc[test])[:,1]

        preds.append(p[0])
        true.append(y.iloc[test].values[0])

    auc = roc_auc_score(true,preds)

    results[name] = auc

print("\nModel performance:")

for k,v in results.items():
    print(k,":",round(v,3))

# -----------------------------
# ENSEMBLE
# -----------------------------

print("\nRunning ensemble")

preds = []
true = []

for train,test in loo.split(X):

    rf.fit(X.iloc[train], y.iloc[train])
    xgb_model.fit(X.iloc[train], y.iloc[train])
    lgb_model.fit(X.iloc[train], y.iloc[train])

    p1 = rf.predict_proba(X.iloc[test])[:,1]
    p2 = xgb_model.predict_proba(X.iloc[test])[:,1]
    p3 = lgb_model.predict_proba(X.iloc[test])[:,1]

    p = (p1 + p2 + p3)/3

    preds.append(p[0])
    true.append(y.iloc[test].values[0])

auc = roc_auc_score(true,preds)

print("Ensemble ROC-AUC:",round(auc,3))

# -----------------------------
# FINAL MODEL
# -----------------------------

print("\nTraining final model")

xgb_model.fit(X,y)

importance = xgb_model.feature_importances_

imp = pd.DataFrame({
    "feature":X.columns,
    "importance":importance
}).sort_values("importance",ascending=False)

imp.to_csv("biomarker_ranking.csv",index=False)

print("\nTop biomarkers:\n")

print(imp.head(20))

# -----------------------------
# SHAP
# -----------------------------

print("\nRunning SHAP")

explainer = shap.TreeExplainer(xgb_model)

shap_values = explainer.shap_values(X)

shap.summary_plot(shap_values,X,show=False)

print("\n===== PIPELINE COMPLETE =====\n")