import pandas as pd
import numpy as np
from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import roc_auc_score
from sklearn.feature_selection import VarianceThreshold
import xgboost as xgb

INPUT_FILE = "dataset.csv"

print("\n===== MICROBIOME ML PIPELINE V3 =====\n")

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
# NORMALIZATION
# -----------------------------

row_sum = X.sum(axis=1)
X = X.div(row_sum, axis=0)

X = np.log10(X + 1e-6)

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

presence = (X > -6).sum(axis=0)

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
# SELECT TOP VARIANCE FEATURES
# -----------------------------

var = X.var().sort_values(ascending=False)

top_features = var.head(25).index

X = X[top_features]

print("Selected features:", len(top_features))

# -----------------------------
# LOOCV MODEL
# -----------------------------

loo = LeaveOneOut()

preds = []
true = []

for train,test in loo.split(X):

    model = xgb.XGBClassifier(
        n_estimators=200,
        max_depth=3,
        learning_rate=0.05,
        eval_metric="logloss"
    )

    model.fit(X.iloc[train], y.iloc[train])

    p = model.predict_proba(X.iloc[test])[:,1]

    preds.append(p[0])
    true.append(y.iloc[test])

auc = roc_auc_score(true,preds)

print("\nLOOCV ROC-AUC:", round(auc,3))

# -----------------------------
# FINAL MODEL
# -----------------------------

model = xgb.XGBClassifier()

model.fit(X,y)

importance = model.feature_importances_

imp = pd.DataFrame({
    "feature":X.columns,
    "importance":importance
}).sort_values("importance",ascending=False)

imp.to_csv("feature_importance_ml.csv",index=False)

print("\nTop microbes:\n")
print(imp.head(15))

print("\n===== PIPELINE COMPLETE =====")

# import pandas as pd
# import numpy as np
# from sklearn.model_selection import LeaveOneOut
# from sklearn.metrics import roc_auc_score
# from sklearn.feature_selection import VarianceThreshold, mutual_info_classif
# import xgboost as xgb

# INPUT_FILE = "ml_ready_dataset.csv"

# print("\n===== MICROBIOME ML PIPELINE V2 =====\n")

# # ------------------------------------------------
# # LOAD DATA
# # ------------------------------------------------

# df = pd.read_csv(INPUT_FILE)

# print("Dataset shape:", df.shape)

# if df.columns[0] != "sample_id":
#     df = df.rename(columns={df.columns[0]: "sample_id"})

# # ------------------------------------------------
# # LABEL PROCESSING
# # ------------------------------------------------

# y = df["label"].replace({
#     "OSCC":1,
#     "Control":0
# })

# y = pd.to_numeric(y)

# print("\nLabel distribution:")
# print(y.value_counts())

# # ------------------------------------------------
# # FEATURE MATRIX
# # ------------------------------------------------

# X = df.drop(columns=["sample_id","label"])

# X = X.apply(pd.to_numeric)

# print("\nInitial feature count:", X.shape[1])

# # ------------------------------------------------
# # SPARSITY CHECK
# # ------------------------------------------------

# zero_ratio = (X == 0).sum()/len(X)

# print("Average zero ratio:", round(zero_ratio.mean(),3))

# sparsity = pd.DataFrame({
#     "feature":X.columns,
#     "zero_ratio":zero_ratio
# })

# sparsity.to_csv("feature_sparsity.csv",index=False)

# # ------------------------------------------------
# # NORMALIZATION
# # ------------------------------------------------

# print("\nApplying relative abundance normalization")

# row_sum = X.sum(axis=1)

# X = X.div(row_sum, axis=0)

# # ------------------------------------------------
# # LOG TRANSFORM
# # ------------------------------------------------

# print("Applying log transform")

# X = np.log10(X + 1e-6)

# # ------------------------------------------------
# # CLEAN FEATURE NAMES
# # ------------------------------------------------

# X.columns = (
#     X.columns
#     .str.replace(r"\[|\]", "", regex=True)
#     .str.replace(r"<|>", "", regex=True)
#     .str.replace("-", "_")
# )

# # ------------------------------------------------
# # RARE TAXA FILTER
# # ------------------------------------------------

# print("\nFiltering rare taxa")

# presence = (X > -6).sum(axis=0)

# threshold = int(0.2 * len(X))

# X = X.loc[:, presence >= threshold]

# print("Features after rare filter:", X.shape[1])

# # ------------------------------------------------
# # VARIANCE FILTER
# # ------------------------------------------------

# print("Applying variance filter")

# selector = VarianceThreshold(0.0001)

# X = pd.DataFrame(
#     selector.fit_transform(X),
#     columns=X.columns[selector.get_support()]
# )

# print("Features after variance filter:", X.shape[1])

# # ------------------------------------------------
# # ADD RATIO FEATURES
# # ------------------------------------------------

# print("\nAdding microbiome ratio features")

# if "phyla_Firmicutes" in X.columns and "phyla_Bacteroidota" in X.columns:
#     X["ratio_Firmicutes_Bacteroidota"] = (
#         X["phyla_Firmicutes"] /
#         (X["phyla_Bacteroidota"] + 1e-6)
#     )

# if "genus_Prevotella" in X.columns and "genus_Streptococcus" in X.columns:
#     X["ratio_Prevotella_Streptococcus"] = (
#         X["genus_Prevotella"] /
#         (X["genus_Streptococcus"] + 1e-6)
#     )

# # ------------------------------------------------
# # FEATURE SELECTION
# # ------------------------------------------------

# print("\nSelecting informative features")

# scores = mutual_info_classif(X, y)

# score_df = pd.Series(scores, index=X.columns)

# top_features = score_df.sort_values(ascending=False).head(30).index

# X = X[top_features]

# print("Selected features:", len(top_features))

# # ------------------------------------------------
# # SAVE CLEAN DATA
# # ------------------------------------------------

# clean = X.copy()
# clean["label"] = y

# clean.to_csv("clean_dataset_ml.csv",index=False)

# print("\nClean dataset saved")

# # ------------------------------------------------
# # LOOCV MODEL
# # ------------------------------------------------

# print("\nRunning LOOCV model")

# loo = LeaveOneOut()

# preds=[]
# true=[]

# for train,test in loo.split(X):

#     X_train=X.iloc[train]
#     X_test=X.iloc[test]

#     y_train=y.iloc[train]
#     y_test=y.iloc[test]

#     model=xgb.XGBClassifier(
#         n_estimators=200,
#         max_depth=3,
#         learning_rate=0.05,
#         subsample=0.8,
#         colsample_bytree=0.8,
#         eval_metric="logloss"
#     )

#     model.fit(X_train,y_train)

#     p=model.predict_proba(X_test)[:,1]

#     preds.append(p[0])
#     true.append(y_test.values[0])

# auc=roc_auc_score(true,preds)

# print("\nLOOCV ROC-AUC:",round(auc,3))

# # ------------------------------------------------
# # FINAL MODEL
# # ------------------------------------------------

# print("\nTraining final model")

# model=xgb.XGBClassifier()

# model.fit(X,y)

# importance=model.feature_importances_

# imp=pd.DataFrame({
#     "feature":X.columns,
#     "importance":importance
# }).sort_values("importance",ascending=False)

# imp.to_csv("feature_importance_ml.csv",index=False)

# print("\nTop microbes:\n")

# print(imp.head(20))

# print("\nFeature importance saved")

# print("\n===== PIPELINE COMPLETE =====\n")

# # import pandas as pd
# # import numpy as np
# # from sklearn.model_selection import LeaveOneOut
# # from sklearn.metrics import roc_auc_score
# # from sklearn.feature_selection import VarianceThreshold
# # import xgboost as xgb

# # INPUT_FILE = "ml_ready_dataset.csv"

# # print("\n===== MICROBIOME ML PIPELINE =====\n")

# # # -----------------------------
# # # LOAD DATA
# # # -----------------------------

# # df = pd.read_csv(INPUT_FILE)

# # print("Dataset shape:", df.shape)

# # # rename sample column if needed
# # if df.columns[0] != "sample_id":
# #     df = df.rename(columns={df.columns[0]: "sample_id"})

# # # -----------------------------
# # # LABEL PROCESSING
# # # -----------------------------

# # print("\nLabel distribution:")
# # print(df["label"].value_counts())

# # y = df["label"].replace({
# #     "OSCC":1,
# #     "Control":0
# # })

# # y = pd.to_numeric(y)

# # # -----------------------------
# # # FEATURE MATRIX
# # # -----------------------------

# # X = df.drop(columns=["sample_id","label"])

# # X = X.apply(pd.to_numeric)

# # print("\nInitial feature count:", X.shape[1])

# # # -----------------------------
# # # SPARSITY REPORT
# # # -----------------------------

# # zero_ratio = (X == 0).sum()/len(X)

# # print("Average zero ratio:", round(zero_ratio.mean(),3))

# # sparsity = pd.DataFrame({
# #     "feature":X.columns,
# #     "zero_ratio":zero_ratio
# # })

# # sparsity.to_csv("feature_sparsity.csv",index=False)

# # # -----------------------------
# # # NORMALIZATION
# # # -----------------------------

# # print("\nApplying relative abundance normalization")

# # row_sum = X.sum(axis=1)

# # X = X.div(row_sum, axis=0)

# # # -----------------------------
# # # LOG TRANSFORM
# # # -----------------------------

# # print("Applying log transform")

# # X = np.log10(X + 1e-6)

# # # -----------------------------
# # # CLEAN FEATURE NAMES
# # # -----------------------------

# # X.columns = (
# #     X.columns
# #     .str.replace(r"\[|\]", "", regex=True)
# #     .str.replace(r"<|>", "", regex=True)
# #     .str.replace("-", "_")
# # )

# # # -----------------------------
# # # RARE TAXA FILTER
# # # -----------------------------

# # print("\nFiltering rare taxa")

# # presence = (X > -6).sum(axis=0)

# # threshold = int(0.2 * len(X))

# # X = X.loc[:, presence >= threshold]

# # print("Features after rare filter:", X.shape[1])

# # # -----------------------------
# # # VARIANCE FILTER
# # # -----------------------------

# # print("Applying variance filter")

# # selector = VarianceThreshold(0.0001)

# # X = pd.DataFrame(
# #     selector.fit_transform(X),
# #     columns=X.columns[selector.get_support()]
# # )

# # print("Features after variance filter:", X.shape[1])

# # # -----------------------------
# # # SAVE CLEAN DATA
# # # -----------------------------

# # clean = X.copy()
# # clean["label"] = y

# # clean.to_csv("clean_dataset.csv",index=False)

# # print("\nClean dataset saved")

# # # -----------------------------
# # # CODE UP TO THIS POINT IS FOR DATA PREPARATION AND EXPLORATION
# # # THE REST IS FOR MODEL TRAINING AND BIOMARKER DISCOVERY
# # # -----------------------------
# # from sklearn.feature_selection import mutual_info_classif

# # print("\nSelecting informative features")

# # scores = mutual_info_classif(X, y)

# # score_df = pd.Series(scores, index=X.columns)

# # top_features = score_df.sort_values(ascending=False).head(30).index

# # X = X[top_features]

# # print("Features selected:", len(top_features))

# # # -----------------------------
# # # LOOCV MODEL
# # # -----------------------------

# # print("\nRunning LOOCV model")

# # loo = LeaveOneOut()

# # preds=[]
# # true=[]

# # for train,test in loo.split(X):

# #     X_train=X.iloc[train]
# #     X_test=X.iloc[test]

# #     y_train=y.iloc[train]
# #     y_test=y.iloc[test]

# #     model=xgb.XGBClassifier(
# #         n_estimators=200,
# #         max_depth=3,
# #         learning_rate=0.05,
# #         subsample=0.8,
# #         colsample_bytree=0.8,
# #         eval_metric="logloss"
# #     )

# #     model.fit(X_train,y_train)

# #     p=model.predict_proba(X_test)[:,1]

# #     preds.append(p[0])
# #     true.append(y_test.values[0])

# # auc=roc_auc_score(true,preds)

# # print("\nLOOCV ROC-AUC:",round(auc,3))

# # # -----------------------------
# # # FINAL MODEL
# # # -----------------------------

# # print("\nTraining final model")

# # model=xgb.XGBClassifier()

# # model.fit(X,y)

# # importance=model.feature_importances_

# # imp=pd.DataFrame({
# #     "feature":X.columns,
# #     "importance":importance
# # }).sort_values("importance",ascending=False)

# # imp.to_csv("feature_importance.csv",index=False)

# # print("\nTop 20 microbes:\n")
# # print(imp.head(20))

# # print("\nFeature importance saved")

# # print("\n===== PIPELINE COMPLETE =====\n")