import pandas as pd
import numpy as np
from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import roc_auc_score
from sklearn.feature_selection import VarianceThreshold
import xgboost as xgb

INPUT_FILE = "clean_microbiome_ml_dataset.csv"

print("\n========== MICROBIOME DEBUG PIPELINE ==========\n")

# ------------------------------------------------
# 1. LOAD DATA
# ------------------------------------------------

df = pd.read_csv(INPUT_FILE)

print("Dataset shape:", df.shape)

# fix sample id column
if df.columns[0] in ["", "Unnamed: 0"]:
    df = df.rename(columns={df.columns[0]: "sample_id"})

print("\nColumns detected:", len(df.columns))

# ------------------------------------------------
# 2. LABEL CHECK
# ------------------------------------------------

if "label" not in df.columns:
    raise Exception("Label column missing")

print("\nLabel distribution:")
print(df["label"].value_counts())

# convert label safely
y = pd.to_numeric(df["label"], errors="coerce")

if y.isna().sum() > 0:
    raise Exception("Label conversion failed — NaN detected")

# ------------------------------------------------
# 3. FEATURES
# ------------------------------------------------

X = df.drop(columns=["label","sample_id"], errors="ignore")

print("\nFeature count:", X.shape[1])

# convert to numeric
X = X.apply(pd.to_numeric, errors="coerce")

# missing values
nan_count = X.isna().sum().sum()

print("Total NaN values:", nan_count)

X = X.fillna(0)

# ------------------------------------------------
# 4. SPARSITY CHECK
# ------------------------------------------------

zero_ratio = (X == 0).sum() / len(X)

print("Mean zero ratio:", round(zero_ratio.mean(),3))

sparsity_report = pd.DataFrame({
    "feature": X.columns,
    "zero_ratio": zero_ratio
})

sparsity_report.to_csv("feature_sparsity.csv", index=False)

# ------------------------------------------------
# 5. NORMALIZATION
# ------------------------------------------------

print("\nApplying relative abundance normalization")

row_sum = X.sum(axis=1)

row_sum[row_sum == 0] = 1

X = X.div(row_sum, axis=0)

# ------------------------------------------------
# 6. LOG TRANSFORM
# ------------------------------------------------

print("Applying log10 transform")

X = np.log10(X + 1e-6)

# ------------------------------------------------
# 7. RARE FEATURE FILTER
# ------------------------------------------------

print("\nFiltering rare microbes")

presence = (X > -6).sum(axis=0)

threshold = int(0.2 * len(X))

X = X.loc[:, presence >= threshold]

print("Remaining features after rare filter:", X.shape[1])

# ------------------------------------------------
# 8. VARIANCE FILTER
# ------------------------------------------------

print("\nApplying variance filter")

selector = VarianceThreshold(0.0001)

X = pd.DataFrame(
    selector.fit_transform(X),
    columns=X.columns[selector.get_support()]
)

print("Remaining features after variance filter:", X.shape[1])

# ------------------------------------------------
# 9. SAVE CLEAN DATA
# ------------------------------------------------

clean = X.copy()
clean["label"] = y

clean.to_csv("clean_dataset_debug.csv", index=False)

print("\nClean dataset saved: clean_dataset_debug.csv")

# ------------------------------------------------
# 10. LOOCV MODEL
# ------------------------------------------------

print("\nRunning LOOCV XGBoost model")

loo = LeaveOneOut()

preds = []
true = []

for train_idx, test_idx in loo.split(X):

    X_train = X.iloc[train_idx]
    X_test = X.iloc[test_idx]

    y_train = y.iloc[train_idx]
    y_test = y.iloc[test_idx]

    model = xgb.XGBClassifier(
        n_estimators=100,
        max_depth=3,
        learning_rate=0.05,
        eval_metric="logloss"
    )

    model.fit(X_train, y_train)

    p = model.predict_proba(X_test)[:,1]

    preds.append(p[0])
    true.append(y_test.values[0])

auc = roc_auc_score(true, preds)

print("\nLOOCV ROC-AUC:", round(auc,3))

# ------------------------------------------------
# 11. FINAL MODEL
# ------------------------------------------------

print("\nTraining final model")

model = xgb.XGBClassifier()

model.fit(X, y)

importance = model.feature_importances_

importance_df = pd.DataFrame({
    "feature": X.columns,
    "importance": importance
}).sort_values("importance", ascending=False)

importance_df.to_csv("feature_importance_debug.csv", index=False)

print("\nTop 15 features:\n")

print(importance_df.head(15))

print("\nFeature importance saved: feature_importance_debug.csv")

print("\n========== PIPELINE COMPLETE ==========\n")

# import pandas as pd
# import numpy as np
# from sklearn.model_selection import LeaveOneOut
# from sklearn.metrics import roc_auc_score
# from sklearn.feature_selection import VarianceThreshold
# import xgboost as xgb

# INPUT_FILE = "clean_microbiome_ml_dataset.csv"

# print("========== MICROBIOME PIPELINE DEBUG ==========")

# # ------------------------------------------------
# # 1. LOAD DATA
# # ------------------------------------------------

# df = pd.read_csv(INPUT_FILE)

# print("\nDataset loaded")
# print("Shape:", df.shape)

# # sample id fix
# if df.columns[0] in ["", "Unnamed: 0"]:
#     df = df.rename(columns={df.columns[0]: "sample_id"})

# # ------------------------------------------------
# # 2. LABEL CHECK
# # ------------------------------------------------

# print("\nChecking labels")

# print(df["label"].value_counts())

# # y = df["label"].map({
# #     "Control":0,
# #     "OSCC":1
# # })

# y = df["label"].astype(int)

# X = df.drop(columns=["label","sample_id"], errors="ignore")

# print("Feature count:", X.shape[1])

# # ------------------------------------------------
# # 3. ZERO VALUE CHECK
# # ------------------------------------------------

# print("\nChecking sparsity")

# zero_ratio = (X == 0).sum() / len(X)

# print("Mean zero ratio:", zero_ratio.mean())

# sparsity_report = pd.DataFrame({
#     "feature": X.columns,
#     "zero_ratio": zero_ratio
# })

# sparsity_report.to_csv("feature_sparsity.csv", index=False)

# # ------------------------------------------------
# # 4. RELATIVE ABUNDANCE NORMALIZATION
# # ------------------------------------------------

# print("\nApplying relative abundance normalization")

# # X = X.div(X.sum(axis=1), axis=0)

# row_sum = X.sum(axis=1)

# row_sum[row_sum == 0] = 1

# X = X.div(row_sum, axis=0)

# # ------------------------------------------------
# # 5. LOG TRANSFORM
# # ------------------------------------------------

# print("\nApplying log transform")

# X = np.log10(X + 1e-6)

# # ------------------------------------------------
# # 6. RARE FEATURE FILTER
# # ------------------------------------------------

# print("\nFiltering rare microbes")

# presence = (X > -6).sum(axis=0)

# threshold = int(0.2 * len(X))

# X = X.loc[:, presence >= threshold]

# print("Remaining features after rare filter:", X.shape[1])

# # ------------------------------------------------
# # 7. VARIANCE FILTER
# # ------------------------------------------------

# print("\nApplying variance filter")

# selector = VarianceThreshold(0.0001)

# X = pd.DataFrame(
#     selector.fit_transform(X),
#     columns=X.columns[selector.get_support()]
# )

# print("Remaining features after variance filter:", X.shape[1])

# # save cleaned dataset
# clean = X.copy()
# clean["label"] = y

# clean.to_csv("clean_dataset_debug.csv", index=False)

# print("\nClean dataset saved")

# # ------------------------------------------------
# # 8. LOOCV MODEL
# # ------------------------------------------------

# print("\nRunning LOOCV model")

# loo = LeaveOneOut()

# preds = []
# true = []

# for train_idx, test_idx in loo.split(X):

#     X_train = X.iloc[train_idx]
#     X_test = X.iloc[test_idx]

#     y_train = y.iloc[train_idx]
#     y_test = y.iloc[test_idx]

#     model = xgb.XGBClassifier(
#         n_estimators=100,
#         max_depth=3,
#         learning_rate=0.05,
#         eval_metric="logloss"
#     )

#     model.fit(X_train, y_train)

#     p = model.predict_proba(X_test)[:,1]

#     preds.append(p[0])
#     true.append(y_test.values[0])

# auc = roc_auc_score(true, preds)

# print("\nLOOCV ROC-AUC:", round(auc,3))

# # ------------------------------------------------
# # 9. FEATURE IMPORTANCE
# # ------------------------------------------------

# print("\nTraining final model")

# model = xgb.XGBClassifier()

# model.fit(X, y)

# importance = model.feature_importances_

# importance_df = pd.DataFrame({
#     "feature": X.columns,
#     "importance": importance
# }).sort_values("importance", ascending=False)

# importance_df.to_csv("feature_importance_debug.csv", index=False)

# print("\nTop 10 features:")

# print(importance_df.head(10))

# print("\n========== PIPELINE COMPLETE ==========")