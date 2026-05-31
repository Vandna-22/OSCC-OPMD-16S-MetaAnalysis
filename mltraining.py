import pandas as pd
import numpy as np
from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.feature_selection import mutual_info_classif
import xgboost as xgb
import shap
import matplotlib.pyplot as plt

INPUT_FILE = "ml_ready_dataset.csv"

print("Loading cleaned dataset...")

df = pd.read_csv(INPUT_FILE)

# ------------------------------------------------
# 1. Prepare features and labels
# ------------------------------------------------
y = df["label"]
X = df.drop(columns=["label","sample_id"], errors="ignore")

print("Samples:", X.shape[0])
print("Features:", X.shape[1])

# ------------------------------------------------
# 2. Feature selection (important for small datasets)
# ------------------------------------------------
print("Selecting most informative features...")

scores = mutual_info_classif(X, y)

feature_scores = pd.Series(scores, index=X.columns)

top_features = feature_scores.sort_values(ascending=False).head(30).index

X = X[top_features]

print("Selected features:", len(top_features))

# ------------------------------------------------
# 3. Leave-One-Out Cross Validation
# ------------------------------------------------
print("Running LOOCV...")

loo = LeaveOneOut()

predictions = []
true_labels = []

for train_index, test_index in loo.split(X):

    X_train = X.iloc[train_index]
    X_test = X.iloc[test_index]

    y_train = y.iloc[train_index]
    y_test = y.iloc[test_index]

    model = xgb.XGBClassifier(
        n_estimators=200,
        max_depth=3,
        learning_rate=0.05,
        subsample=0.8,
        colsample_bytree=0.8,
        eval_metric="logloss"
    )

    model.fit(X_train, y_train)

    prob = model.predict_proba(X_test)[:,1]

    predictions.append(prob[0])
    true_labels.append(y_test.values[0])

# ------------------------------------------------
# 4. Evaluate performance
# ------------------------------------------------
auc = roc_auc_score(true_labels, predictions)

print("ROC-AUC:", round(auc,3))

# ROC curve
fpr, tpr, _ = roc_curve(true_labels, predictions)

plt.figure()
plt.plot(fpr, tpr, label=f"AUC = {auc:.2f}")
plt.plot([0,1],[0,1],"--")
plt.xlabel("False Positive Rate")
plt.ylabel("True Positive Rate")
plt.title("ROC Curve")
plt.legend()
plt.savefig("roc_curve.png")
plt.close()

print("ROC curve saved: roc_curve.png")

# ------------------------------------------------
# 5. Train final model on full dataset
# ------------------------------------------------
print("Training final model...")

final_model = xgb.XGBClassifier(
    n_estimators=200,
    max_depth=3,
    learning_rate=0.05,
    subsample=0.8,
    colsample_bytree=0.8,
    eval_metric="logloss"
)

final_model.fit(X, y)

# ------------------------------------------------
# 6. SHAP biomarker discovery
# ------------------------------------------------
print("Running SHAP analysis...")

explainer = shap.TreeExplainer(final_model)

shap_values = explainer.shap_values(X)

shap.summary_plot(shap_values, X, show=False)

plt.savefig("shap_summary.png")
plt.close()

print("SHAP plot saved: shap_summary.png")

# ------------------------------------------------
# 7. Feature importance table
# ------------------------------------------------
importance = final_model.feature_importances_

biomarkers = pd.DataFrame({
    "feature": X.columns,
    "importance": importance
}).sort_values("importance", ascending=False)

biomarkers.to_csv("top_biomarkers.csv", index=False)

print("Top biomarkers saved: top_biomarkers.csv")

print("Pipeline complete.")