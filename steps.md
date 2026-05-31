# Microbiome Machine Learning Pipeline

This guide shows how to train a microbiome-based cancer classifier from
an OTU table.

## Step 1 -- Install dependencies

Create a virtual environment (recommended):

    python -m venv venv
    source venv/bin/activate

Install packages:

    pip install -r requirements.txt

------------------------------------------------------------------------

## Step 2 -- Input Data Format

Replace `sample_input.csv` with your own OTU table.

Expected structure:

  OTU_ID                       Sample1   Sample2   Sample3   Sample4
  ---------------------------- --------- --------- --------- ---------
  Group                        OSCC      OSCC      Control   Control
  Streptococcus_infantis       20948     20317     59642     28050
  Haemophilus_parainfluenzae   11073     22741     32346     11026
  Prevotella_melaninogenica    10350     420       24432     27806

Rows = microbes\
Columns = samples

------------------------------------------------------------------------

## Step 3 -- Convert OTU Table to ML Dataset

Machine learning requires:

-   rows = samples
-   columns = microbes

Example script:

``` python
import pandas as pd

df = pd.read_csv("sample_input.csv")

labels = df.iloc[0,1:]
df = df.drop(0)

df = df.set_index("OTU_ID")
df = df.T

df["label"] = labels.values

print(df.head())
```

------------------------------------------------------------------------

## Step 4 -- Normalize Abundance

Relative abundance:

``` python
X = df.drop("label",axis=1)
X = X.div(X.sum(axis=1), axis=0)
```

Log transformation:

``` python
import numpy as np
X = np.log10(X + 1e-6)
```

------------------------------------------------------------------------

## Step 5 -- Train Model

Example with XGBoost:

``` python
from sklearn.model_selection import train_test_split
from sklearn.metrics import roc_auc_score
import xgboost as xgb

y = df["label"].map({"Control":0,"OSCC":1})

X_train,X_test,y_train,y_test = train_test_split(
    X,y,test_size=0.2,stratify=y
)

model = xgb.XGBClassifier()

model.fit(X_train,y_train)

pred = model.predict_proba(X_test)[:,1]

print("ROC AUC:", roc_auc_score(y_test,pred))
```

------------------------------------------------------------------------

## Step 6 -- Explain Model (SHAP)

``` python
import shap

explainer = shap.TreeExplainer(model)

shap_values = explainer.shap_values(X)

shap.summary_plot(shap_values,X)
```

This identifies the most important microbes contributing to cancer
prediction.

------------------------------------------------------------------------

## Step 7 -- Optional Improvements

Recommended research pipeline:

FASTQ\
→ QIIME2\
→ OTU table\
→ normalization\
→ diversity metrics\
→ PICRUSt functional pathways\
→ feature selection\
→ ensemble ML\
→ SHAP interpretation

Expected ROC-AUC for good microbiome classifiers:

0.85 -- 0.95
