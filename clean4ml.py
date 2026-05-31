import pandas as pd

df = pd.read_csv("Comparative_taxonomy_merged.csv", sep=",")

samples = df.columns[1:-1]

features = []
labels = None

for i,row in df.iterrows():

    if row["#OTU ID"] == "Class":
        labels = row[samples]
        continue

    level = row["Taxonomic_Level"]
    name = row["#OTU ID"]

    feature_name = f"{level}_{name}"

    feature_values = row[samples]

    features.append(
        pd.Series(feature_values.values,
        index=samples,
        name=feature_name)
    )

X = pd.DataFrame(features)

X = X.T

X["label"] = labels.values

print(X.head())

X.to_csv("ml_ready_dataset.csv")