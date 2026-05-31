import pandas as pd
import numpy as np

# Let's read the meta for oscc+opmd vs control to see if the columns are ordered
df = pd.read_csv("/home/vandna/Thesis Project/input files/Genus_results/Genus_oscc+opmd_vs_control_results.csv")
print("Top enriched:", df['Enriched_in'].value_counts())
