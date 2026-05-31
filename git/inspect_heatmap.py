import pandas as pd
import numpy as np
import os
import seaborn as sns

# Let's mock what analyze_microbiome does just enough to print the top 3 and bottom 3 of the heat_data

base_dir = "/home/vandna/Thesis Project/input files"
level = "Phylum"
out_dir = os.path.join(base_dir, f"{level}_results")
group1 = 'oscc'
group2 = 'control'
out_prefix = os.path.join(out_dir, f"{level}_{group1}_vs_{group2}")

# we will just load the results file
res_df = pd.read_csv(f"{out_prefix}_results.csv")
top_lefse = res_df[res_df['Significant']].head(30)
top_lefse_sorted = top_lefse.sort_values(by=['Enriched_in', 'LDA_score'], ascending=[True, False])
print("TOP 5 TAXA ORDER (should be Control enriched):")
print(top_lefse_sorted.head(5)[['Taxon', 'Enriched_in']])
print("BOTTOM 5 TAXA ORDER (should be OSCC enriched):")
print(top_lefse_sorted.tail(5)[['Taxon', 'Enriched_in']])
