import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
import os
import math

def calculate_alpha_diversity(df_counts):
    # df_counts: rows are samples, cols are taxa
    # Observed Features
    observed = (df_counts > 0).sum(axis=1)
    
    # Chao1
    # Chao1 = S_obs + (F1^2)/(2*F2) if F2 > 0 else S_obs + (F1*(F1-1))/2
    F1 = (df_counts == 1).sum(axis=1)
    F2 = (df_counts == 2).sum(axis=1)
    chao1 = pd.Series(index=df_counts.index, dtype=float)
    for idx in df_counts.index:
        f1, f2 = F1[idx], F2[idx]
        if f2 > 0:
            chao1[idx] = observed[idx] + (f1**2)/(2*f2)
        else:
            chao1[idx] = observed[idx] + (f1*(f1-1))/2.0
            
    # Shannon
    # p = counts / sum(counts)
    # Shannon = -sum(p * ln(p))
    row_sums = df_counts.sum(axis=1)
    p = df_counts.div(row_sums, axis=0)
    shannon = -(p * np.log(p.replace(0, np.nan))).sum(axis=1)
    
    # Pielou's Evenness
    # Pielou = Shannon / ln(Observed)
    pielou = shannon / np.log(observed.replace(0, np.nan))
    
    return pd.DataFrame({
        'Observed_Features': observed,
        'Chao1': chao1,
        'Shannon': shannon,
        'Pielou_Evenness': pielou
    })

def pcoa_bray_curtis(df_counts):
    # df_counts: rows are samples, cols are taxa
    # normalize to relative abundance
    row_sums = df_counts.sum(axis=1)
    # avoid div by zero
    row_sums[row_sums == 0] = 1
    p = df_counts.div(row_sums, axis=0)
    
    # Calculate Bray-Curtis distance matrix
    from scipy.spatial.distance import pdist, squareform
    # pdist computes condensed distance matrix
    bc_dist = pdist(p.values, metric='braycurtis')
    bc_mat = squareform(bc_dist)
    
    # PCoA (Eigen decomposition of double-centered distance matrix)
    n = bc_mat.shape[0]
    # Centering matrix
    H = np.eye(n) - np.ones((n, n)) / n
    # Double centering
    B = -0.5 * H.dot(bc_mat ** 2).dot(H)
    # Eigen decomposition
    eigvals, eigvecs = np.linalg.eigh(B)
    # Sort descending
    idx = np.argsort(eigvals)[::-1]
    eigvals = eigvals[idx]
    eigvecs = eigvecs[:, idx]
    
    # Get top 2 principal coordinates
    w = np.where(eigvals > 0)[0]
    if len(w) == 0:
        return np.zeros((n, 2)), [0, 0]
    top_eigvals = eigvals[:2]
    top_eigvecs = eigvecs[:, :2]
    
    # Coordinates = Eigenvectors * sqrt(Eigenvalues)
    coords = top_eigvecs * np.sqrt(top_eigvals)
    explained_variance = top_eigvals / np.sum(eigvals[eigvals > 0])
    return coords, explained_variance

def fdr_correction(p_values):
    """Benjamini-Hochberg FDR."""
    p_values = np.asarray(p_values)
    mask = ~np.isnan(p_values)
    p_vals_valid = p_values[mask]
    
    n = len(p_vals_valid)
    sorted_indices = np.argsort(p_vals_valid)
    sorted_p_vals = p_vals_valid[sorted_indices]
    
    q_vals = np.zeros(n)
    min_q = 1.0
    for i in range(n - 1, -1, -1):
        q = min(1.0, sorted_p_vals[i] * n / (i + 1))
        min_q = min(min_q, q)
        q_vals[i] = min_q
        
    padj_valid = np.zeros(n)
    padj_valid[sorted_indices] = q_vals
    
    padj = np.full(len(p_values), np.nan)
    padj[mask] = padj_valid
    return padj

def map_status(s):
    s = str(s).lower().strip()
    if pd.isna(s) or s == 'nan':
        return None
    if any(x in s for x in ['oscc', 'tumor', 'cancer']):
        return 'oscc'
    if any(x in s for x in ['olp', 'opmd', 'rau']):
        return 'opmd'
    if any(x in s for x in ['health', 'control', 'normal', 'c']):
        return 'control'
    return None

def analyze_differential(df_counts, metadata, group1, group2, out_prefix):
    # group1 vs group2 (e.g. opmd vs control)
    # Keep only samples in group1 or group2
    mask = metadata['Status'].isin([group1, group2])
    sub_counts = df_counts.loc[mask].copy()
    sub_meta = metadata.loc[mask].copy()
    
    # Convert to relative abundance (scaled to 1,000,000 for LEfSe LDA)
    row_sums = sub_counts.sum(axis=1)
    row_sums[row_sums == 0] = 1
    rel_abund = sub_counts.div(row_sums, axis=0) * 1e6
    
    # Filter features that are 0 in all samples
    rel_abund = rel_abund.loc[:, rel_abund.sum(axis=0) > 0]
    
    results = []
    
    g1_samples = sub_meta[sub_meta['Status'] == group1].index
    g2_samples = sub_meta[sub_meta['Status'] == group2].index
    
    if len(g1_samples) == 0 or len(g2_samples) == 0:
        return None
        
    for taxon in rel_abund.columns:
        val1 = rel_abund.loc[g1_samples, taxon]
        val2 = rel_abund.loc[g2_samples, taxon]
        
        # Mann-Whitney U test
        try:
            stat, p = stats.mannwhitneyu(val1, val2, alternative='two-sided')
        except:
            p = 1.0
            
        mean1 = val1.mean()
        mean2 = val2.mean()
        
        # Log2 FC (group1 / group2)
        mean1_pseudo = val1.mean() + 1
        mean2_pseudo = val2.mean() + 1
        log2fc = np.log2(mean1_pseudo / mean2_pseudo)
        
        # LDA score (similar to LEfSe)
        diff = abs(mean1 - mean2)
        lda_score = np.log10(diff) if diff > 1 else 0
        
        enriched = group1 if mean1 > mean2 else group2
        
        results.append({
            'Taxon': taxon,
            'p_value': p,
            'log2FC': log2fc,
            'LDA_score': lda_score,
            'Enriched_in': enriched,
            'Mean_G1': mean1,
            'Mean_G2': mean2
        })
        
    res_df = pd.DataFrame(results)
    res_df['adj_p_value'] = fdr_correction(res_df['p_value'].values)
    
    # Significant mask
    res_df['Significant'] = (res_df['adj_p_value'] < 0.05) & (res_df['LDA_score'] >= 2.0)
    
    res_df['Significant_Label'] = res_df['Significant'].map({True: 'Significant (Adj p < 0.05 & LDA >= 2.0)', False: 'Non-significant'})
    
    # Sort by LDA score
    res_df = res_df.sort_values(by=['Significant', 'LDA_score'], ascending=[False, False])
    res_df.drop(columns=['Significant_Label']).to_csv(f"{out_prefix}_results.csv", index=False)
    
    # 1. Volcano Plot
    plt.figure(figsize=(10, 8))
    sns.scatterplot(data=res_df, x='log2FC', y=-np.log10(res_df['adj_p_value'] + 1e-10), 
                    hue='Significant_Label', palette={'Significant (Adj p < 0.05 & LDA >= 2.0)': 'red', 'Non-significant': 'gray'}, s=50)
    plt.axhline(-np.log10(0.05), color='blue', linestyle='--')
    plt.axvline(0, color='black', linestyle='-')
    plt.title(f"Volcano Plot: {group1} vs {group2}")
    plt.savefig(f"{out_prefix}_volcano.png")
    plt.close()
    
    # 2. LEfSe Plot
    top_lefse = res_df[res_df['Significant']].head(30)
    if not top_lefse.empty:
        plot_df = top_lefse.copy()
        # Make bidirectional: group1 is positive, group2 is negative
        plot_df['plot_LDA'] = plot_df.apply(lambda r: r['LDA_score'] if r['Enriched_in'] == group1 else -r['LDA_score'], axis=1)
        plot_df = plot_df.sort_values('plot_LDA', ascending=False)
        
        plt.figure(figsize=(12, 10))
        # Assign colors based on enrichment
        colors = ['red' if x == group1 else 'green' for x in plot_df['Enriched_in']]
        
        import matplotlib.patches as mpatches
        sns.barplot(data=plot_df, x='plot_LDA', y='Taxon', palette=colors)
        
        # Custom Legend for LEfSe
        red_patch = mpatches.Patch(color='red', label=f'Enriched in {group1}')
        green_patch = mpatches.Patch(color='green', label=f'Enriched in {group2}')
        plt.legend(handles=[red_patch, green_patch], loc='lower right')
        
        plt.title(f"LEfSe LDA Scores (>2.0): {group1} vs {group2} (Bidirectional)")
        plt.xlabel("LDA SCORE (log 10)")
        plt.tight_layout()
        plt.savefig(f"{out_prefix}_lefse.png")
        plt.close()
        
        # 3. Heatmap for top features (Only Disease Enriched)
        # Filter taxa so we ONLY show bacteria enriched in the primary group (group1)
        top_lefse_disease = top_lefse[top_lefse['Enriched_in'] == group1].copy()
        
        # Sort by LDA score
        top_lefse_disease = top_lefse_disease.sort_values('LDA_score', ascending=False)
        top_taxa = top_lefse_disease['Taxon'].tolist()
        
        # If there are no taxa enriched in group1, fallback to original logic
        if len(top_taxa) == 0:
            top_taxa = top_lefse['Taxon'].tolist()
            
        heat_data = rel_abund[top_taxa].copy()
        
        # Z-score normalize across samples for visualization
        heat_data = (heat_data - heat_data.mean()) / (heat_data.std() + 1e-10)
        
        # Sort samples by status and then study
        if 'Study' in sub_meta.columns:
            heat_meta = sub_meta.sort_values(['Status', 'Study'])
        else:
            heat_meta = sub_meta.sort_values('Status')
        heat_data = heat_data.loc[heat_meta.index]
        
        plt.figure(figsize=(16, 12))
        ax = sns.heatmap(heat_data.T, cmap="coolwarm", center=0, vmin=-2.5, vmax=2.5,
                         xticklabels=False, yticklabels=True,
                         cbar_kws={'label': 'Relative Abundance (Z-score)'})
        
        # Find where status changes to draw a vertical line
        statuses = heat_meta['Status'].values
        unique_statuses = []
        change_indices = []
        last_s = None
        for i, s in enumerate(statuses):
            if s != last_s:
                unique_statuses.append(s)
                if i > 0:
                    change_indices.append(i)
                last_s = s
                
        for idx in change_indices:
            pass # Removed vertical line per request

        # Find where study changes to draw a thin vertical line
        if 'Study' in heat_meta.columns:
            studies = heat_meta['Study'].values
            unique_studies_ordered = []
            study_change_indices = []
            last_st = None
            for i, st in enumerate(studies):
                comb = f"{statuses[i]}_{st}"
                if comb != last_st:
                    unique_studies_ordered.append(st)
                    if i > 0 and i not in change_indices:
                        study_change_indices.append(i)
                        # Removed study vertical line per request
                    last_st = comb

            # Add text labels for the studies at the bottom
            all_study_splits = sorted(list(set([0] + change_indices + study_change_indices)))
            for i, (study, idx) in enumerate(zip(unique_studies_ordered, all_study_splits)):
                next_idx = all_study_splits[i+1] if i + 1 < len(all_study_splits) else len(statuses)
                mid_pt = (idx + next_idx) / 2
                ax.text(mid_pt, heat_data.shape[1] + 0.5, study, ha='center', va='top', rotation=90, fontsize=8)
            
            y_status_label = heat_data.shape[1] + (heat_data.shape[1] * 0.15)
        else:
            y_status_label = heat_data.shape[1] + 0.5
            
        # Removed horizontal lines per request
        # Add text labels for the columns
        for i, (status, idx) in enumerate(zip(unique_statuses, [0] + change_indices)):
            next_idx = change_indices[i] if i < len(change_indices) else len(statuses)
            mid_pt = (idx + next_idx) / 2
            ax.text(mid_pt, -0.5, status.upper(), ha='center', va='bottom', fontweight='bold', fontsize=12)
            ax.text(mid_pt, y_status_label, status.upper(), ha='center', va='top', fontweight='bold', fontsize=14)

        title_str = f"Significantly Enriched Biomarkers in {group1.upper()}\n(Red = High Abundance, Blue = Low Abundance)"
        plt.title(title_str, pad=20, fontsize=16, fontweight='bold')
        plt.tight_layout()
        # Add extra padding at bottom if we added study labels
        if 'Study' in heat_meta.columns:
            plt.subplots_adjust(bottom=0.25)
        plt.savefig(f"{out_prefix}_heatmap.png", dpi=300)
        plt.close()
    
    return res_df


def process_file(file_path, level_name, out_dir):
    print(f"Processing {level_name}...")
    xl = pd.ExcelFile(file_path)
    
    all_dfs = []
    for sheet in xl.sheet_names:
        df = xl.parse(sheet)
        if df.empty or df.shape[1] < 2:
            continue
            
        taxa_col = df.columns[0]
        
        # Determine if row 0 is metadata or if columns are metadata
        # We will check row 0 first
        row_0_vals = df.iloc[0, 1:].tolist()
        mapped_row_0 = [map_status(s) for s in row_0_vals]
        
        # If at least some are not None, it's metadata
        if any(x is not None for x in mapped_row_0):
            meta = mapped_row_0
            sample_ids = [f"{sheet}_{c}" for c in df.columns[1:]]
            # Drop row 0 since it's metadata
            df = df.iloc[1:].copy()
        else:
            # Check if columns are metadata
            col_vals = df.columns[1:].tolist()
            mapped_cols = [map_status(s) for s in col_vals]
            meta = mapped_cols
            # We don't have sample names in this case, generate them
            sample_ids = [f"{sheet}_Sample_{i}" for i in range(len(meta))]
        
        # Now drop NaN taxa
        df = df.dropna(subset=[taxa_col])
        df = df[df[taxa_col] != '']
        
        # Extract counts
        counts = df.iloc[:, 1:].copy()
        for col in counts.columns:
            counts[col] = pd.to_numeric(counts[col], errors='coerce').fillna(0)
            
        counts.index = df.iloc[:, 0].values
        
        # Specific fix for Porphyromonas artifact
        if 'Porphyromonas' in counts.index:
            counts = counts.drop('Porphyromonas')
        if '\Porphyromonas' in counts.index:
            counts = counts.rename(index={'\Porphyromonas': 'Porphyromonas'})
            
        # transpose so samples are rows, taxa are columns
        counts = counts.T
        counts.index = sample_ids
        
        # In case there are duplicated taxa in the same sheet, aggregate them
        counts = counts.T.groupby(level=0).sum().T
        
        counts['Status'] = meta
        
        all_dfs.append(counts)
        
    # Combine all sheets
    if not all_dfs:
        return
        
    combined = pd.concat(all_dfs, axis=0, ignore_index=False)
    combined = combined.dropna(subset=['Status'])
    
    meta_df = combined[['Status']].copy()
    meta_df['Study'] = meta_df.index.to_series().apply(lambda x: str(x).split('_')[0])
    counts_df = combined.drop(columns=['Status'])
    counts_df = counts_df.fillna(0)
    
    # Remove duplicate sample names by appending suffix if needed or grouping
    # For meta-analysis, grouping by sample name if they are duplicated
    counts_df = counts_df.groupby(counts_df.index).sum()
    meta_df = meta_df.loc[~meta_df.index.duplicated(keep='first')]
    
    # Align
    counts_df = counts_df.loc[meta_df.index]
    
    os.makedirs(out_dir, exist_ok=True)
    
    # ---------------- Alpha Diversity ----------------
    alpha_df = calculate_alpha_diversity(counts_df)
    alpha_df['Status'] = meta_df['Status'].values
    
    alpha_df.to_csv(os.path.join(out_dir, f"{level_name}_alpha_diversity.csv"))
    
    metrics = ['Observed_Features', 'Chao1', 'Shannon', 'Pielou_Evenness']
    for metric in metrics:
        # Boxplot
        plt.figure(figsize=(8, 6))
        sns.boxplot(data=alpha_df, x='Status', y=metric, order=['control', 'opmd', 'oscc'])
        plt.title(f"{metric} Boxplot")
        plt.savefig(os.path.join(out_dir, f"{level_name}_boxplot_{metric}.png"))
        plt.close()
        
        # Violin plot
        plt.figure(figsize=(8, 6))
        sns.violinplot(data=alpha_df, x='Status', y=metric, order=['control', 'opmd', 'oscc'])
        plt.title(f"{metric} Violin Plot")
        plt.savefig(os.path.join(out_dir, f"{level_name}_violinplot_{metric}.png"))
        plt.close()
        
    # ---------------- Beta Diversity (PCoA) ----------------
    coords, exp_var = pcoa_bray_curtis(counts_df)
    pcoa_df = pd.DataFrame(coords, columns=['PCo1', 'PCo2'], index=counts_df.index)
    pcoa_df['Status'] = meta_df['Status']
    
    plt.figure(figsize=(10, 8))
    sns.scatterplot(data=pcoa_df, x='PCo1', y='PCo2', hue='Status', style='Status', s=100, palette='Dark2')
    plt.title(f"PCoA (Bray-Curtis)\nPCo1: {exp_var[0]:.2%} | PCo2: {exp_var[1]:.2%}")
    # Add convex hulls to make it look professional
    ax = plt.gca()
    for status in pcoa_df['Status'].unique():
        subset = pcoa_df[pcoa_df['Status'] == status]
        if len(subset) >= 3:
            try:
                from scipy.spatial import ConvexHull
                points = subset[['PCo1', 'PCo2']].values
                hull = ConvexHull(points)
                for simplex in hull.simplices:
                    ax.plot(points[simplex, 0], points[simplex, 1], color='gray', alpha=0.5, linestyle='--')
            except: pass
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"{level_name}_pcoa.png"))
    plt.close()
    
    # ---------------- PCA ----------------
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler
    
    # Log(x+1) transformation for PCA
    log_counts = np.log1p(counts_df)
    scaled_counts = StandardScaler().fit_transform(log_counts)
    
    pca = PCA(n_components=2)
    pca_coords = pca.fit_transform(scaled_counts)
    
    pca_df = pd.DataFrame(pca_coords, columns=['PC1', 'PC2'], index=counts_df.index)
    pca_df['Status'] = meta_df['Status']
    
    plt.figure(figsize=(10, 8))
    sns.scatterplot(data=pca_df, x='PC1', y='PC2', hue='Status', style='Status', s=100, palette='Dark2')
    plt.title(f"PCA\nPC1: {pca.explained_variance_ratio_[0]:.2%} | PC2: {pca.explained_variance_ratio_[1]:.2%}")
    # Add convex hulls to make it look professional
    ax = plt.gca()
    for status in pca_df['Status'].unique():
        subset = pca_df[pca_df['Status'] == status]
        if len(subset) >= 3:
            try:
                from scipy.spatial import ConvexHull
                points = subset[['PC1', 'PC2']].values
                hull = ConvexHull(points)
                for simplex in hull.simplices:
                    ax.plot(points[simplex, 0], points[simplex, 1], color='gray', alpha=0.5, linestyle='--')
            except: pass
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"{level_name}_pca.png"))
    plt.close()
    
    # ---------------- Differential Abundance ----------------
    # 1. OPMD vs Control
    res_opmd = analyze_differential(counts_df, meta_df, 'opmd', 'control', os.path.join(out_dir, f"{level_name}_opmd_vs_control"))
    
    # 2. OSCC vs Control
    res_oscc = analyze_differential(counts_df, meta_df, 'oscc', 'control', os.path.join(out_dir, f"{level_name}_oscc_vs_control"))
    
    # 3. OSCC+OPMD vs Control
    meta_combined = meta_df.copy()
    meta_combined['Status'] = meta_combined['Status'].replace({'oscc': 'oscc+opmd', 'opmd': 'oscc+opmd'})
    res_comb = analyze_differential(counts_df, meta_combined, 'oscc+opmd', 'control', os.path.join(out_dir, f"{level_name}_oscc+opmd_vs_control"))
    
    # 4. OPMD vs OSCC
    res_opmd_oscc = analyze_differential(counts_df, meta_df, 'opmd', 'oscc', os.path.join(out_dir, f"{level_name}_opmd_vs_oscc"))
    
    # Find microbes enriched in BOTH OSCC and OPMD compared to control
    if res_opmd is not None and res_oscc is not None:
        sig_opmd = res_opmd[(res_opmd['Significant']) & (res_opmd['Enriched_in'] == 'opmd')]['Taxon'].tolist()
        sig_oscc = res_oscc[(res_oscc['Significant']) & (res_oscc['Enriched_in'] == 'oscc')]['Taxon'].tolist()
        
        common_enriched = list(set(sig_opmd) & set(sig_oscc))
        common_df = pd.DataFrame({'Common_Enriched_Taxa': common_enriched})
        common_df.to_csv(os.path.join(out_dir, f"{level_name}_common_enriched_oscc_opmd.csv"), index=False)
        print(f"Found {len(common_enriched)} common enriched taxa in {level_name}.")

def main():
    base_dir = "/home/vandna/Thesis Project/input files"
    files = {
        'Phylum': 'Phlyum v2.xlsx',
        'Genus': 'Genera-Opmd-oscc name.xlsx',
        'Species': 'species-opmd-oscc.xlsx'
    }
    
    for level, fname in files.items():
        fpath = os.path.join(base_dir, fname)
        if os.path.exists(fpath):
            process_file(fpath, level, os.path.join(base_dir, f"{level}_results"))
            
if __name__ == "__main__":
    main()
