import pandas as pd, numpy as np, warnings, os
warnings.filterwarnings('ignore')
os.environ['OPENBLAS_NUM_THREADS'] = '4'
os.environ['OMP_NUM_THREADS'] = '4'

from scipy.stats import mannwhitneyu
import openpyxl
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import ListedColormap

plt.rcParams.update({'figure.max_open_warning': 0, 'font.size': 11, 'axes.titlesize': 13})

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, 'output_meta_analysis')
os.makedirs(OUT_DIR, exist_ok=True)

FILES = {
    'Phylum': os.path.join(BASE_DIR, 'phylum', 'Phlyum v2.xlsx'),
    'Genus': os.path.join(BASE_DIR, 'Genera', 'Genera-Opmd-oscc name.xlsx'),
    'Species': os.path.join(BASE_DIR, 'species', 'species-opmd-oscc.xlsx'),
}

LABEL_MAP = {
    'CONTROL': 'HEALTHY', 'Control': 'HEALTHY', 'control': 'HEALTHY',
    'HEALTHY': 'HEALTHY', 'healthy': 'HEALTHY', 'Healthly': 'HEALTHY',
    'healthly': 'HEALTHY', 'NORMAL': 'HEALTHY', 'normal': 'HEALTHY',
    'OSCC': 'OSCC', 'oscc': 'OSCC',
    'CANCER': 'OSCC', 'cancer': 'OSCC',
}

LABEL_KEYWORDS = {'control', 'oscc', 'healthly', 'healthy', 'normal', 'cancer'}

def run_meta_analysis(fp, level_name):
    wb = openpyxl.load_workbook(fp, read_only=True)
    study_results = {}
    all_taxa = set()
    
    for sname in wb.sheetnames:
        if sname.lower().startswith('final'): continue
        try: ws = wb[sname]; rows = list(ws.iter_rows(values_only=True))
        except: continue
        
        label_row_idx = None
        for i in range(min(8, len(rows))):
            vals = [str(v).strip().lower() for v in rows[i] if v is not None]
            if any(v in LABEL_KEYWORDS for v in vals):
                label_row_idx = i
                break
        if label_row_idx is None: continue
        
        sid_row = rows[label_row_idx - 1] if label_row_idx > 0 else rows[0]
        label_row = rows[label_row_idx]
        data_start = label_row_idx + 1
        
        sids, labs = [], []
        for v in sid_row[1:]:
            if v is not None: sids.append(str(v).strip())
        for v in label_row[1:len(sids)+1]:
            labs.append(str(v).strip() if v is not None else None)
            
        valid_sids, valid_labels = [], []
        seen = set()
        for sid, l in zip(sids, labs):
            if sid in seen: continue
            seen.add(sid)
            ml = LABEL_MAP.get(l)
            if ml in ['HEALTHY', 'OSCC']:
                valid_sids.append(sid)
                valid_labels.append(ml)
                
        if len(valid_sids) < 3: continue
        
        # Check if we have BOTH healthy and OSCC in this study
        if 'HEALTHY' not in valid_labels or 'OSCC' not in valid_labels:
            continue
            
        taxa_names, taxa_values = [], []
        for row in rows[data_start:]:
            if not row or row[0] is None: continue
            taxon = str(row[0]).strip()
            if taxon == 'None' or taxon.startswith('#'): continue
            taxa_names.append(taxon)
            
            vals = []
            sid_to_idx = {sid: i for i, sid in enumerate(sids)}
            for sid in valid_sids:
                idx = sid_to_idx[sid]
                v = row[1:len(sids)+1][idx] if idx < len(sids) else None
                try: vals.append(float(v) if v is not None else 0.0)
                except: vals.append(0.0)
            taxa_values.append(vals)
            
        if not taxa_names: continue
        
        # Aggregate duplicates
        df_study = pd.DataFrame(taxa_values, index=taxa_names).T
        df_study = df_study.T.groupby(level=0).sum().T
        df_study['label'] = valid_labels
        
        # Convert to relative abundance
        feat_cols = [c for c in df_study.columns if c != 'label']
        X = df_study[feat_cols].values.astype(float)
        X_rel = X / (X.sum(axis=1, keepdims=True) + 1e-10)
        
        hc = df_study['label'].values == 'HEALTHY'
        dis = df_study['label'].values == 'OSCC'
        
        study_enriched_healthy = []
        study_enriched_oscc = []
        
        for i, taxon in enumerate(feat_cols):
            all_taxa.add(taxon)
            
            # Skip very low abundance
            if X_rel[:, i].mean() < 0.0001: continue
                
            try:
                _, p = mannwhitneyu(X_rel[hc, i], X_rel[dis, i])
                if p < 0.05:
                    mean_hc = X_rel[hc, i].mean()
                    mean_dis = X_rel[dis, i].mean()
                    # Calculate fold change
                    if mean_hc > mean_dis * 1.2: # enriched in healthy
                        study_enriched_healthy.append(taxon)
                    elif mean_dis > mean_hc * 1.2: # enriched in oscc
                        study_enriched_oscc.append(taxon)
            except:
                pass
                
        study_results[sname[:15]] = {
            'healthy': set(study_enriched_healthy),
            'oscc': set(study_enriched_oscc)
        }
        
    wb.close()
    
    if not study_results: return
    
    all_taxa_list = sorted(list(all_taxa))
    studies = sorted(list(study_results.keys()))
    
    # Build matrices (Rows: Taxa, Cols: Studies)
    mat_healthy = np.zeros((len(all_taxa_list), len(studies)))
    mat_oscc = np.zeros((len(all_taxa_list), len(studies)))
    
    for j, study in enumerate(studies):
        for i, taxon in enumerate(all_taxa_list):
            if taxon in study_results[study]['healthy']: mat_healthy[i, j] = 1
            if taxon in study_results[study]['oscc']: mat_oscc[i, j] = 1
            
    # Filter taxa that are significant in at least N studies
    # Adjust N based on level to get a nice plot (~30-50 taxa)
    min_studies = 3 if level_name == 'Species' else 2
    if level_name == 'Phylum': min_studies = 1
    
    keep_idx = (mat_healthy.sum(axis=1) + mat_oscc.sum(axis=1)) >= min_studies
    
    mat_healthy = mat_healthy[keep_idx]
    mat_oscc = mat_oscc[keep_idx]
    taxa_filtered = [all_taxa_list[i] for i, keep in enumerate(keep_idx) if keep]
    
    if len(taxa_filtered) == 0:
        print(f"No consistent taxa found for {level_name}")
        return
        
    # Sort taxa by consistency (staircase pattern)
    # Healthy enriched at top, OSCC enriched at bottom
    score_healthy = mat_healthy.sum(axis=1)
    score_oscc = mat_oscc.sum(axis=1)
    
    # primary sort: is it more healthy enriched or oscc enriched?
    # secondary sort: how many studies?
    sort_scores = []
    for i in range(len(taxa_filtered)):
        if score_healthy[i] >= score_oscc[i]:
            # Positive score for healthy, sort descending
            sort_scores.append(1000 + score_healthy[i] - score_oscc[i]*0.1)
        else:
            # Negative score for OSCC, sort ascending (so they are at bottom)
            sort_scores.append(-1000 - score_oscc[i] + score_healthy[i]*0.1)
            
    sort_idx = np.argsort(sort_scores)[::-1]
    
    mat_healthy = mat_healthy[sort_idx]
    mat_oscc = mat_oscc[sort_idx]
    taxa_sorted = [taxa_filtered[i] for i in sort_idx]
    
    # Sort studies to make the staircase look smooth
    # For healthy matrix, sort columns descending by number of healthy hits
    # For oscc matrix, sort columns descending by number of oscc hits
    study_order_healthy = np.argsort(mat_healthy.sum(axis=0))[::-1]
    study_order_oscc = np.argsort(mat_oscc.sum(axis=0))[::-1]
    
    mat_healthy_sorted = mat_healthy[:, study_order_healthy]
    mat_oscc_sorted = mat_oscc[:, study_order_oscc]
    
    studies_healthy = [studies[i] for i in study_order_healthy]
    studies_oscc = [studies[i] for i in study_order_oscc]
    
    # Combine the two matrices side-by-side
    # We will use 0 for grey, 1 for Green, 2 for Red
    combined_mat = np.zeros((len(taxa_sorted), len(studies) * 2))
    
    # Fill Healthy side (left)
    combined_mat[:, :len(studies)] = mat_healthy_sorted * 1
    # Fill OSCC side (right)
    combined_mat[:, len(studies):] = mat_oscc_sorted * 2
    
    # Plotting
    fig_height = max(6, len(taxa_sorted) * 0.25)
    fig, ax = plt.subplots(figsize=(14, fig_height))
    
    # Custom colormap: 0=lightgrey, 1=forestgreen, 2=firebrick
    cmap = ListedColormap(['#d3d3d3', '#2ca02c', '#d62728'])
    
    # Draw heatmap
    sns.heatmap(combined_mat, cmap=cmap, cbar=False, ax=ax,
                linewidths=0.5, linecolor='white')
                
    # Y-axis labels (Taxa)
    ax.set_yticks(np.arange(len(taxa_sorted)) + 0.5)
    ax.set_yticklabels(taxa_sorted, fontsize=10, fontstyle='italic')
    
    # X-axis labels (Studies)
    all_studies = studies_healthy + studies_oscc
    ax.set_xticks(np.arange(len(all_studies)) + 0.5)
    ax.set_xticklabels(all_studies, rotation=90, fontsize=9)
    
    # Draw separator down the middle
    ax.axvline(len(studies), color='white', lw=3, linestyle='--')
    
    # Add block labels at the top
    ax.text(len(studies)/2, -0.5, "Enriched in HEALTHY", ha='center', va='bottom', 
            fontsize=14, fontweight='bold', color='#2ca02c')
    ax.text(len(studies) + len(studies)/2, -0.5, "Enriched in OSCC", ha='center', va='bottom', 
            fontsize=14, fontweight='bold', color='#d62728')
            
    plt.title(f"{level_name} - Meta-Analysis Consistency Across Studies", pad=30, fontsize=16, fontweight='bold')
    
    plt.tight_layout()
    out_file = os.path.join(OUT_DIR, f"{level_name.lower()}_meta_heatmap.png")
    plt.savefig(out_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved {out_file}")

print("Generating ISME-style Meta-Analysis Heatmaps...")

for level_name in ['Phylum', 'Genus', 'Species']:
    fp = FILES[level_name]
    if not os.path.exists(fp): continue
    print(f"\nProcessing {level_name}...")
    run_meta_analysis(fp, level_name)
    
print("Done! Check output_meta_analysis/ directory.")
