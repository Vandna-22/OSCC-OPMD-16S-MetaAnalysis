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
from matplotlib.patches import Patch

plt.rcParams.update({'figure.max_open_warning': 0, 'font.size': 11, 'axes.titlesize': 13})

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, 'output_heatmaps_clear')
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
    'OPMD': 'OPMD', 'opmd': 'OPMD', 'Opmd': 'OPMD',
    'OLP': 'OPMD', 'olp': 'OPMD',
}

LABEL_KEYWORDS = {'control', 'oscc', 'opmd', 'healthly', 'healthy', 'olp', 'normal', 'cancer', 'disease'}
COLORS = {'HEALTHY': '#2E86AB', 'OSCC': '#F18F01'}

def load_and_combine(fp):
    wb = openpyxl.load_workbook(fp, read_only=True)
    all_rows_list = []
    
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
            if ml in ['HEALTHY', 'OSCC']: # We ONLY want Healthy vs OSCC
                valid_sids.append(sid)
                valid_labels.append(ml)
                
        if len(valid_sids) < 3: continue
        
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
            
        arr = np.array(taxa_values).T
        new_index = [f'{sname[:6]}_{sid}' for sid in valid_sids]
        seen_cols = {}
        dedup_taxa = []
        for tn in taxa_names:
            if tn in seen_cols:
                seen_cols[tn] += 1
                dedup_taxa.append(f'{tn}_{seen_cols[tn]}')
            else:
                seen_cols[tn] = 0
                dedup_taxa.append(tn)
                
        df_study = pd.DataFrame(arr, index=new_index, columns=dedup_taxa)
        df_study['label'] = valid_labels
        df_study['study'] = sname[:40]
        all_rows_list.append(df_study)
    wb.close()
    
    if not all_rows_list: return pd.DataFrame()
    combined = pd.concat(all_rows_list, axis=0, ignore_index=False, join='outer')
    combined = combined.fillna(0)
    combined = combined[~combined.index.duplicated(keep='first')]
    return combined

print("Generating Crystal Clear Heatmaps...")

for level_name in ['Phylum', 'Genus', 'Species']:
    fp = FILES[level_name]
    if not os.path.exists(fp): continue
    print(f"\nProcessing {level_name}...")
    
    df = load_and_combine(fp)
    if len(df) == 0: continue
    
    feat_cols = [c for c in df.columns if c not in ('label', 'study')]
    X = df[feat_cols].values.astype(float)
    X_rel = X / X.sum(axis=1, keepdims=True)
    X_rel = np.nan_to_num(X_rel, 0)
    labels = df['label'].values
    
    # Differential abundance
    hc = labels == 'HEALTHY'
    dis = labels == 'OSCC'
    
    control_enriched = []
    oscc_enriched = []
    
    for i in range(X.shape[1]):
        if hc.sum() == 0 or dis.sum() == 0: break
        # Skip low abundance features entirely to clean up heatmap
        if X_rel[:, i].mean() < 0.0001: continue 
        
        try:
            _, p = mannwhitneyu(X_rel[hc, i], X_rel[dis, i])
            if p < 0.05:
                mean_hc = X_rel[hc, i].mean()
                mean_dis = X_rel[dis, i].mean()
                log2fc = np.log2((mean_hc + 1e-10) / (mean_dis + 1e-10))
                
                # Minimum effect size to be considered a strong biomarker
                if log2fc > 0.5: # Enriched in Control
                    control_enriched.append((i, log2fc, p))
                elif log2fc < -0.5: # Enriched in OSCC
                    oscc_enriched.append((i, log2fc, p))
        except:
            pass
            
    # Sort by absolute fold change descending and take top N for each
    top_n_per_group = 15
    control_enriched = sorted(control_enriched, key=lambda x: x[1], reverse=True)[:top_n_per_group]
    oscc_enriched = sorted(oscc_enriched, key=lambda x: x[1], reverse=False)[:top_n_per_group]
    
    top_indices = [x[0] for x in control_enriched] + [x[0] for x in oscc_enriched]
    
    if not top_indices:
        print(f"No significant biomarkers found for {level_name}")
        continue
        
    # Sort samples: HEALTHY first, then OSCC
    sort_idx = list(np.where(hc)[0]) + list(np.where(dis)[0])
    X_sub = X_rel[sort_idx][:, top_indices]
    labels_sub = labels[sort_idx]
    
    # Z-score normalize
    X_log = np.log(X_sub + 1e-8)
    X_z = (X_log - X_log.mean(axis=0)) / (X_log.std(axis=0) + 1e-10)
    
    # Create the plot
    fig, ax = plt.subplots(figsize=(10, max(8, len(top_indices) * 0.3)))
    
    sns.heatmap(X_z.T, cmap='coolwarm', ax=ax, center=0, vmin=-2.5, vmax=2.5,
                xticklabels=False, yticklabels=False, cbar_kws={'shrink': 0.5, 'label': 'Z-score (Red=High, Blue=Low)'})
                
    # Add separating lines and labels for Y-axis (Taxa)
    ax.axhline(len(control_enriched), color='black', lw=2)
    
    for i, idx in enumerate(top_indices):
        taxon_name = feat_cols[idx]
        if i < len(control_enriched):
            ax.text(-0.5, i + 0.5, taxon_name, ha='right', va='center', fontsize=10, color='darkgreen', fontweight='bold')
        else:
            ax.text(-0.5, i + 0.5, taxon_name, ha='right', va='center', fontsize=10, color='darkred', fontweight='bold')
            
    # Y-axis block labels
    if len(control_enriched) > 0:
        ax.text(X_z.shape[0] + 0.5, len(control_enriched)/2, "Enriched in\nHEALTHY\n(Control)", 
                ha='left', va='center', fontsize=12, fontweight='bold', color='darkgreen', rotation=270)
    if len(oscc_enriched) > 0:
        ax.text(X_z.shape[0] + 0.5, len(control_enriched) + len(oscc_enriched)/2, "Enriched in\nOSCC\n(Cancer)", 
                ha='left', va='center', fontsize=12, fontweight='bold', color='darkred', rotation=270)
                
    # X-axis (Samples) Separation
    hc_count = hc.sum()
    ax.axvline(hc_count, color='black', lw=2)
    ax.text(hc_count/2, len(top_indices) + 0.5, "HEALTHY Samples", ha='center', va='top', fontsize=12, fontweight='bold', color=COLORS['HEALTHY'])
    ax.text(hc_count + dis.sum()/2, len(top_indices) + 0.5, "OSCC Samples", ha='center', va='top', fontsize=12, fontweight='bold', color=COLORS['OSCC'])
    
    plt.title(f"{level_name} - Clear Biomarker Heatmap\n(Red = High Abundance, Blue = Low Abundance)", fontsize=14, fontweight='bold', pad=20)
    plt.tight_layout()
    out_file = os.path.join(OUT_DIR, f"{level_name.lower()}_clear_heatmap.png")
    plt.savefig(out_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved {out_file}")

print("Done! Check output_heatmaps_clear/ directory.")
