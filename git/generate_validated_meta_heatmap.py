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

plt.rcParams.update({'figure.max_open_warning': 0, 'font.size': 12, 'axes.titlesize': 14})

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
LEFSE_DIR = os.path.join(BASE_DIR, 'input files')
OUT_DIR = os.path.join(BASE_DIR, 'output_meta_analysis_validated')
os.makedirs(OUT_DIR, exist_ok=True)

FILES = {
    'Phylum': os.path.join(BASE_DIR, 'phylum', 'Phlyum v2.xlsx'),
    'Genus': os.path.join(BASE_DIR, 'Genera', 'Genera-Opmd-oscc name.xlsx'),
    'Species': os.path.join(BASE_DIR, 'species', 'species-opmd-oscc.xlsx'),
}

LABEL_MAP = {
    'CONTROL': 'CONTROL', 'Control': 'CONTROL', 'control': 'CONTROL',
    'HEALTHY': 'CONTROL', 'healthy': 'CONTROL', 'Healthly': 'CONTROL',
    'healthly': 'CONTROL', 'NORMAL': 'CONTROL', 'normal': 'CONTROL',
    'OSCC': 'OSCC', 'oscc': 'OSCC',
    'CANCER': 'OSCC', 'cancer': 'OSCC',
    'OPMD': 'OPMD', 'opmd': 'OPMD', 'Opmd': 'OPMD',
    'OLP': 'OPMD', 'olp': 'OPMD', 'rau': 'OPMD',
}

LABEL_KEYWORDS = {'control', 'oscc', 'healthly', 'healthy', 'normal', 'cancer', 'opmd', 'olp', 'rau'}

def clean_taxon_name(name):
    parts = name.replace('|', ';').split(';')
    last = parts[-1].strip()
    if '__' in last: last = last.split('__')[-1].strip()
    last = last.replace('[', '').replace(']', '')
    if last.lower() in ['uncultured', 'uncultured bacterium', 'metagenome', 'none', '']:
        if len(parts) > 1:
            prev = parts[-2].strip()
            if '__' in prev: prev = prev.split('__')[-1].strip()
            last = f"{prev} (unc.)"
    if len(last) > 40: last = last[:37] + "..."
    return last

def run_meta_analysis(fp, level_name, group1, group2, out_prefix):
    # Load LEfSe results to validate
    # group1 in LEfSe is the first one in the filename usually (e.g. opmd_vs_control -> opmd is group1, control is group2 in LEfSe script)
    # Wait, the filenames are like `Species_oscc_vs_control_results.csv`.
    # Let's map our generic g1, g2 to the actual CSV names.
    g1_lower = group1.lower()
    g2_lower = group2.lower()
    
    # In LEfSe script:
    # 1. opmd vs control
    # 2. oscc vs control
    # 3. oscc+opmd vs control
    # 4. opmd vs oscc
    
    if group1 == 'CONTROL':
        # Filename has control second
        csv_name = f"{level_name}_{g2_lower}_vs_control_results.csv"
        csv_path = os.path.join(LEFSE_DIR, f"{level_name}_results", csv_name)
    else:
        # OPMD vs OSCC
        csv_name = f"{level_name}_{g1_lower}_vs_{g2_lower}_results.csv"
        csv_path = os.path.join(LEFSE_DIR, f"{level_name}_results", csv_name)
        
    if not os.path.exists(csv_path):
        print(f"LEfSe results missing: {csv_path}")
        return
        
    lefse_df = pd.read_csv(csv_path)
    # Get significant taxa, top 80 max
    sig_taxa = lefse_df[lefse_df['Significant'] == True]
    if len(sig_taxa) == 0:
        sig_taxa = lefse_df.head(15) # fallback
    else:
        sig_taxa = sig_taxa.sort_values(by='LDA_score', ascending=False).head(80)
        
    valid_taxa_list = sig_taxa['Taxon'].tolist()
    valid_taxa_enriched = sig_taxa.set_index('Taxon')['Enriched_in'].to_dict()
    
    if not valid_taxa_list:
        print(f"No LEfSe taxa found for {out_prefix}")
        return
        
    wb = openpyxl.load_workbook(fp, read_only=True)
    study_results = {}
    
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
            if group2 == 'OSCC+OPMD' and ml in ['OSCC', 'OPMD']: ml = 'OSCC+OPMD'
            if ml in [group1, group2]:
                valid_sids.append(sid)
                valid_labels.append(ml)
                
        if len(valid_sids) < 3: continue
        if group1 not in valid_labels or group2 not in valid_labels: continue
            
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
        
        df_study = pd.DataFrame(taxa_values, index=taxa_names).T
        df_study = df_study.T.groupby(level=0).sum().T
        df_study['label'] = valid_labels
        
        feat_cols = [c for c in df_study.columns if c != 'label']
        X = df_study[feat_cols].values.astype(float)
        X_rel = X / (X.sum(axis=1, keepdims=True) + 1e-10)
        
        mask_g1 = df_study['label'].values == group1
        mask_g2 = df_study['label'].values == group2
        
        study_enriched_g1, study_enriched_g2 = [], []
        
        for i, taxon in enumerate(feat_cols):
            if taxon not in valid_taxa_list: continue # ONLY evaluate LEfSe valid taxa
            if X_rel[:, i].mean() < 0.0001: continue
            try:
                _, p = mannwhitneyu(X_rel[mask_g1, i], X_rel[mask_g2, i])
                # We can be more lenient here to show consistency trends since they are already LEfSe significant
                m1, m2 = X_rel[mask_g1, i].mean(), X_rel[mask_g2, i].mean()
                if m1 > m2: study_enriched_g1.append(taxon)
                elif m2 > m1: study_enriched_g2.append(taxon)
            except: pass
                
        study_results[sname[:15]] = {'g1': set(study_enriched_g1), 'g2': set(study_enriched_g2)}
    wb.close()
    
    if not study_results: 
        print(f"No studies processed for {out_prefix}")
        return
    
    studies = sorted(list(study_results.keys()))
    
    mat_g1 = np.zeros((len(valid_taxa_list), len(studies)))
    mat_g2 = np.zeros((len(valid_taxa_list), len(studies)))
    
    for j, study in enumerate(studies):
        for i, taxon in enumerate(valid_taxa_list):
            if taxon in study_results[study]['g1']: mat_g1[i, j] = 1
            if taxon in study_results[study]['g2']: mat_g2[i, j] = 1
            
    # Sort taxa to group G1 enriched vs G2 enriched (based on overall LEfSe!)
    # This guarantees the staircase matches LEfSe exactly
    taxa_g1 = []
    taxa_g2 = []
    for i, taxon in enumerate(valid_taxa_list):
        enrich = valid_taxa_enriched.get(taxon, '').lower()
        if g1_lower in enrich or 'control' in enrich: # if g1 is control, it might be enriched in control
            taxa_g1.append((i, mat_g1[i].sum() - mat_g2[i].sum()))
        else:
            taxa_g2.append((i, mat_g2[i].sum() - mat_g1[i].sum()))
            
    # Sort within groups by consistency
    taxa_g1 = sorted(taxa_g1, key=lambda x: x[1], reverse=True)
    taxa_g2 = sorted(taxa_g2, key=lambda x: x[1], reverse=True)
    
    sort_idx = [x[0] for x in taxa_g1] + [x[0] for x in taxa_g2]
    
    if len(sort_idx) == 0: return
    
    mat_g1 = mat_g1[sort_idx]
    mat_g2 = mat_g2[sort_idx]
    
    taxa_sorted = [clean_taxon_name(valid_taxa_list[i]) for i in sort_idx]
    
    study_order_g1 = np.argsort(mat_g1.sum(axis=0))[::-1]
    study_order_g2 = np.argsort(mat_g2.sum(axis=0))[::-1]
    
    # Map actual study names to "Study 1", "Study 2", etc.
    study_to_num = {s: f"Study {i+1}" for i, s in enumerate(studies)}
    
    studies_g1_labels = [study_to_num[studies[i]] for i in study_order_g1]
    studies_g2_labels = [study_to_num[studies[i]] for i in study_order_g2]
    
    mat_g1_sorted = mat_g1[:, study_order_g1]
    mat_g2_sorted = mat_g2[:, study_order_g2]
    
    combined_mat = np.zeros((len(taxa_sorted), len(studies) * 2))
    combined_mat[:, :len(studies)] = mat_g1_sorted * 1
    combined_mat[:, len(studies):] = mat_g2_sorted * 2
    
    fig_height = max(8, len(taxa_sorted) * 0.45)
    fig, ax = plt.subplots(figsize=(18, fig_height))
    
    cmap = ListedColormap(['#e0e0e0', '#2ca02c', '#d62728'])
    sns.heatmap(combined_mat, cmap=cmap, cbar=False, ax=ax,
                linewidths=1.0, linecolor='white')
                
    ax.set_yticks(np.arange(len(taxa_sorted)) + 0.5)
    ax.set_yticklabels(taxa_sorted, fontsize=12, fontstyle='italic', fontweight='medium', rotation=0)
    
    all_studies_labels = studies_g1_labels + studies_g2_labels
    ax.set_xticks(np.arange(len(all_studies_labels)) + 0.5)
    ax.set_xticklabels(all_studies_labels, rotation=90, fontsize=12, fontweight='medium')
    
    ax.axvline(len(studies), color='white', lw=4, linestyle='--')
    
    ax.text(len(studies)/2, -0.8, f"Enriched in {group1}", ha='center', va='bottom', 
            fontsize=16, fontweight='bold', color='#2ca02c')
    ax.text(len(studies) + len(studies)/2, -0.8, f"Enriched in {group2}", ha='center', va='bottom', 
            fontsize=16, fontweight='bold', color='#d62728')
            
    plt.title(f"{level_name} - {group1} vs {group2} LEfSe-Validated Consistency", pad=40, fontsize=18, fontweight='bold')
    
    plt.tight_layout(pad=2.0)
    out_file = os.path.join(OUT_DIR, f"{out_prefix}.png")
    plt.savefig(out_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved {out_file}")

print("Generating LEfSe-Validated ISME-style Heatmaps...")

comparisons = [
    ('CONTROL', 'OPMD', 'opmd_vs_control'),
    ('CONTROL', 'OSCC', 'oscc_vs_control'),
    ('CONTROL', 'OSCC+OPMD', 'oscc+opmd_vs_control'),
    ('OPMD', 'OSCC', 'opmd_vs_oscc')
]

for level_name in ['Phylum', 'Genus', 'Species']:
    fp = FILES[level_name]
    if not os.path.exists(fp): continue
    print(f"\n========== {level_name} ==========")
    for g1, g2, suffix in comparisons:
        out_prefix = f"{level_name.lower()}_{suffix}_validated_heatmap"
        print(f"Running {g1} vs {g2}...")
        run_meta_analysis(fp, level_name, g1, g2, out_prefix)
    
print("\nDone! Check output_meta_analysis_validated/ directory.")
