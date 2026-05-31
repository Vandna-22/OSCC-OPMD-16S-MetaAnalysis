import pandas as pd, numpy as np, warnings, os
warnings.filterwarnings('ignore')
os.environ['OPENBLAS_NUM_THREADS'] = '4'
os.environ['OMP_NUM_THREADS'] = '4'

import openpyxl
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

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
    'CANCER': 'OSCC', 'cancer': 'OSCC', 'TUMOR': 'OSCC', 'tumor': 'OSCC', 'T': 'OSCC', 't': 'OSCC',
    'OPMD': 'OPMD', 'opmd': 'OPMD', 'Opmd': 'OPMD',
    'OLP': 'OPMD', 'olp': 'OPMD', 'rau': 'OPMD',
    'C': 'CONTROL', 'c': 'CONTROL',
}

LABEL_KEYWORDS = {'control', 'oscc', 'healthly', 'healthy', 'normal', 'cancer', 'opmd', 'olp', 'rau', 'tumor', 'c', 't'}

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
    g1_lower = group1.lower()
    g2_lower = group2.lower()
    
    if group1 == 'CONTROL':
        csv_name = f"{level_name}_{g2_lower}_vs_control_results.csv"
        csv_path = os.path.join(LEFSE_DIR, f"{level_name}_results", csv_name)
    else:
        csv_name = f"{level_name}_{g1_lower}_vs_{g2_lower}_results.csv"
        csv_path = os.path.join(LEFSE_DIR, f"{level_name}_results", csv_name)
        
    if not os.path.exists(csv_path):
        return
        
    lefse_df = pd.read_csv(csv_path)
    sig_taxa = lefse_df[lefse_df['Significant'] == True]
    if len(sig_taxa) == 0:
        sig_taxa = lefse_df.head(15)
    else:
        sig_taxa = sig_taxa.sort_values(by='LDA_score', ascending=False).head(80)
        
    valid_taxa_list = sig_taxa['Taxon'].tolist()
    valid_taxa_enriched = sig_taxa.set_index('Taxon')['Enriched_in'].to_dict()
    
    if not valid_taxa_list: return
        
    wb = openpyxl.load_workbook(fp, read_only=True)
    all_sheetnames = [s for s in wb.sheetnames if not s.lower().startswith('final') and s not in ['Al-Hebshi', 'PRJDB12280 OPMD-CONTROL']]
    
    study_fc_dict = {sname: {} for sname in all_sheetnames}
    
    for sname in all_sheetnames:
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
                
        # If the study does not have both groups for THIS comparison, 
        # it will just have 0 fold change for all taxa (greyed out).
        if len(valid_sids) < 3 or group1 not in valid_labels or group2 not in valid_labels: 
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
        
        df_study = pd.DataFrame(taxa_values, index=taxa_names).T
        df_study = df_study.T.groupby(level=0).sum().T
        df_study['label'] = valid_labels
        
        feat_cols = [c for c in df_study.columns if c != 'label']
        X = df_study[feat_cols].values.astype(float)
        X_rel = X / (X.sum(axis=1, keepdims=True) + 1e-10)
        
        mask_g1 = df_study['label'].values == group1
        mask_g2 = df_study['label'].values == group2
        
        fc_values = {}
        for i, taxon in enumerate(feat_cols):
            if taxon not in valid_taxa_list: continue
            if X_rel[:, i].mean() < 0.0001: 
                fc_values[taxon] = 0.0
                continue
            
            m1 = X_rel[mask_g1, i].mean()
            m2 = X_rel[mask_g2, i].mean()
            
            if m1 == 0 and m2 == 0:
                fc = 0.0
            else:
                fc = np.log2((m2 + 1e-6) / (m1 + 1e-6))
                
            fc_values[taxon] = fc
                
        study_fc_dict[sname] = fc_values
    wb.close()
    
    studies = all_sheetnames
    
    fc_matrix = np.zeros((len(valid_taxa_list), len(studies)))
    for j, study in enumerate(studies):
        for i, taxon in enumerate(valid_taxa_list):
            fc_matrix[i, j] = study_fc_dict[study].get(taxon, 0.0)
            
    taxa_scores = []
    for i, taxon in enumerate(valid_taxa_list):
        enrich = valid_taxa_enriched.get(taxon, '').lower()
        if g1_lower in enrich or 'control' in enrich:
            taxa_scores.append((i, fc_matrix[i].sum() - 1000))
        else:
            taxa_scores.append((i, fc_matrix[i].sum() + 1000))
            
    sort_idx = [x[0] for x in sorted(taxa_scores, key=lambda x: x[1])]
    
    if len(sort_idx) == 0: return
    
    fc_matrix = fc_matrix[sort_idx]
    taxa_sorted = [clean_taxon_name(valid_taxa_list[i]) for i in sort_idx]
    
    # Strictly label all studies as "Study 1", "Study 2" to exactly "Study 20" (or 22).
    study_labels = [f"Study {i+1}" for i in range(len(studies))]
    
    fig_height = max(8, len(taxa_sorted) * 0.3)
    fig, ax = plt.subplots(figsize=(12, fig_height))
    
    cmap = sns.diverging_palette(130, 10, as_cmap=True)
    
    sns.heatmap(fc_matrix, cmap=cmap, center=0, ax=ax,
                linewidths=0.0, cbar_kws={'label': f'Log2 Fold Change\n(Green = {group1}, Red = {group2})'})
                
    ax.set_yticks(np.arange(len(taxa_sorted)) + 0.5)
    ax.set_yticklabels(taxa_sorted, fontsize=12, fontstyle='italic', fontweight='medium', rotation=0)
    
    ax.set_xticks(np.arange(len(study_labels)) + 0.5)
    ax.set_xticklabels(study_labels, rotation=90, fontsize=12, fontweight='medium')
    
    plt.title(f"{level_name} - {group1} vs {group2} Meta-Analysis\n(Continuous Log2 Fold Change Gradient)", pad=20, fontsize=16, fontweight='bold')
    
    plt.tight_layout(pad=2.0)
    out_file = os.path.join(OUT_DIR, f"{out_prefix}.png")
    plt.savefig(out_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved {out_file}")

print("Generating Continuous Gradient LEfSe-Validated Heatmaps...")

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
