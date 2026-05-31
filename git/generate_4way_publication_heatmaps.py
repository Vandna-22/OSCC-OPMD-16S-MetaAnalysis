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

plt.rcParams.update({'figure.max_open_warning': 0, 'font.family': 'sans-serif'})

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
LEFSE_DIR = os.path.join(BASE_DIR, 'input files')
OUT_DIR = os.path.join(BASE_DIR, 'output_final_heatmaps_4way')
os.makedirs(OUT_DIR, exist_ok=True)

FILES = {
    'Phylum': os.path.join(BASE_DIR, 'phylum', 'Phlyum v2.xlsx'),
    'Genus': os.path.join(BASE_DIR, 'Genera', 'Genera-Opmd-oscc name.xlsx'),
    'Species': os.path.join(BASE_DIR, 'species', 'species-opmd-oscc.xlsx'),
}

LABEL_MAP = {
    'CONTROL': 'CONTROL', 'control': 'CONTROL', 'healthy': 'CONTROL', 'normal': 'CONTROL', 'c': 'CONTROL', 'healthly': 'CONTROL',
    'OSCC': 'OSCC', 'oscc': 'OSCC', 'cancer': 'OSCC', 'tumor': 'OSCC', 't': 'OSCC', 'tissue bioposy': 'OSCC',
    'OPMD': 'OPMD', 'opmd': 'OPMD', 'olp': 'OPMD', 'rau': 'OPMD',
    'swab': 'CONTROL'
}
LABEL_KEYWORDS = set(LABEL_MAP.keys())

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
    if len(last) > 35: last = last[:32] + "..."
    return last

def format_study_name(sname):
    if 'PRJDB12280' in sname: return 'PRJDB12280'
    if 'Chen' in sname: return 'Chen 2021'
    if 'Herreros-Pomares' in sname and '2023' in sname: return 'Herreros 2023'
    if 'Herreros-Pomares' in sname and '2021' in sname: return 'Herreros 2021'
    if 'HM Ju' in sname: return 'Ju 2019'
    if 'Y Li' in sname: return 'Li 2019'
    if 'S li' in sname: return 'Li 2021'
    if 'FY Yu' in sname: return 'Yu 2020'
    if 'X Wang' in sname and '55545' in sname: return 'Wang 2020 (1)'
    if 'X Wang' in sname and '55631' in sname: return 'Wang 2020 (2)'
    if 'L Zhang' in sname: return 'Zhang'
    if 'M Perera' in sname: return 'Perera'
    if 'Srivastava' in sname: return 'Srivastava'
    if 'Herreros' in sname: return 'Herreros'
    if 'Zhou' in sname: return 'Zhou'
    if 'saxena' in sname: return 'Saxena'
    if 'PRJNA1203737' in sname: return 'PRJNA1203737'
    if 'oyeyemi' in sname: return 'Oyeyemi'
    if 'Sawant' in sname: return 'Sawant'
    if 'Granato' in sname: return 'Granato'
    if 'Al-Hebshi' in sname: return 'Al-Hebshi et al.'
    return sname[:15]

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
        sig_taxa = lefse_df.head(25)
    else:
        sig_taxa = sig_taxa.sort_values(by='LDA_score', ascending=False).head(35)
        
    valid_taxa_list = sig_taxa['Taxon'].tolist()
    if not valid_taxa_list: return
        
    wb = openpyxl.load_workbook(fp, read_only=True)
    all_sheetnames = [s for s in wb.sheetnames if not s.lower().startswith('final') and s not in ['Herreros', 'PRJDB12280 OPMD-CONTROL']]
    
    study_results = []
    
    for sname in all_sheetnames:
        study_dict = {'name': format_study_name(sname), 'has_data': False, 'fc': {}, 'pval': {}}
        try: ws = wb[sname]; rows = list(ws.iter_rows(values_only=True))
        except: 
            study_results.append(study_dict)
            continue
        
        label_row_idx = None
        for i in range(min(8, len(rows))):
            vals = [str(v).strip().lower() for v in rows[i] if v is not None]
            if any(v in LABEL_KEYWORDS for v in vals):
                label_row_idx = i
                break
        if label_row_idx is None: 
            study_results.append(study_dict)
            continue
        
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
            if l is None: continue
            l_lower = str(l).lower()
            if l_lower in LABEL_MAP:
                ml = LABEL_MAP[l_lower]
                if group2 == 'OSCC+OPMD' and ml in ['OSCC', 'OPMD']: ml = 'OSCC+OPMD'
                if ml in [group1, group2]:
                    valid_sids.append(sid)
                    valid_labels.append(ml)
                
        if len(valid_sids) < 3 or group1 not in valid_labels or group2 not in valid_labels:
            study_results.append(study_dict)
            continue
            
        study_dict['has_data'] = True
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
            
        if not taxa_names: 
            study_results.append(study_dict)
            continue
        
        df_study = pd.DataFrame(taxa_values, index=taxa_names).T
        df_study = df_study.T.groupby(level=0).sum().T
        df_study['label'] = valid_labels
        
        feat_cols = [c for c in df_study.columns if c != 'label']
        X = df_study[feat_cols].values.astype(float)
        X_rel = X / (X.sum(axis=1, keepdims=True) + 1e-10)
        
        mask_g1 = df_study['label'].values == group1
        mask_g2 = df_study['label'].values == group2
        
        fc_values = {}
        pval_values = {}
        for i, taxon in enumerate(feat_cols):
            if taxon not in valid_taxa_list: continue
            if X_rel[:, i].mean() < 0.0001: 
                fc_values[taxon] = 0.0
                pval_values[taxon] = 1.0
                continue
            
            m1 = X_rel[mask_g1, i].mean()
            m2 = X_rel[mask_g2, i].mean()
            
            if m1 == 0 and m2 == 0:
                fc = 0.0
                p = 1.0
            else:
                fc = np.log2((m2 + 1e-6) / (m1 + 1e-6))
                try:
                    _, p = mannwhitneyu(X_rel[mask_g2, i], X_rel[mask_g1, i])
                except: p = 1.0
                
            fc_values[taxon] = fc
            pval_values[taxon] = p
                
        study_dict['fc'] = fc_values
        study_dict['pval'] = pval_values
        study_results.append(study_dict)
        
    wb.close()
    
    # Format matrix
    fc_matrix = np.zeros((len(study_results), len(valid_taxa_list)))
    pval_matrix = np.ones((len(study_results), len(valid_taxa_list)))
    
    for i, study_data in enumerate(study_results):
        for j, taxon in enumerate(valid_taxa_list):
            fc_matrix[i, j] = study_data['fc'].get(taxon, 0.0)
            pval_matrix[i, j] = study_data['pval'].get(taxon, 1.0)
            
    # Sort taxa by overall enrichment
    taxa_scores = fc_matrix.sum(axis=0)
    sort_idx = np.argsort(taxa_scores)[::-1]
    
    fc_matrix = fc_matrix[:, sort_idx]
    pval_matrix = pval_matrix[:, sort_idx]
    taxa_sorted = [clean_taxon_name(valid_taxa_list[i]) for i in sort_idx]
    
    # Create the annot matrix for p-values
    annot_matrix = np.empty_like(fc_matrix, dtype=object)
    for i in range(fc_matrix.shape[0]):
        for j in range(fc_matrix.shape[1]):
            if not study_results[i]['has_data']:
                annot_matrix[i, j] = ''
                continue
            p = pval_matrix[i, j]
            if p < 0.001: annot_matrix[i, j] = '***'
            elif p < 0.01: annot_matrix[i, j] = '**'
            elif p < 0.05: annot_matrix[i, j] = '*'
            else: annot_matrix[i, j] = ''
            
    # Mask out studies without data by making them completely white/grey
    # We will just plot them. 0.0 will naturally be white in center=0 RdBu_r
    
    fig_width = max(12, len(taxa_sorted) * 0.4)
    fig_height = max(7, len(study_results) * 0.4)
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    
    cmap = sns.color_palette("RdBu_r", as_cmap=True)
    
    sns.heatmap(fc_matrix, cmap=cmap, center=0, ax=ax, vmin=-4, vmax=4,
                annot=annot_matrix, fmt='', annot_kws={'size': 12, 'weight': 'bold'},
                linewidths=0.5, linecolor='#e0e0e0',
                cbar_kws={'label': f'log2 Fold Change ({group2} vs. {group1})', 'shrink': 0.8})
                
    ax.set_xticks(np.arange(len(taxa_sorted)) + 0.5)
    ax.set_xticklabels(taxa_sorted, rotation=45, ha='right', fontsize=11, fontstyle='italic')
    
    study_names = [f"Study {i+1} ({r['name']})" for i, r in enumerate(study_results)]
    
    # Export CSVs for Fold Change and P-values
    df_fc = pd.DataFrame(fc_matrix, index=study_names, columns=taxa_sorted)
    df_pval = pd.DataFrame(pval_matrix, index=study_names, columns=taxa_sorted)
    
    # Create a long-format dataframe that is easy to read
    records = []
    for i, sname in enumerate(study_names):
        for j, taxon in enumerate(taxa_sorted):
            if not study_results[i]['has_data']: continue
            pval = pval_matrix[i, j]
            fc = fc_matrix[i, j]
            sig = '***' if pval < 0.001 else '**' if pval < 0.01 else '*' if pval < 0.05 else 'ns'
            records.append({
                'Study': sname,
                'Taxon': taxon,
                'log2_Fold_Change': fc,
                'MWU_P_Value': pval,
                'Significance': sig
            })
    if records:
        df_records = pd.DataFrame(records)
        df_records.to_csv(os.path.join(OUT_DIR, f"{out_prefix}_stats.csv"), index=False)
    
    ax.set_yticks(np.arange(len(study_names)) + 0.5)
    ax.set_yticklabels(study_names, rotation=0, fontsize=11, fontweight='medium')
    
    plt.title(f"{level_name} - {group1} vs {group2} Meta-Analysis\n(Asterisks denote MWU p<0.05)", pad=20, fontsize=16, fontweight='bold')
    
    plt.tight_layout(pad=1.5)
    out_file = os.path.join(OUT_DIR, f"{out_prefix}.png")
    plt.savefig(out_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved {out_file}")

print("Generating 4-way LEfSe-Validated Heatmaps with new aesthetics...")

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
        out_prefix = f"{level_name.lower()}_{suffix}_publication_heatmap"
        print(f"Running {g1} vs {g2}...")
        run_meta_analysis(fp, level_name, g1, g2, out_prefix)
    
print("\nDone! Check output_final_heatmaps_4way/ directory.")
