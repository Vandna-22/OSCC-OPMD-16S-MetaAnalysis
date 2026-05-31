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
OUT_DIR = os.path.join(BASE_DIR, 'output_combined_heatmaps')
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
    if 'Al-Hebshi' in sname: return 'Al-Hebshi'
    return sname[:15]

def get_lefse_taxa(level_name, group1, group2, top_n=20):
    g1_lower = group1.lower()
    g2_lower = group2.lower()
    if group1 == 'CONTROL':
        csv_name = f"{level_name}_{g2_lower}_vs_control_results.csv"
    else:
        csv_name = f"{level_name}_{g1_lower}_vs_{g2_lower}_results.csv"
        
    csv_path = os.path.join(LEFSE_DIR, f"{level_name}_results", csv_name)
    if not os.path.exists(csv_path): return []
    
    lefse_df = pd.read_csv(csv_path)
    sig_taxa = lefse_df[lefse_df['Significant'] == True]
    if len(sig_taxa) == 0:
        sig_taxa = lefse_df.head(top_n)
    else:
        sig_taxa = sig_taxa.sort_values(by='LDA_score', ascending=False).head(top_n)
    return sig_taxa['Taxon'].tolist()

def run_combined_analysis(fp, level_name):
    comparisons = [
        ('CONTROL', 'OPMD', 'Healthy vs OPMD'),
        ('CONTROL', 'OSCC', 'Healthy vs OSCC'),
        ('CONTROL', 'OSCC+OPMD', 'Healthy vs OSCC+OPMD'),
        ('OPMD', 'OSCC', 'OPMD vs OSCC')
    ]
    
    comp_taxa = {}
    for g1, g2, title in comparisons:
        top_n = 20 if level_name == 'Genus' else (15 if level_name == 'Species' else 25)
        taxa = get_lefse_taxa(level_name, g1, g2, top_n=top_n)
        comp_taxa[(g1, g2)] = taxa
        
    wb = openpyxl.load_workbook(fp, read_only=True)
    all_sheetnames = [s for s in wb.sheetnames if not s.lower().startswith('final') and s not in ['Herreros', 'PRJDB12280 OPMD-CONTROL']]
    study_names = [format_study_name(s) for s in all_sheetnames]
    
    comp_results = {}
    
    for g1, g2, title in comparisons:
        taxa_list = comp_taxa[(g1, g2)]
        if not taxa_list:
            comp_results[(g1, g2)] = None
            continue
            
        fc_matrix = np.zeros((len(all_sheetnames), len(taxa_list)))
        pval_matrix = np.ones((len(all_sheetnames), len(taxa_list)))
        has_data_mask = np.zeros(len(all_sheetnames), dtype=bool)
        
        for idx, sname in enumerate(all_sheetnames):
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
                if l is None: continue
                l_lower = str(l).lower()
                if l_lower in LABEL_MAP:
                    ml = LABEL_MAP[l_lower]
                    if g2 == 'OSCC+OPMD' and ml in ['OSCC', 'OPMD']:
                        ml = 'OSCC+OPMD'
                    if ml in [g1, g2]:
                        valid_sids.append(sid)
                        valid_labels.append(ml)
                    
            if len(valid_sids) < 3 or g1 not in valid_labels or g2 not in valid_labels:
                continue
                
            has_data_mask[idx] = True
            
            taxa_names, taxa_values = [], []
            for row in rows[data_start:]:
                if not row or row[0] is None: continue
                taxon = str(row[0]).strip()
                if taxon == 'None' or taxon.startswith('#'): continue
                taxon = clean_taxon_name(taxon)
                taxa_names.append(taxon)
                vals = []
                sid_to_idx = {}
                for i, sid in enumerate(sids):
                    if sid not in sid_to_idx:
                        sid_to_idx[sid] = i
                for sid in valid_sids:
                    s_idx = sid_to_idx[sid]
                    v = row[1:len(sids)+1][s_idx] if s_idx < len(sids) else None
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
            
            mask_g1 = df_study['label'].values == g1
            mask_g2 = df_study['label'].values == g2
            
            for j, taxon in enumerate(taxa_list):
                if taxon not in feat_cols: continue
                feat_idx = feat_cols.index(taxon)
                
                if X_rel[:, feat_idx].mean() < 0.0001: 
                    fc_matrix[idx, j] = 0.0
                    pval_matrix[idx, j] = 1.0
                    continue
                
                m1 = X_rel[mask_g1, feat_idx].mean()
                m2 = X_rel[mask_g2, feat_idx].mean()
                
                if m1 == 0 and m2 == 0:
                    fc = 0.0
                    p = 1.0
                else:
                    fc = np.log2((m2 + 1e-6) / (m1 + 1e-6))
                    try:
                        _, p = mannwhitneyu(X_rel[mask_g2, feat_idx], X_rel[mask_g1, feat_idx])
                    except: p = 1.0
                    
                fc_matrix[idx, j] = fc
                pval_matrix[idx, j] = p
                
        taxa_scores = fc_matrix.sum(axis=0)
        sort_idx = np.argsort(taxa_scores)[::-1]
        
        fc_matrix = fc_matrix[:, sort_idx]
        pval_matrix = pval_matrix[:, sort_idx]
        taxa_sorted = [clean_taxon_name(taxa_list[i]) for i in sort_idx]
        
        annot_matrix = np.empty_like(fc_matrix, dtype=object)
        for i in range(fc_matrix.shape[0]):
            for j in range(fc_matrix.shape[1]):
                if not has_data_mask[i]:
                    annot_matrix[i, j] = ''
                    continue
                p = pval_matrix[i, j]
                if p < 0.001: annot_matrix[i, j] = '***'
                elif p < 0.01: annot_matrix[i, j] = '**'
                elif p < 0.05: annot_matrix[i, j] = '*'
                else: annot_matrix[i, j] = ''
                
        comp_results[(g1, g2)] = {
            'fc': fc_matrix,
            'pval': pval_matrix,
            'annot': annot_matrix,
            'taxa': taxa_sorted,
            'has_data': has_data_mask,
            'title': title
        }
        
    wb.close()
    
    valid_comps = [c for c in comparisons if (c[:2] in comp_results and comp_results[c[:2]] is not None)]
    n_panels = len(valid_comps)
    if n_panels == 0: return
    
    records = []
    for c in valid_comps:
        res = comp_results[c[:2]]
        fc_mat = res['fc']
        pval_mat = res['pval']
        has_data = res['has_data']
        for i, sname in enumerate(study_names):
            if not has_data[i]: continue
            for j, taxon in enumerate(res['taxa']):
                records.append({
                    'Comparison': res['title'],
                    'Study': sname,
                    'Taxon': taxon,
                    'log2_Fold_Change': fc_mat[i, j],
                    'MWU_P_Value': pval_mat[i, j],
                    'Significance': res['annot'][i, j] if res['annot'][i, j] != '' else 'ns'
                })
    if records:
        df_csv = pd.DataFrame(records)
        csv_file = os.path.join(OUT_DIR, f"{level_name.lower()}_combined_progression_stats.csv")
        df_csv.to_csv(csv_file, index=False)
        print(f"Saved {csv_file}")
    
    widths = [len(comp_results[c[:2]]['taxa']) for c in valid_comps]
    
    fig_width = sum(widths) * 0.45 + 5
    fig_height = max(8, len(study_names) * 0.4)
    
    fig, axes = plt.subplots(1, n_panels, figsize=(fig_width, fig_height), 
                             gridspec_kw={'width_ratios': widths, 'wspace': 0.1}, sharey=True)
    
    if n_panels == 1: axes = [axes]
    
    cmap = sns.color_palette("RdBu_r", as_cmap=True)
    
    for i, c in enumerate(valid_comps):
        res = comp_results[c[:2]]
        ax = axes[i]
        
        fc_plot = res['fc'].copy()
        for row_idx in range(len(study_names)):
            if not res['has_data'][row_idx]:
                fc_plot[row_idx, :] = np.nan
                
        mask_plot = np.isnan(fc_plot)
        ax.set_facecolor('#f5f5f5')
        
        sns.heatmap(fc_plot, cmap=cmap, center=0, ax=ax, vmin=-4, vmax=4,
                    annot=res['annot'], fmt='', annot_kws={'size': 11, 'weight': 'bold'},
                    linewidths=0.5, linecolor='white', cbar=(i == n_panels-1),
                    cbar_kws={'label': 'log2 Fold Change', 'shrink': 0.6, 'pad': 0.02} if i == n_panels-1 else None,
                    mask=mask_plot)
                    
        ax.set_xticks(np.arange(len(res['taxa'])) + 0.5)
        ax.set_xticklabels(res['taxa'], rotation=45, ha='right', fontsize=11, fontstyle='italic')
        ax.set_title(res['title'], pad=15, fontsize=14, fontweight='bold')
        
        if i == 0:
            study_labels = [f"Study {idx+1} ({n})" for idx, n in enumerate(study_names)]
            ax.set_yticks(np.arange(len(study_labels)) + 0.5)
            ax.set_yticklabels(study_labels, rotation=0, fontsize=11, fontweight='medium')
            ax.set_ylabel("Studies", fontsize=12, fontweight='bold')
            ax.tick_params(axis='y', left=False)
        else:
            ax.tick_params(axis='y', left=False)
            
        ax.set_xlabel("Top Significant Taxa", fontsize=12, fontweight='bold', labelpad=10)
        
    plt.suptitle(f"{level_name} Level - Microbiome Shifts Across Disease Stages", fontsize=18, fontweight='bold', y=1.02)
    plt.tight_layout()
    
    out_file = os.path.join(OUT_DIR, f"{level_name.lower()}_combined_progression_heatmap.png")
    plt.savefig(out_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved {out_file}")

print("Generating Combined Progression Heatmaps...")
for level_name in ['Phylum', 'Genus', 'Species']:
    fp = FILES[level_name]
    if os.path.exists(fp):
        print(f"Processing {level_name}...")
        run_combined_analysis(fp, level_name)
print("Done! Check output_combined_heatmaps/ directory.")
