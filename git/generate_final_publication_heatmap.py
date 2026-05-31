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

plt.rcParams.update({'figure.max_open_warning': 0, 'font.family': 'sans-serif'})

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
LEFSE_DIR = os.path.join(BASE_DIR, 'input files')
OUT_DIR = os.path.join(BASE_DIR, 'output_final_heatmaps')
os.makedirs(OUT_DIR, exist_ok=True)

FILES = {
    'Phylum': os.path.join(BASE_DIR, 'phylum', 'Phlyum v2.xlsx'),
    'Genus': os.path.join(BASE_DIR, 'Genera', 'Genera-Opmd-oscc name.xlsx'),
    'Species': os.path.join(BASE_DIR, 'species', 'species-opmd-oscc.xlsx'),
}

LABEL_MAP = {
    'CONTROL': 'CONTROL', 'control': 'CONTROL', 'healthy': 'CONTROL', 'normal': 'CONTROL', 'c': 'CONTROL', 'healthly': 'CONTROL',
    'OSCC': 'OSCC', 'oscc': 'OSCC', 'cancer': 'OSCC', 'tumor': 'OSCC', 't': 'OSCC',
    'OPMD': 'OPMD', 'opmd': 'OPMD', 'olp': 'OPMD', 'rau': 'OPMD'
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
    if len(last) > 30: last = last[:27] + "..."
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
    return sname[:15]

def generate_heatmap(fp, level_name):
    print(f"Generating {level_name} heatmap...")
    
    # Get master taxa list from oscc+opmd_vs_control LEfSe results
    csv_path = os.path.join(LEFSE_DIR, f"{level_name}_results", f"{level_name}_oscc+opmd_vs_control_results.csv")
    if not os.path.exists(csv_path):
        print(f"LEfSe results missing: {csv_path}")
        return
        
    lefse_df = pd.read_csv(csv_path)
    sig_taxa = lefse_df[lefse_df['Significant'] == True]
    if len(sig_taxa) == 0:
        sig_taxa = lefse_df.head(25)
    else:
        sig_taxa = sig_taxa.sort_values(by='LDA_score', ascending=False).head(25)
        
    taxa_list = sig_taxa['Taxon'].tolist()
    if not taxa_list: return
    
    wb = openpyxl.load_workbook(fp, read_only=True)
    
    oscc_studies = []
    opmd_studies = []
    
    for sname in wb.sheetnames:
        if sname.lower().startswith('final') or sname == 'Al-Hebshi' or sname == 'PRJDB12280 OPMD-CONTROL':
            continue
            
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
            
        valid_sids, mapped_labs = [], []
        seen = set()
        for sid, l in zip(sids, labs):
            if sid in seen: continue
            seen.add(sid)
            if l is None: continue
            l_lower = str(l).lower()
            if l_lower in LABEL_MAP:
                valid_sids.append(sid)
                mapped_labs.append(LABEL_MAP[l_lower])
                
        if len(valid_sids) < 3: continue
        
        has_control = 'CONTROL' in mapped_labs
        has_oscc = 'OSCC' in mapped_labs
        has_opmd = 'OPMD' in mapped_labs
        
        if not has_control: continue
        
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
        df_study['label'] = mapped_labs
        
        feat_cols = [c for c in df_study.columns if c != 'label']
        X = df_study[feat_cols].values.astype(float)
        X_rel = X / (X.sum(axis=1, keepdims=True) + 1e-10)
        
        mask_c = df_study['label'].values == 'CONTROL'
        
        def compute_stats(mask_d):
            fc_dict = {}
            pval_dict = {}
            for i, taxon in enumerate(feat_cols):
                if taxon not in taxa_list: continue
                mc = X_rel[mask_c, i].mean()
                md = X_rel[mask_d, i].mean()
                
                if mc == 0 and md == 0:
                    fc = 0.0
                    p = 1.0
                else:
                    fc = np.log2((md + 1e-6) / (mc + 1e-6))
                    try:
                        _, p = mannwhitneyu(X_rel[mask_d, i], X_rel[mask_c, i])
                    except: p = 1.0
                fc_dict[taxon] = fc
                pval_dict[taxon] = p
            return fc_dict, pval_dict
            
        if has_oscc:
            fc_dict, pval_dict = compute_stats(df_study['label'].values == 'OSCC')
            oscc_studies.append({'name': format_study_name(sname), 'fc': fc_dict, 'pval': pval_dict})
            
        if has_opmd:
            fc_dict, pval_dict = compute_stats(df_study['label'].values == 'OPMD')
            opmd_studies.append({'name': format_study_name(sname), 'fc': fc_dict, 'pval': pval_dict})
            
    wb.close()
    
    # Sort studies by name just to be consistent, or keep original order
    # Let's keep original list order but grouped
    
    all_rows = oscc_studies + opmd_studies
    if not all_rows: return
    
    fc_matrix = np.zeros((len(all_rows), len(taxa_list)))
    pval_matrix = np.ones((len(all_rows), len(taxa_list)))
    
    for i, study_data in enumerate(all_rows):
        for j, taxon in enumerate(taxa_list):
            fc_matrix[i, j] = study_data['fc'].get(taxon, 0.0)
            pval_matrix[i, j] = study_data['pval'].get(taxon, 1.0)
            
    # Sort taxa by overall OSCC+OPMD enrichment for a clean gradient look
    taxa_scores = fc_matrix.sum(axis=0)
    sort_idx = np.argsort(taxa_scores)[::-1]
    
    fc_matrix = fc_matrix[:, sort_idx]
    pval_matrix = pval_matrix[:, sort_idx]
    taxa_sorted = [clean_taxon_name(taxa_list[i]) for i in sort_idx]
    
    # Create the annot matrix for p-values
    annot_matrix = np.empty_like(fc_matrix, dtype=object)
    for i in range(fc_matrix.shape[0]):
        for j in range(fc_matrix.shape[1]):
            p = pval_matrix[i, j]
            if p < 0.001: annot_matrix[i, j] = '***'
            elif p < 0.01: annot_matrix[i, j] = '**'
            elif p < 0.05: annot_matrix[i, j] = '*'
            else: annot_matrix[i, j] = ''
            
    fig_width = max(12, len(taxa_sorted) * 0.4)
    fig_height = max(6, len(all_rows) * 0.4)
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    
    cmap = sns.color_palette("RdBu_r", as_cmap=True)
    
    sns.heatmap(fc_matrix, cmap=cmap, center=0, ax=ax, vmin=-4, vmax=4,
                annot=annot_matrix, fmt='', annot_kws={'size': 12, 'weight': 'bold'},
                linewidths=0.5, linecolor='#e0e0e0',
                cbar_kws={'label': r'$\log_2$ Fold Change (Disease vs. Control)', 'shrink': 0.8})
                
    # Formatting X and Y axes
    ax.set_xticks(np.arange(len(taxa_sorted)) + 0.5)
    ax.set_xticklabels(taxa_sorted, rotation=45, ha='right', fontsize=11, fontstyle='italic')
    
    study_names = [r['name'] for r in all_rows]
    ax.set_yticks(np.arange(len(study_names)) + 0.5)
    ax.set_yticklabels(study_names, rotation=0, fontsize=11, fontweight='bold')
    
    # Color the Y-axis labels and add the separating line
    for i, label in enumerate(ax.get_yticklabels()):
        if i < len(oscc_studies):
            label.set_color('#b22222') # Dark Red for OSCC
        else:
            label.set_color('#d2691e') # Orange for OPMD
            
    if len(oscc_studies) > 0 and len(opmd_studies) > 0:
        ax.axhline(len(oscc_studies), color='black', lw=2, linestyle='--')
        
    # Legend for study types
    legend_elements = [
        Patch(facecolor='#b22222', label='OSCC Studies'),
        Patch(facecolor='#d2691e', label='OPMD Studies')
    ]
    ax.legend(handles=legend_elements, title='Study Type', bbox_to_anchor=(1.05, 1), loc='upper left')
    
    plt.title(f"{level_name} - Meta-Analysis Consistency Across Studies", pad=20, fontsize=16, fontweight='bold')
    
    plt.tight_layout(pad=1.5)
    out_file = os.path.join(OUT_DIR, f"{level_name.lower()}_combined_publication_heatmap.png")
    plt.savefig(out_file, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved {out_file}")

for level_name in ['Phylum', 'Genus', 'Species']:
    fp = FILES[level_name]
    if os.path.exists(fp):
        generate_heatmap(fp, level_name)
    
print("\nDone! Check output_final_heatmaps/ directory.")
