import pandas as pd, numpy as np, os, warnings
import openpyxl
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, 'output_barplots')
os.makedirs(OUT_DIR, exist_ok=True)

FILES = {
    'Phylum': os.path.join(BASE_DIR, 'phylum', 'Phlyum v2.xlsx'),
    'Genus': os.path.join(BASE_DIR, 'Genera', 'Genera-Opmd-oscc name.xlsx'),
    'Species': os.path.join(BASE_DIR, 'species', 'species-opmd-oscc.xlsx')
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

def generate_stacked_barplot(level_name, fp, top_n=10):
    wb = openpyxl.load_workbook(fp, read_only=True)
    all_sheetnames = [s for s in wb.sheetnames if not s.lower().startswith('final') and s not in ['Herreros', 'PRJDB12280 OPMD-CONTROL']]
    
    all_taxa_set = set()
    study_data = []
    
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
            if l is None: continue
            l_lower = str(l).lower()
            if l_lower in LABEL_MAP:
                valid_sids.append(sid)
                valid_labels.append(LABEL_MAP[l_lower])
                
        if len(valid_sids) < 3: continue
        
        taxa_names, taxa_values = [], []
        sid_to_idx = {}
        for i, sid in enumerate(sids):
            if sid not in sid_to_idx:
                sid_to_idx[sid] = i
                
        for row in rows[data_start:]:
            if not row or row[0] is None: continue
            taxon = str(row[0]).strip()
            if taxon == 'None' or taxon.startswith('#'): continue
            taxon = clean_taxon_name(taxon)
            
            vals = []
            for sid in valid_sids:
                s_idx = sid_to_idx[sid]
                v = row[1:len(sids)+1][s_idx] if s_idx < len(sids) else None
                try: vals.append(float(v) if v is not None else 0.0)
                except: vals.append(0.0)
            taxa_names.append(taxon)
            taxa_values.append(vals)
            
        if not taxa_names: continue
        
        df_study = pd.DataFrame(taxa_values, index=taxa_names).T
        df_study = df_study.T.groupby(level=0).sum().T
        df_study['label'] = valid_labels
        
        feat_cols = [c for c in df_study.columns if c != 'label']
        if not feat_cols: continue
        
        X = df_study[feat_cols].values.astype(float)
        X_rel = X / (X.sum(axis=1, keepdims=True) + 1e-10)
        df_rel = pd.DataFrame(X_rel, columns=feat_cols)
        df_rel['label'] = valid_labels
        
        # Mean relative abundance for each group in THIS study
        study_means = df_rel.groupby('label').mean()
        study_data.append(study_means)
        all_taxa_set.update(feat_cols)
        
    wb.close()
    
    if not study_data: return
    
    all_taxa_list = list(all_taxa_set)
    group_vectors = {'CONTROL': [], 'OPMD': [], 'OSCC': []}
    
    for sm in study_data:
        for grp in ['CONTROL', 'OPMD', 'OSCC']:
            if grp in sm.index:
                vec = []
                for t in all_taxa_list:
                    if t in sm.columns:
                        vec.append(sm.loc[grp, t])
                    else:
                        vec.append(0.0)
                group_vectors[grp].append(vec)
                
    avg_profiles = {}
    for grp in ['CONTROL', 'OPMD', 'OSCC']:
        if group_vectors[grp]:
            avg_profiles[grp] = np.mean(group_vectors[grp], axis=0)
        else:
            avg_profiles[grp] = np.zeros(len(all_taxa_list))
            
    df_avg = pd.DataFrame(avg_profiles, index=all_taxa_list)
    df_avg['overall_mean'] = df_avg[['CONTROL', 'OPMD', 'OSCC']].mean(axis=1)
    df_avg = df_avg.sort_values(by='overall_mean', ascending=False)
    
    top_taxa = df_avg.head(top_n).index.tolist()
    
    plot_data = df_avg[['CONTROL', 'OPMD', 'OSCC']].copy()
    plot_data.loc['Other'] = plot_data.loc[~plot_data.index.isin(top_taxa)].sum()
    plot_data = plot_data.loc[top_taxa + ['Other']]
    
    plot_data = plot_data / plot_data.sum() * 100.0
    
    # Plotting
    fig, ax = plt.subplots(figsize=(9, 10))
    groups = ['CONTROL', 'OPMD', 'OSCC']
    labels = ['Control', 'OPMD\n(Pre-Cancer)', 'OSCC\n(Cancer)']
    
    colors = list(plt.cm.tab20.colors)
    if len(plot_data) <= len(colors):
        colors = colors[:len(plot_data)-1]
    else:
        # Fallback if somehow more than 20 colors are needed
        colors = colors * (len(plot_data) // len(colors) + 1)
        colors = colors[:len(plot_data)-1]
        
    colors.append('#D3D3D3') # Grey for 'Other'
    
    bottoms = np.zeros(len(groups))
    for i, taxon in enumerate(plot_data.index):
        values = plot_data.loc[taxon, groups].values
        ax.bar(labels, values, bottom=bottoms, label=taxon, color=colors[i], edgecolor='white', width=0.6)
        bottoms += values
        
    ax.set_ylabel('Relative Abundance (%)', fontsize=14, fontweight='bold')
    ax.set_title(f'Overall {level_name} Composition Across Disease Stages', fontsize=16, fontweight='bold', pad=20)
    
    ax.tick_params(axis='x', labelsize=12)
    ax.tick_params(axis='y', labelsize=12)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_ylim(0, 100)
    
    handles, legend_labels = ax.get_legend_handles_labels()
    legend_title = f'Top {level_name}' if level_name.lower() == 'species' else f'Top {level_name}s'
    ax.legend(reversed(handles), reversed(legend_labels), title=legend_title, 
              bbox_to_anchor=(1.05, 1), loc='upper left', fontsize=11, title_fontsize=12, frameon=False)
              
    plt.tight_layout()
    out_file = os.path.join(OUT_DIR, f"{level_name.lower()}_stacked_abundance.png")
    plt.savefig(out_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    plot_data.to_csv(os.path.join(OUT_DIR, f"{level_name.lower()}_stacked_abundance_data.csv"))
    print(f"Saved {out_file}")

print("Generating Stacked Bar Plots...")
for level, top_n in [('Phylum', 10), ('Genus', 15), ('Species', 15)]:
    fp = FILES[level]
    if os.path.exists(fp):
        print(f"Processing {level}...")
        generate_stacked_barplot(level, fp, top_n)
print("Done! Check output_barplots/ directory.")
