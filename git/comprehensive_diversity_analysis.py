"""
Comprehensive Alpha & Beta Diversity Analysis for Vandna Thesis
Loads multi-sheet xlsx files with HEALTHY, OPMD, OSCC groups
Generates: CSV results, boxplots, violin plots, heatmaps, LEfSe, volcano, PCoA
"""
import pandas as pd, numpy as np, warnings, os, sys
warnings.filterwarnings('ignore')
os.environ['OPENBLAS_NUM_THREADS'] = '4'
os.environ['OMP_NUM_THREADS'] = '4'

from scipy.stats import kruskal, mannwhitneyu
from sklearn.preprocessing import LabelEncoder, StandardScaler
from sklearn.decomposition import PCA
import openpyxl
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

plt.rcParams.update({'figure.max_open_warning': 0, 'font.size': 11, 'axes.titlesize': 13})

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, 'output')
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
COLORS = {'HEALTHY': '#2E86AB', 'OPMD': '#A23B72', 'OSCC': '#F18F01'}
GROUP_ORDER = ['HEALTHY', 'OPMD', 'OSCC']

def sig_star(p):
    if p < 0.001: return '***'
    if p < 0.01: return '**'
    if p < 0.05: return '*'
    return 'ns'

def load_and_combine(fp, level_name):
    wb = openpyxl.load_workbook(fp, read_only=True)
    all_rows_list = []
    study_names = []

    for sname in wb.sheetnames:
        if sname.lower().startswith('final'):
            continue
        try:
            ws = wb[sname]
            rows = list(ws.iter_rows(values_only=True))
        except:
            continue

        label_row_idx = None
        for i in range(min(8, len(rows))):
            vals = [str(v).strip().lower() for v in rows[i] if v is not None]
            if any(v in LABEL_KEYWORDS for v in vals):
                label_row_idx = i
                break
        if label_row_idx is None:
            continue

        sid_row = rows[label_row_idx - 1] if label_row_idx > 0 else rows[0]
        label_row = rows[label_row_idx]
        data_start = label_row_idx + 1

        sids = []
        labs = []
        for v in sid_row[1:]:
            if v is not None:
                sids.append(str(v).strip())
        for v in label_row[1:len(sids)+1]:
            if v is not None:
                labs.append(str(v).strip())
            else:
                labs.append(None)

        valid_sids = []
        valid_labels = []
        seen = set()
        for sid, l in zip(sids, labs):
            if sid in seen:
                continue
            seen.add(sid)
            ml = LABEL_MAP.get(l)
            if ml:
                valid_sids.append(sid)
                valid_labels.append(ml)

        if len(valid_sids) < 3:
            continue

        # Build taxa data
        taxa_names = []
        taxa_values = []
        for row in rows[data_start:]:
            if not row or row[0] is None:
                continue
            taxon = str(row[0]).strip()
            if taxon == 'None' or taxon.startswith('#'):
                continue
            taxa_names.append(taxon)
            vals = []
            sid_to_idx = {sid: i for i, sid in enumerate(sids)}
            for sid in valid_sids:
                idx = sid_to_idx[sid]
                v = row[1:len(sids)+1][idx] if idx < len(sids) else None
                try:
                    vals.append(float(v) if v is not None else 0.0)
                except:
                    vals.append(0.0)
            taxa_values.append(vals)

        # Build DataFrame: samples x taxa (deduplicate columns)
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
        study_names.append(sname[:40])

    wb.close()

    if not all_rows_list:
        return pd.DataFrame()

    combined = pd.concat(all_rows_list, axis=0, ignore_index=False, join='outer')
    combined = combined.fillna(0)
    combined = combined[~combined.index.duplicated(keep='first')]

    print(f'  {level_name}: {combined.shape[0]} samples, {combined.shape[1]-2} taxa, {len(study_names)} studies')
    for k, v in combined['label'].value_counts().items():
        print(f'    {k}: {v}')
    return combined

# ============================================================
# ALPHA DIVERSITY METRICS
# ============================================================
def shannon(counts):
    c = counts[counts > 0]
    if c.sum() == 0: return 0.0
    p = c / c.sum()
    return -np.sum(p * np.log(p))

def chao1(counts):
    obs = np.sum(counts > 0)
    s1 = np.sum(counts == 1)
    s2 = np.sum(counts == 2)
    if s2 > 0: return obs + (s1 ** 2) / (2 * s2)
    if s1 > 0: return obs + s1 * (s1 - 1) / 2
    return float(obs)

def observed_features(counts):
    return float(np.sum(counts > 0))

def pielou(counts):
    h = shannon(counts)
    obs = np.sum(counts > 0)
    if obs <= 1: return 0.0
    h_max = np.log(obs)
    return h / h_max if h_max > 0 else 0.0

def compute_alpha_metrics(df_otu):
    res = {}
    for idx in df_otu.index:
        c = df_otu.loc[idx].values.astype(float)
        if c.ndim > 1:
            c = c.flatten()
        res[idx] = {
            'Shannon': shannon(c),
            'Chao1': chao1(c),
            'Observed Features': observed_features(c),
            "Pielou's Evenness": pielou(c),
        }
    return pd.DataFrame(res).T

# ============================================================
# BETA DIVERSITY
# ============================================================
def bray_curtis(mat):
    n = mat.shape[0]
    dm = np.zeros((n, n))
    for i in range(n):
        for j in range(i+1, n):
            num = np.sum(np.abs(mat[i] - mat[j]))
            den = np.sum(mat[i]) + np.sum(mat[j])
            dm[i, j] = dm[j, i] = num / den if den > 0 else 0
    return dm

def jaccard(mat):
    n = mat.shape[0]
    dm = np.zeros((n, n))
    pres = (mat > 0).astype(float)
    for i in range(n):
        for j in range(i+1, n):
            inter = np.sum((pres[i] > 0) & (pres[j] > 0))
            union = np.sum((pres[i] > 0) | (pres[j] > 0))
            dm[i, j] = dm[j, i] = 1 - (inter / union) if union > 0 else 0
    return dm

def pcoa_from_dm(dm):
    n = dm.shape[0]
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ (dm ** 2) @ J
    eigvals, eigvecs = np.linalg.eigh(B)
    idx = np.argsort(eigvals)[::-1]
    eigvals = eigvals[idx]
    eigvecs = eigvecs[:, idx]
    pos = eigvals > 0
    if pos.sum() < 2:
        return np.zeros((n, 2)), np.array([50.0, 50.0])
    coords = eigvecs[:, pos] * np.sqrt(eigvals[pos])
    var_exp = eigvals[pos] / eigvals.sum() * 100
    return coords[:, :2], var_exp[:2]

# ============================================================
# LOAD DATA
# ============================================================
print('=' * 60)
print('  LOADING DATA')
print('=' * 60)

all_combined = {}
for level_name in ['Phylum', 'Genus', 'Species']:
    fp = FILES[level_name]
    if not os.path.exists(fp):
        print(f'{level_name}: File not found at {fp}')
        continue
    print(f'\nLoading {level_name}...')
    combined = load_and_combine(fp, level_name)
    if len(combined) > 0:
        all_combined[level_name] = combined

print(f'\nLoaded levels: {list(all_combined.keys())}')

# ============================================================
# RUN ALL ANALYSES
# ============================================================
all_results = []

for level_name in ['Phylum', 'Genus', 'Species']:
    if level_name not in all_combined:
        continue

    print(f'\n{"="*70}')
    print(f'  {level_name} ANALYSIS')
    print(f'{"="*70}')

    df = all_combined[level_name]
    feat_cols = [c for c in df.columns if c not in ('label', 'study')]
    labels_arr = df['label'].values
    studies_arr = df['study'].values
    unique_labels = sorted(set(labels_arr))
    n_labels = len(unique_labels)

    print(f'  Groups: {unique_labels}')
    print(f'  Samples: {len(df)}, Features: {len(feat_cols)}')

    # OTU matrix
    X = df[feat_cols].values.astype(float)
    X_rel = X / X.sum(axis=1, keepdims=True)
    X_rel = np.nan_to_num(X_rel, 0)

    # ============================================================
    # ALPHA DIVERSITY
    # ============================================================
    print(f'\n  Alpha Diversity...')
    df_alpha = compute_alpha_metrics(df[feat_cols])
    df_alpha['Group'] = df['label']
    df_alpha['Sample'] = df.index

    metric_names = ['Shannon', 'Chao1', 'Observed Features', "Pielou's Evenness"]

    # Verify metrics are different
    for m in metric_names:
        vals = df_alpha[m].values
        print(f'    {m:20s}: mean={np.mean(vals):.4f}, std={np.std(vals):.4f}, median={np.median(vals):.4f}')

    # Save alpha diversity values
    df_alpha.to_csv(os.path.join(OUT_DIR, f'{level_name.lower()}_alpha_values.csv'))
    print(f'  Alpha diversity saved to CSV')

    # ============================================================
    # BETA DIVERSITY
    # ============================================================
    print(f'  Beta Diversity...')
    bc_dm = bray_curtis(X_rel)
    jac_dm = jaccard(X_rel)
    bc_coords, bc_var = pcoa_from_dm(bc_dm)
    jac_coords, jac_var = pcoa_from_dm(jac_dm)

    # ============================================================
    # STATISTICAL TESTS
    # ============================================================
    print(f'  Statistical Tests...')

    pairwise_combos = [('HEALTHY', 'OPMD'), ('HEALTHY', 'OSCC'), ('OPMD', 'OSCC')]

    for metric in metric_names:
        group_data = {}
        for g in unique_labels:
            group_data[g] = df_alpha[df_alpha['Group'] == g][metric].values.astype(float)

        available_groups = sorted(unique_labels)

        # Kruskal-Wallis (all groups)
        if len(available_groups) >= 2:
            h_stat, kw_p = kruskal(*[group_data[g] for g in available_groups])
            comp = ' vs '.join(available_groups)
            all_results.append({
                'Taxonomic Level': level_name, 'Metric': metric,
                'Test': 'Kruskal-Wallis', 'Comparison': comp,
                'Statistic (H/U)': round(h_stat, 4), 'p-value': round(kw_p, 6),
                'Adjusted p (Bonferroni)': round(min(kw_p * len(metric_names), 1.0), 6),
                'Significance': sig_star(kw_p),
                'Interpretation': 'Overall group difference' if kw_p < 0.05 else 'No overall group difference'
            })

        n_pairwise = sum(1 for a, b in pairwise_combos if a in unique_labels and b in unique_labels)
        total_tests = n_pairwise * len(metric_names)

        for g1, g2 in pairwise_combos:
            if g1 not in unique_labels or g2 not in unique_labels:
                continue
            d1, d2 = group_data[g1], group_data[g2]
            u_stat, mw_p = mannwhitneyu(d1, d2, alternative='two-sided')
            adj_p = min(mw_p * total_tests, 1.0)
            all_results.append({
                'Taxonomic Level': level_name, 'Metric': metric,
                'Test': 'Mann-Whitney U (pairwise)',
                'Comparison': f'{g1} vs {g2}',
                'Statistic (H/U)': round(u_stat, 4), 'p-value': round(mw_p, 6),
                'Adjusted p (Bonferroni)': round(adj_p, 6),
                'Significance': sig_star(mw_p),
                'Interpretation': 'No significant difference' if mw_p >= 0.05 else 'Significant difference'
            })

    # ============================================================
    # ALPHA DIVERSITY PLOTS
    # ============================================================
    print(f'  Generating Alpha Diversity Plots...')

    for plot_type in ['boxplot', 'violin']:
        fig, axes = plt.subplots(2, 2, figsize=(15, 12))
        axes = axes.flatten()

        for idx, metric in enumerate(metric_names):
            ax = axes[idx]
            order = [g for g in GROUP_ORDER if g in unique_labels]

            vals_by_group = []
            for g in order:
                vals_by_group.append(group_data[g])

            if plot_type == 'boxplot':
                bp = ax.boxplot(vals_by_group, positions=range(len(order)), widths=0.5,
                                patch_artist=True, medianprops=dict(color='black', linewidth=1.5))
                for i, g in enumerate(order):
                    bp['boxes'][i].set_facecolor(COLORS.get(g, '#999'))
                    bp['boxes'][i].set_alpha(0.65)
                    jitter = np.random.normal(0, 0.04, len(vals_by_group[i]))
                    ax.scatter(np.full_like(vals_by_group[i], i) + jitter,
                              vals_by_group[i], alpha=0.3, s=8,
                              color=COLORS.get(g, '#999'), edgecolors='none')
            else:
                vp = ax.violinplot(vals_by_group, positions=range(len(order)),
                                   widths=0.6, showmeans=True, showmedians=True)
                for i, g in enumerate(order):
                    vp['bodies'][i].set_facecolor(COLORS.get(g, '#999'))
                    vp['bodies'][i].set_alpha(0.4)
                    jitter = np.random.normal(0, 0.04, len(vals_by_group[i]))
                    ax.scatter(np.full_like(vals_by_group[i], i) + jitter,
                              vals_by_group[i], alpha=0.25, s=7,
                              color=COLORS.get(g, '#999'), edgecolors='none')

            ax.set_xticks(range(len(order)))
            ax.set_xticklabels(order)
            ax.set_ylabel(metric)

            h_stat, kw_p = kruskal(*vals_by_group)
            ax.set_title(f'{metric}\nKW: H={h_stat:.2f}, p={kw_p:.4f} ({sig_star(kw_p)})', fontsize=10)

        plt.suptitle(f'{level_name} - Alpha Diversity ({plot_type.title()})', fontsize=14, fontweight='bold')
        plt.tight_layout()
        plt.savefig(os.path.join(OUT_DIR, f'{level_name.lower()}_alpha_{plot_type}.png'), dpi=200, bbox_inches='tight')
        plt.close()
        print(f'  Saved: {level_name.lower()}_alpha_{plot_type}.png')

    # ============================================================
    # HEATMAP
    # ============================================================
    print(f'  Generating Heatmap...')

    top_n = min(40, X.shape[1])
    mwu_pvals = np.ones(X.shape[1])
    hc = labels_arr == 'HEALTHY'
    for i in range(X.shape[1]):
        non_hc = labels_arr != 'HEALTHY'
        if hc.sum() > 0 and non_hc.sum() > 0:
            try:
                _, p = mannwhitneyu(X[hc, i], X[non_hc, i])
                mwu_pvals[i] = p
            except:
                pass
    
    # Get top features by p-value
    top_idx = np.argsort(mwu_pvals)[:top_n]

    # Sort these top features by Fold Change (HEALTHY vs OSCC) so they group together
    # If OSCC not present, use OPMD
    fc_vals = []
    for i in top_idx:
        mean_hc = X_rel[hc, i].mean() if hc.sum() > 0 else 0
        mean_dis = X_rel[labels_arr == 'OSCC', i].mean() if (labels_arr == 'OSCC').sum() > 0 else 0
        fc = np.log2((mean_hc + 1e-10) / (mean_dis + 1e-10))
        # ONLY keep if fc < 0 (meaning enriched in OSCC)
        if fc < 0:
            fc_vals.append((i, fc))
            
    # Keep only the disease-enriched features (up to top_n)
    fc_vals = sorted(fc_vals, key=lambda x: x[1])[:top_n]
    top_idx = np.array([x[0] for x in fc_vals])
    
    # If none found, fallback to original top_n
    if len(top_idx) == 0:
        top_idx = np.argsort(mwu_pvals)[:top_n]
    
    # Sort top_idx so that they are ordered by fold change
    # Already sorted above

    # Sort samples: HEALTHY, OPMD, OSCC, and within that by Study
    sort_idx = []
    for g in GROUP_ORDER:
        if g in unique_labels:
            group_mask = np.where(labels_arr == g)[0]
            studies_in_group = studies_arr[group_mask]
            sorted_within = group_mask[np.argsort(studies_in_group)]
            sort_idx.extend(sorted_within)
    X_plot = X_rel[sort_idx][:, top_idx]
    labels_sorted = labels_arr[sort_idx]
    studies_sorted = studies_arr[sort_idx]

    # Z-score
    X_log = np.log(X_plot + 1e-8)
    X_z = (X_log - X_log.mean(axis=0)) / (X_log.std(axis=0) + 1e-10)

    fig, axes = plt.subplots(1, 1, figsize=(12, 10))
    heat_comps = [('HEALTHY', 'OSCC')]

    for ax_idx, (g1, g2) in enumerate(heat_comps):
        if g1 == 'ALL':
            mask = np.ones(len(labels_sorted), dtype=bool)
            title = 'All Groups'
        else:
            mask = (labels_sorted == g1) | (labels_sorted == g2)
            title = f'{g1} vs {g2}'

        X_sub = X_z[mask]
        labels_sub = labels_sorted[mask]
        studies_sub = studies_sorted[mask]

        ax = axes
        sns.heatmap(X_sub.T, ax=ax, cmap='coolwarm', cbar=True,
                    xticklabels=False, yticklabels=[feat_cols[i] for i in top_idx], 
                    vmin=-2.5, vmax=2.5, center=0,
                    cbar_kws={'shrink': 0.6})
        ax.set_title(title, fontsize=11)
        
        # Add a vertical line where the group changes
        change_indices = []
        last_s = None
        for i, s in enumerate(labels_sub):
            if s != last_s:
                if i > 0: change_indices.append(i)
                last_s = s
        for idx in change_indices:
            pass # Removed vertical line per request
            
        # Draw study boundaries and text labels
        study_change_indices = []
        unique_studies_sub = []
        last_st = None
        for i, st in enumerate(studies_sub):
            comb = f"{labels_sub[i]}_{st}"
            if comb != last_st:
                unique_studies_sub.append(st)
                if i > 0 and i not in change_indices:
                    study_change_indices.append(i)
                    # Removed study vertical line per request
                last_st = comb
                
        all_splits = sorted(list(set([0] + change_indices + study_change_indices)))
        for i, (study, idx) in enumerate(zip(unique_studies_sub, all_splits)):
            next_idx = all_splits[i+1] if i + 1 < len(all_splits) else len(labels_sub)
            mid_pt = (idx + next_idx) / 2
            ax.text(mid_pt, X_sub.shape[1] + 0.5, study, ha='center', va='top', rotation=90, fontsize=6)

        from matplotlib.patches import Patch
        legend = [Patch(facecolor=COLORS.get(g, '#999'), label=g)
                  for g in unique_labels if g1 == 'ALL' or g in (g1, g2)]
        ax.legend(handles=legend, loc='upper right', fontsize=8)

    plt.suptitle(f'{level_name} - Biomarkers Enriched in OSCC', fontsize=16, fontweight='bold')
    plt.title('(Red = High Abundance, Blue = Low Abundance)', fontsize=12)
    plt.subplots_adjust(bottom=0.25)
    plt.savefig(os.path.join(OUT_DIR, f'{level_name.lower()}_heatmap.png'), dpi=200, bbox_inches='tight')
    plt.close()
    print(f'  Saved: {level_name.lower()}_heatmap.png')

    # ============================================================
    # VOLCANO PLOTS
    # ============================================================
    print(f'  Generating Volcano Plots...')

    fig, axes = plt.subplots(1, 3, figsize=(21, 7))
    for ax_idx, (g1, g2) in enumerate(pairwise_combos):
        ax = axes[ax_idx]
        if g1 not in unique_labels or g2 not in unique_labels:
            ax.text(0.5, 0.5, f'{g1} vs {g2}\nNot available', ha='center', va='center', transform=ax.transAxes)
            continue

        m1 = labels_arr == g1
        m2 = labels_arr == g2
        mean1 = X_rel[m1].mean(axis=0)
        mean2 = X_rel[m2].mean(axis=0)
        log2fc = np.log2((mean1 + 1e-10) / (mean2 + 1e-10))

        pvals = np.ones(X.shape[1])
        for i in range(X.shape[1]):
            try:
                _, p = mannwhitneyu(X_rel[m1, i], X_rel[m2, i], alternative='two-sided')
                pvals[i] = p
            except:
                pass
        neg_log10p = -np.log10(pvals + 1e-300)

        sig_up = (pvals < 0.05) & (log2fc > 0.5)
        sig_down = (pvals < 0.05) & (log2fc < -0.5)
        ns = ~(sig_up | sig_down)

        ax.scatter(log2fc[ns], neg_log10p[ns], c='grey', alpha=0.4, s=5, label=f'NS ({ns.sum()})')
        ax.scatter(log2fc[sig_up], neg_log10p[sig_up], c='red', alpha=0.6, s=8, label=f'Up in {g1} ({sig_up.sum()})')
        ax.scatter(log2fc[sig_down], neg_log10p[sig_down], c='blue', alpha=0.6, s=8, label=f'Up in {g2} ({sig_down.sum()})')

        top5 = np.argsort(pvals)[:5]
        for i in top5:
            ax.annotate(feat_cols[i][:18], (log2fc[i], neg_log10p[i]), fontsize=6, alpha=0.8)

        ax.axhline(-np.log10(0.05), c='grey', ls='--', lw=0.5, alpha=0.5)
        ax.axvline(0.5, c='grey', ls='--', lw=0.5, alpha=0.5)
        ax.axvline(-0.5, c='grey', ls='--', lw=0.5, alpha=0.5)
        ax.set_xlabel('log2(Fold Change)')
        ax.set_ylabel('-log10(p-value)')
        ax.set_title(f'{g1} vs {g2}')
        ax.legend(fontsize=7)

    plt.suptitle(f'{level_name} - Volcano Plots', fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, f'{level_name.lower()}_volcano.png'), dpi=200, bbox_inches='tight')
    plt.close()
    print(f'  Saved: {level_name.lower()}_volcano.png')

    # ============================================================
    # LEFSE PLOTS
    # ============================================================
    print(f'  Generating LEfSe Plots...')

    for g1, g2 in pairwise_combos:
        if g1 not in unique_labels or g2 not in unique_labels:
            continue
        m1 = labels_arr == g1
        m2 = labels_arr == g2
        mask = m1 | m2
        X_sub = X_rel[mask]
        y_sub = np.array([0 if labels_arr[i] == g1 else 1 for i in range(len(labels_arr)) if mask[i]])

        kw_pvals = np.array([kruskal(X_sub[y_sub == 0, i], X_sub[y_sub == 1, i]).pvalue
                             for i in range(X_sub.shape[1])])
        sig_mask = kw_pvals < 0.05
        sig_idx = np.where(sig_mask)[0]

        if len(sig_idx) == 0:
            print(f'    LEfSe {g1} vs {g2}: No significant features')
            continue

        from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
        X_sig = X_sub[:, sig_idx]
        try:
            lda = LDA(n_components=1, solver='eigen', shrinkage='auto')
            lda.fit(X_sig, y_sub)
            lda_scores = lda.coef_[0]
        except Exception as e:
            print(f'    LEfSe {g1} vs {g2}: LDA failed - {e}')
            continue

        order = np.argsort(np.abs(lda_scores))[::-1]
        top_n_lda = min(20, len(order))
        top_order = order[:top_n_lda]

        fig, ax = plt.subplots(figsize=(9, max(5, top_n_lda * 0.35)))
        bar_colors = [COLORS.get(g2, '#F44336') if lda_scores[i] > 0 else COLORS.get(g1, '#4CAF50') for i in top_order]
        y_pos = np.arange(top_n_lda)
        ax.barh(y_pos, lda_scores[top_order], color=bar_colors, alpha=0.7)
        ax.set_yticks(y_pos)
        ax.set_yticklabels([feat_cols[sig_idx[i]][:25] for i in top_order], fontsize=8)
        ax.axvline(0, c='black', lw=0.5)
        ax.set_xlabel('LDA Score (log10)')
        ax.set_title(f'{level_name} - {g1} vs {g2}')

        from matplotlib.patches import Patch
        ax.legend(handles=[
            Patch(color=COLORS.get(g1, '#4CAF50'), label=f'Enriched in {g1}'),
            Patch(color=COLORS.get(g2, '#F44336'), label=f'Enriched in {g2}')
        ], fontsize=8)
        plt.tight_layout()
        plt.savefig(os.path.join(OUT_DIR, f'{level_name.lower()}_lefse_{g1}_vs_{g2}.png'), dpi=200, bbox_inches='tight')
        plt.close()
        print(f'    Saved: {level_name.lower()}_lefse_{g1}_vs_{g2}.png')

    # ============================================================
    # BETA DIVERSITY PCoA
    # ============================================================
    print(f'  Generating Beta Diversity (PCoA) Plots...')

    for dm_name, coords, var_exp in [('Bray-Curtis', bc_coords, bc_var),
                                       ('Jaccard', jac_coords, jac_var)]:
        fig, axes = plt.subplots(1, 2, figsize=(15, 6))

        for plot_idx, (color_by, title) in enumerate([
            (labels_arr, 'By Disease Status'),
            (studies_arr, 'By Study')
        ]):
            ax = axes[plot_idx]

            if title.startswith('By Disease'):
                for g in GROUP_ORDER:
                    if g not in unique_labels: continue
                    mask = labels_arr == g
                    ax.scatter(coords[mask, 0], coords[mask, 1],
                              c=COLORS.get(g, '#999'), s=20, alpha=0.6, label=g,
                              edgecolors='black', linewidth=0.3)
                ax.legend(fontsize=9)
            else:
                uniq = np.unique(color_by)
                if len(uniq) > 1:
                    le = LabelEncoder()
                    color_idx = le.fit_transform(color_by)
                    cmap = plt.cm.tab20(np.linspace(0, 1, min(len(uniq), 20)))
                    for i, u in enumerate(uniq):
                        mask = color_by == u
                        ax.scatter(coords[mask, 0], coords[mask, 1],
                                  c=[cmap[le.transform([u])[0] % 20]], s=12, alpha=0.5,
                                  label=u[:15])

                ax.legend(fontsize=5, ncol=2)

            ax.set_xlabel(f'PCo1 ({var_exp[0]:.1f}%)')
            ax.set_ylabel(f'PCo2 ({var_exp[1]:.1f}%)')
            ax.set_title(title)
            ax.axhline(0, c='grey', lw=0.5, alpha=0.5)
            ax.axvline(0, c='grey', lw=0.5, alpha=0.5)

        plt.suptitle(f'{level_name} - PCoA ({dm_name})', fontsize=14, fontweight='bold')
        plt.tight_layout()
        plt.savefig(os.path.join(OUT_DIR, f'{level_name.lower()}_pcoa_{dm_name.lower().replace(" ", "_")}.png'),
                    dpi=200, bbox_inches='tight')
        plt.close()
        print(f'  Saved: {level_name.lower()}_pcoa_{dm_name.lower().replace(" ", "_")}.png')

    # ============================================================
    # TOP TAXA BAR PLOTS
    # ============================================================
    print(f'  Generating Top Taxa Bar Plots...')

    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    for ax_idx, (g1, g2) in enumerate([pairwise_combos[0], pairwise_combos[1]]):
        ax = axes[ax_idx]
        if g1 not in unique_labels or g2 not in unique_labels:
            continue
        m1 = labels_arr == g1
        m2 = labels_arr == g2
        mean1 = X_rel[m1].mean(axis=0)
        mean2 = X_rel[m2].mean(axis=0)

        mwu_p = np.array([mannwhitneyu(X_rel[m1, i], X_rel[m2, i]).pvalue
                          for i in range(X_rel.shape[1])])
        sig_idx = np.where(mwu_p < 0.05)[0]
        if len(sig_idx) == 0:
            sig_idx = np.argsort(mwu_p)[:5]
        top_idx_comp = sig_idx[np.argsort(np.abs(mean1[sig_idx] - mean2[sig_idx]))[::-1][:10]]

        x = np.arange(len(top_idx_comp))
        w = 0.35
        ax.bar(x - w/2, mean1[top_idx_comp], w, label=g1, color=COLORS.get(g1, '#4CAF50'), alpha=0.7)
        ax.bar(x + w/2, mean2[top_idx_comp], w, label=g2, color=COLORS.get(g2, '#F44336'), alpha=0.7)
        ax.set_xticks(x)
        ax.set_xticklabels([feat_cols[i][:15] for i in top_idx_comp], rotation=45, ha='right', fontsize=8)
        ax.set_ylabel('Mean Relative Abundance')
        ax.set_title(f'{g1} vs {g2} - Top Taxa')
        ax.legend(fontsize=8)

    plt.suptitle(f'{level_name} - Discriminative Taxa', fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, f'{level_name.lower()}_top_taxa_bar.png'), dpi=200, bbox_inches='tight')
    plt.close()
    print(f'  Saved: {level_name.lower()}_top_taxa_bar.png')

# ============================================================
# SAVE RESULTS
# ============================================================
print(f'\n{"="*70}')
print(f'  SAVING RESULTS')
print(f'{"="*70}')

df_results = pd.DataFrame(all_results)

# Fix significance column
def fix_sig(p):
    if p < 0.001: return '***'
    if p < 0.01: return '**'
    if p < 0.05: return '*'
    return 'ns'
df_results['Significance'] = df_results['p-value'].apply(fix_sig)

csv_path = os.path.join(OUT_DIR, 'alpha_diversity_results.csv')
df_results.to_csv(csv_path, index=False)

print(f'\nResults CSV: {csv_path}')
print(f'\n{"="*70}')
print(f'  RESULTS TABLE')
print(f'{"="*70}')
print(df_results.to_string(index=False))

# Summary
print(f'\n{"="*70}')
print(f'  SUMMARY: Significant Results (p < 0.05)')
print(f'{"="*70}')
sig = df_results[df_results['p-value'] < 0.05]
if len(sig) > 0:
    for _, row in sig.iterrows():
        print(f'  {row["Taxonomic Level"]:8s} | {row["Metric"]:20s} | {row["Test"]:25s} | '
              f'{row["Comparison"]:25s} | p={row["p-value"]:.6f} | {row["Significance"]}')
else:
    print('  No significant results found')

print(f'\n{"="*70}')
print(f'  ALL OUTPUT SAVED TO: {OUT_DIR}/')
print(f'{"="*70}')
print(f'  Files:')
for f in sorted(os.listdir(OUT_DIR)):
    print(f'    {f}')
