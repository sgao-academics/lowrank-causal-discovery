# -*- coding: utf-8 -*-
"""
Step 14c -- robustness of the pathway-class contrast found in 14b.

Two confounds a referee will raise immediately:

1.  Promiscuity.  Signalling drugs are more often multi-kinase; a class effect could
    just be "more targets = more ways to bite".  Test: does the number of annotated
    targets predict rho, and does the class contrast survive stratification on it?

2.  Lineage.  Core score is not lineage-neutral (the programme is epithelial and
    immune).  Test: recompute every drug's rho *within* lineage (stratified
    Spearman on within-lineage ranks) and redo the class contrast on that.

Writes analysis/validation_outputs/step14c_*.txt / .json
"""
import os, sys, json
import numpy as np
import pandas as pd
from scipy import stats

sys.stdout.reconfigure(encoding='utf-8')

ROOT = r'D:\NO.1'
DEP = os.path.join(ROOT, 'cancer_application', 'data', 'depmap')
GDS = os.path.join(ROOT, 'cancer_application', 'data', 'gdsc')
OUTD = r'C:\Users\高帅东\Desktop\JGenet_OralCancer_Submission\analysis\validation_outputs'
CORE = ['STAT1', 'JUN', 'FOSL1', 'RELA', 'CXCL8', 'CXCL10', 'MMP9', 'PTGS2', 'E2F1', 'ETS1']
RNG = np.random.default_rng(1414)
out, res = [], {}


def say(*a):
    s = ' '.join(str(x) for x in a)
    out.append(s)
    print(s, flush=True)


EXPR = os.path.join(DEP, 'OmicsExpressionProteinCodingGenesTPMLogp1.csv')
hdr = open(EXPR, encoding='utf-8', errors='ignore').readline().rstrip('\n').split(',')


def col_of(g):
    for i, c in enumerate(hdr):
        if c.startswith(g + ' ('):
            return i
    return None


c2i = {g: col_of(g) for g in CORE}
c2i = {g: i for g, i in c2i.items() if i is not None}
ex = pd.read_csv(EXPR, usecols=[0] + list(c2i.values()), low_memory=False)
ex = ex.set_index(ex.columns[0])
ex.columns = list(c2i.keys())
ex['CORE_SCORE'] = ((ex - ex.mean()) / ex.std()).mean(axis=1)
model = pd.read_csv(os.path.join(DEP, 'Model.csv'), low_memory=False)
mod = model.drop_duplicates('ModelID').set_index('ModelID')
ex['cellname'] = [mod['CellLineName'].get(i, '') for i in ex.index]
ex['lineage'] = [mod['OncotreeLineage'].get(i, '') for i in ex.index]
ex['key'] = ex['cellname'].astype(str).str.upper().str.replace(r'[^A-Z0-9]', '', regex=True)
ex = ex[ex['key'] != '']

gd = pd.read_csv(os.path.join(GDS, 'GDSC2-dataset.csv'), low_memory=False)
gd['key'] = gd['CELL_LINE_NAME'].astype(str).str.upper().str.replace(r'[^A-Z0-9]', '', regex=True)
d = gd.merge(ex[['key', 'CORE_SCORE', 'lineage']], on='key', how='inner')


def n_targets(s):
    if not isinstance(s, str) or s.lower() == 'nan':
        return 0
    return len([x for x in s.replace('|', ',').replace(';', ',').split(',') if x.strip()])


def stratified_rho(g):
    """Spearman on within-lineage ranks: removes any lineage shift of the core score."""
    parts = []
    for lin, gg in g.groupby('lineage'):
        gg = gg.dropna(subset=['CORE_SCORE', 'AUC'])
        if len(gg) < 6:
            continue
        parts.append(pd.DataFrame({'a': gg['CORE_SCORE'].rank(), 'b': gg['AUC'].rank()}))
    if not parts:
        return np.nan
    v = pd.concat(parts)
    if len(v) < 30:
        return np.nan
    return stats.spearmanr(v['a'], v['b'])[0]


rows = []
for drug, g in d.groupby('DRUG_NAME'):
    g = g.dropna(subset=['CORE_SCORE', 'AUC'])
    if len(g) < 20:
        continue
    rho = stats.spearmanr(g['CORE_SCORE'], g['AUC'])[0]
    rows.append({'drug': str(drug), 'n': len(g), 'rho': rho,
                 'rho_adj': stratified_rho(g),
                 'k': n_targets(str(g['PUTATIVE_TARGET'].iloc[0])),
                 'pathway': str(g['PATHWAY_NAME'].iloc[0])})
t = pd.DataFrame(rows)
t['signalling'] = t['pathway'].str.lower().str.contains('signaling')
say('drugs: %d   with a lineage-adjusted rho: %d' % (len(t), t['rho_adj'].notna().sum()))

# ---------------------------------------------------------- 1. promiscuity
say('\n=== 1. promiscuity confound ===')
r_k, p_k = stats.spearmanr(t['k'], t['rho'])
say('Spearman(n annotated targets, rho) = %+.3f  (p = %.1e)' % (r_k, p_k))
say('median targets: signalling %d, other %d' % (t.loc[t.signalling, 'k'].median(),
                                                 t.loc[~t.signalling, 'k'].median()))
say('-- class contrast inside promiscuity strata (targets 1 / 2-3 / >=4) --')
strata = []
for lab, g in [('k=1', t[t['k'] == 1]), ('k=2-3', t[(t['k'] >= 2) & (t['k'] <= 3)]),
               ('k>=4', t[t['k'] >= 4])]:
    s, o = g[g.signalling], g[~g.signalling]
    if len(s) >= 3 and len(o) >= 3:
        u, pu = stats.mannwhitneyu(s['rho'], o['rho'], alternative='less')
        say('  %-5s signalling n=%2d median %+.3f | other n=%3d median %+.3f | diff %+.3f  p=%.3f'
            % (lab, len(s), s['rho'].median(), len(o), o['rho'].median(),
               s['rho'].median() - o['rho'].median(), pu))
        strata.append({'stratum': lab, 'n_sig': int(len(s)), 'n_other': int(len(o)),
                       'diff': float(s['rho'].median() - o['rho'].median()), 'p': float(pu)})
res['promiscuity'] = {'spearman_k_rho': float(r_k), 'p': float(p_k), 'strata': strata}

# residualise rho on k, then retest the class contrast
b1, b0 = np.polyfit(t['k'], t['rho'], 1)
t['rho_res_k'] = t['rho'] - (b0 + b1 * t['k'])
s, o = t[t.signalling], t[~t.signalling]
u, pu = stats.mannwhitneyu(s['rho_res_k'], o['rho_res_k'], alternative='less')
say('after removing the linear target-count trend: diff %+.3f  p=%.3f'
    % (s['rho_res_k'].median() - o['rho_res_k'].median(), pu))
res['promiscuity']['residualised_diff'] = float(s['rho_res_k'].median() - o['rho_res_k'].median())
res['promiscuity']['residualised_p'] = float(pu)


def contrast(df, col, label):
    s, o = df[df.signalling], df[~df.signalling]
    u, pu = stats.mannwhitneyu(s[col], o[col], alternative='less')
    lab = df['signalling'].values.copy()
    rr = df[col].values
    obs = s[col].median() - o[col].median()
    null = []
    for _ in range(5000):
        RNG.shuffle(lab)
        null.append(np.median(rr[lab]) - np.median(rr[~lab]))
    pp = float((np.array(null) <= obs).mean())
    say('%-30s signalling n=%2d median %+.3f | other n=%3d median %+.3f | diff %+.3f  MWU p=%.2e  perm p=%.4f'
        % (label, len(s), s[col].median(), len(o), o[col].median(), obs, pu, pp))
    return {'n_sig': int(len(s)), 'median_sig': float(s[col].median()),
            'n_other': int(len(o)), 'median_other': float(o[col].median()),
            'diff': float(obs), 'mwu_p': float(pu), 'perm_p': pp}


# ------------------------------------------------------------- 2. lineage
say('\n=== 2. lineage confound ===')
say('panel rho median %+.3f vs lineage-adjusted %+.3f; Spearman between them %+.3f'
    % (t['rho'].median(), t['rho_adj'].median(),
       stats.spearmanr(t.dropna(subset=['rho_adj'])['rho'],
                       t.dropna(subset=['rho_adj'])['rho_adj'])[0]))
res['lineage'] = {'spearman_panel_vs_adj': float(stats.spearmanr(
    t.dropna(subset=['rho_adj'])['rho'], t.dropna(subset=['rho_adj'])['rho_adj'])[0])}
ta = t.dropna(subset=['rho_adj'])
res['lineage']['contrast_adj'] = contrast(ta, 'rho_adj', 'lineage-adjusted rho')
say('-- sanity: the original contrast, on the same subset --')
res['lineage']['contrast_raw_same_subset'] = contrast(ta, 'rho', 'unadjusted rho (subset)')

say('\n-- class medians, lineage-adjusted --')
cls = ta.groupby(['signalling', 'pathway']).agg(n=('rho_adj', 'size'),
                                                med=('rho_adj', 'median')).reset_index()
cls = cls.sort_values('med')
for _, r in cls.iterrows():
    say('  %-32s %s n=%2d  median adj %+.3f' % (r['pathway'], 'SIG ' if r['signalling'] else '    ',
                                                 r['n'], r['med']))
res['classes_adj'] = [{'pathway': r['pathway'], 'signalling': bool(r['signalling']),
                       'n': int(r['n']), 'median_rho_adj': float(r['med'])} for _, r in cls.iterrows()]

os.makedirs(OUTD, exist_ok=True)
open(os.path.join(OUTD, 'step14c_class_contrast_robustness.txt'), 'w', encoding='utf-8').write('\n'.join(out))
json.dump(res, open(os.path.join(OUTD, 'step14c_class_contrast_robustness.json'), 'w', encoding='utf-8'),
          indent=1, default=float)
t.to_csv(os.path.join(OUTD, 'step14c_drug_table.csv'), index=False, float_format='%.4f')
print('\nwritten.')
