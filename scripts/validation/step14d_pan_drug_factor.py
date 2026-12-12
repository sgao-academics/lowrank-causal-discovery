# -*- coding: utf-8 -*-
"""
Step 14d -- is the per-drug correlation just a pan-drug sensitivity axis?

Step 14c found that within lineage, core score correlates *positively* with AUC for
almost every drug (median stratified rho +0.48).  A uniform shift across 286 drugs
with unrelated targets is not 286 findings; it is one axis.  GDSC ships per-drug
Z_SCORE, so the axis is directly measurable:

    pan-drug index(line) = mean Z_SCORE over all drugs measured on that line
    (higher = more resistant than the panel average, across everything)

If core score tracks that index, then every per-drug rho is (axis) + (drug-specific
deviation), and only the deviation can be read as drug-specific.

Test:
  1. rho(core score, pan-drug index), overall and within lineage.
  2. Partial rho(core score, AUC | pan-drug index) for every drug.
  3. Redo the pathway-class contrast on the partial rho.
  4. Named drugs: naive rho vs partial rho.

Writes analysis/validation_outputs/step14d_*.txt / .json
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
RNG = np.random.default_rng(1416)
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

gd = pd.read_csv(os.path.join(GDS, 'GDSC2-dataset.csv'),
                 usecols=['CELL_LINE_NAME', 'DRUG_NAME', 'AUC', 'Z_SCORE', 'PATHWAY_NAME', 'PUTATIVE_TARGET'],
                 low_memory=False)
gd['key'] = gd['CELL_LINE_NAME'].astype(str).str.upper().str.replace(r'[^A-Z0-9]', '', regex=True)
d = gd.merge(ex[['key', 'CORE_SCORE', 'lineage']], on='key', how='inner')
say('matched records: %d, lines: %d, drugs: %d' % (len(d), d['key'].nunique(), d['DRUG_NAME'].nunique()))

# ------------------------------------------------- 1. the pan-drug axis
say('\n=== 1. pan-drug sensitivity axis (mean per-drug Z_SCORE per line) ===')
cnt = d.groupby('key')['Z_SCORE'].count()
idx = d.groupby('key')['Z_SCORE'].mean()
keep = cnt[cnt >= 100].index
pan = pd.DataFrame({'pan': idx.reindex(keep)}).join(
    ex.drop_duplicates('key').set_index('key')[['CORE_SCORE', 'lineage']], how='inner')
say('lines with >=100 drugs measured: %d' % len(pan))
r_pan, p_pan = stats.spearmanr(pan['CORE_SCORE'], pan['pan'])
say('Spearman(core score, pan-drug index) = %+.3f  (p = %.1e)' % (r_pan, p_pan))
say('  -> %.0f%% of the variance in per-line average drug response is shared with the core score'
    % (100 * r_pan ** 2))

within = []
for lin, g in pan.groupby('lineage'):
    if len(g) >= 3:
        within.append(stats.spearmanr(g['CORE_SCORE'], g['pan'])[0])
within = np.array(within)
say('within-lineage: %d lineages, median rho %+.3f, %.0f%% negative'
    % (len(within), np.median(within), 100 * (within < 0).mean()))
res['pan_axis'] = {'n_lines': int(len(pan)), 'rho_overall': float(r_pan), 'p': float(p_pan),
                   'within_lineage_median': float(np.median(within)),
                   'within_lineage_frac_negative': float((within < 0).mean())}

# ------------------------------- 2. partial rho(| pan-drug index)
say('\n=== 2. drug-specific component: partial Spearman given the axis ===')
d2 = d.merge(pan[['pan']], left_on='key', right_index=True, how='inner')
say('records usable for partialling: %d' % len(d2))


def partial_rho(df):
    df = df.dropna(subset=['CORE_SCORE', 'AUC', 'pan'])
    if len(df) < 20:
        return np.nan
    x = df['CORE_SCORE'].rank().values
    y = df['AUC'].rank().values
    z = df['pan'].rank().values
    zc = z - z.mean()
    xr = x - x.mean() - (zc * ((zc * (x - x.mean())).sum() / (zc * zc).sum()))
    yr = y - y.mean() - (zc * ((zc * (y - y.mean())).sum() / (zc * zc).sum()))
    if np.std(xr) == 0 or np.std(yr) == 0:
        return np.nan
    return float(np.corrcoef(xr, yr)[0, 1])


rows = []
for drug, g in d2.groupby('DRUG_NAME'):
    g = g.dropna(subset=['CORE_SCORE', 'AUC', 'pan'])
    if len(g) < 20:
        continue
    rows.append({'drug': str(drug), 'n': len(g),
                 'rho': stats.spearmanr(g['CORE_SCORE'], g['AUC'])[0],
                 'rho_partial': partial_rho(g),
                 'pathway': str(g['PATHWAY_NAME'].iloc[0]),
                 'target': str(g['PUTATIVE_TARGET'].iloc[0])})
t = pd.DataFrame(rows)
say('drugs: %d ; median naive rho %+.3f -> median partial rho %+.3f'
    % (len(t), t['rho'].median(), t['rho_partial'].median()))
say('Spearman(naive, partial) across drugs = %+.3f'
    % stats.spearmanr(t['rho'], t['rho_partial'])[0])
t['signalling'] = t['pathway'].str.lower().str.contains('signaling')

# --------------------------------------------- 3. class contrast, both ways
say('\n=== 3. pathway-class contrast on the drug-specific component ===')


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
    say('%-24s signalling n=%2d %+.3f | other n=%3d %+.3f | diff %+.3f  MWU p=%.2e perm p=%.4f'
        % (label, len(s), s[col].median(), len(o), o[col].median(), obs, pu, pp))
    return {'label': label, 'n_sig': int(len(s)), 'median_sig': float(s[col].median()),
            'n_other': int(len(o)), 'median_other': float(o[col].median()),
            'diff': float(obs), 'mwu_p': float(pu), 'perm_p': pp}


res['C_naive'] = contrast(t, 'rho', 'naive rho')
res['C_partial'] = contrast(t, 'rho_partial', 'partial rho')

say('\n=== 4. named drugs ===')
for nm in ['Dasatinib', 'JNK Inhibitor VIII', 'Gefitinib', 'AZD3759', 'Sapitinib', 'PLX-4720',
           'Vorinostat', 'Sabutoclax', 'AZD5991', 'Axitinib', 'Dinaciclib']:
    h = t[t['drug'].astype(str).str.contains(nm, case=False, na=False)]
    for _, r in h.iterrows():
        say('  %-24s naive %+.3f   partial %+.3f   n=%d' % (r['drug'][:24], r['rho'], r['rho_partial'], r['n']))

say('\n-- class medians, drug-specific component --')
cls = t.groupby(['signalling', 'pathway']).agg(n=('rho_partial', 'size'),
                                              med=('rho_partial', 'median')).reset_index()
for _, r in cls.sort_values('med').iterrows():
    say('  %-32s %s n=%2d  median partial %+.3f' % (r['pathway'], 'SIG ' if r['signalling'] else '    ',
                                                    r['n'], r['med']))
res['classes_partial'] = [{'pathway': r['pathway'], 'signalling': bool(r['signalling']),
                           'n': int(r['n']), 'median_partial': float(r['med'])}
                          for _, r in cls.sort_values('med').iterrows()]

os.makedirs(OUTD, exist_ok=True)
open(os.path.join(OUTD, 'step14d_pan_drug_factor.txt'), 'w', encoding='utf-8').write('\n'.join(out))
json.dump(res, open(os.path.join(OUTD, 'step14d_pan_drug_factor.json'), 'w', encoding='utf-8'),
          indent=1, default=float)
t.to_csv(os.path.join(OUTD, 'step14d_drug_table.csv'), index=False, float_format='%.4f')
print('\nwritten.')
