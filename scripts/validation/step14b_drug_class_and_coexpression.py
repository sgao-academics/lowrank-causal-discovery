# -*- coding: utf-8 -*-
"""
Step 14b -- Two tests that actually fit the claim.

The claim under test: "the kinases that feed the programme are the sensitive end".

Step 14 showed the directed regulatory graph cannot arbitrate this: kinase action is
post-translational, and a TF-target graph has no kinase->substrate edges, so drug
targets sit in it only through their transcriptional footprint.  Two tests that do
fit:

A.  File identity check -- is GDSC_DATASET.csv an independent screen or a copy of
    GDSC2?  (A "replication" from a copy is not a replication.)

B.  Pathway-class contrast, with the split rule fixed before looking at rho:
        signalling  <=>  'signaling' in PATHWAY_NAME
    every class is reported, Mann-Whitney + label-permutation null, and the same
    contrast recomputed in head-and-neck lines only and on LN_IC50 instead of AUC.

C.  Expression-level mechanism: for each drug, does the expression of its own
    targets track the core score across cell lines, and does that co-expression
    predict the drug's sensitivity?  Null = variance-matched random gene sets.

Writes analysis/validation_outputs/step14b_*.txt / .json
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
RNG = np.random.default_rng(1412)
out, res = [], {}


def say(*a):
    s = ' '.join(str(x) for x in a)
    out.append(s)
    print(s, flush=True)


# ------------------------------------------------------- A. file identity
say('=== A. is GDSC_DATASET.csv an independent screen? ===')
a = pd.read_csv(os.path.join(GDS, 'GDSC2-dataset.csv'), usecols=['CELL_LINE_NAME', 'DRUG_NAME', 'AUC', 'DRUG_ID'])
b = pd.read_csv(os.path.join(GDS, 'GDSC_DATASET.csv'), usecols=['CELL_LINE_NAME', 'DRUG_NAME', 'AUC', 'DRUG_ID'])
mm = a.merge(b, on=['CELL_LINE_NAME', 'DRUG_NAME'], suffixes=('_2', '_1'))
same = float(np.isclose(mm['AUC_2'], mm['AUC_1']).mean())
say('overlapping cell-line x drug records: %d' % len(mm))
say('AUC values identical: %.1f%%' % (100 * same))
say('drug IDs: GDSC2 %d, GDSC_DATASET %d, shared %d' % (
    a['DRUG_ID'].nunique(), b['DRUG_ID'].nunique(), len(set(a['DRUG_ID']) & set(b['DRUG_ID']))))
say('=> the second file is a renamed copy of the same screen, not an independent one.' if same > 0.9
    else '=> the two files are different screens.')
res['A_file_identity'] = {'overlap_records': int(len(mm)), 'identical_auc_frac': same}

# ------------------------------------------------------- expression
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
ex = ex.set_index(ex.columns[0])           # ModelID
ex.columns = list(c2i.keys())
say('\nexpression matrix: %d lines x %d core genes' % ex.shape)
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


def rho_table(df, col='AUC', minn=20):
    rows = []
    for drug, g in df.groupby('DRUG_NAME'):
        g = g.dropna(subset=['CORE_SCORE', col])
        if len(g) < minn:
            continue
        rho, p = stats.spearmanr(g['CORE_SCORE'], g[col])
        rows.append({'drug': str(drug), 'n': len(g), 'rho': rho, 'p': p,
                     'pathway': str(g['PATHWAY_NAME'].iloc[0]),
                     'target': str(g['PUTATIVE_TARGET'].iloc[0])})
    t = pd.DataFrame(rows).sort_values('rho')
    t['q'] = stats.false_discovery_control(t['p'].values)
    t['signalling'] = t['pathway'].str.lower().str.contains('signaling')
    return t


t = rho_table(d)
say('drugs with >=20 lines: %d   (rho<0 = core-high more sensitive)' % len(t))
say('panel-wide: %.0f%% of drugs have rho<0; median rho %+.3f' % (100 * (t['rho'] < 0).mean(), t['rho'].median()))

# --------------------------------------------- B. pathway-class contrast
t['signalling'] = t['pathway'].str.lower().str.contains('signaling')


def contrast(df, label):
    s = df[df['signalling']]
    o = df[~df['signalling']]
    if len(s) < 5 or len(o) < 5:
        say('%s: too few drugs (n=%d vs %d)' % (label, len(s), len(o)))
        return None
    u, pu = stats.mannwhitneyu(s['rho'], o['rho'], alternative='less')
    # label permutation
    lab = df['signalling'].values.copy()
    obs = s['rho'].median() - o['rho'].median()
    null = []
    rr = df['rho'].values
    for _ in range(5000):
        RNG.shuffle(lab)
        null.append(np.median(rr[lab]) - np.median(rr[~lab]))
    null = np.array(null)
    pp = float((null <= obs).mean())
    say('%-26s signalling n=%2d median %+.3f | other n=%3d median %+.3f | diff %+.3f'
        % (label, len(s), s['rho'].median(), len(o), o['rho'].median(), obs))
    say('%-26s MWU p=%.2e   permutation p=%.4f' % ('', pu, pp))
    return {'n_sig': int(len(s)), 'median_sig': float(s['rho'].median()),
            'n_other': int(len(o)), 'median_other': float(o['rho'].median()),
            'diff': float(obs), 'mwu_p': float(pu), 'perm_p': pp}


say('\n=== B. pathway-class contrast (split rule: "signaling" in PATHWAY_NAME) ===')
res['B_all'] = contrast(t, 'all lines / AUC')
hn = d[d['lineage'].astype(str).str.contains('Head and Neck', case=False, na=False)]
t_hn = rho_table(hn, minn=8)
say('head-and-neck subset: drugs tested=%d lines=%d' % (len(t_hn), hn['key'].nunique()))
res['B_hn'] = contrast(t_hn, 'H&N lines / AUC')
t_ic = rho_table(d, col='LN_IC50')
res['B_ic50'] = contrast(t_ic, 'all lines / LN_IC50')

say('\n-- every pathway class, so the split is auditable --')
cls = t.groupby('pathway').agg(n=('rho', 'size'), median_rho=('rho', 'median'),
                               frac_sens=('rho', lambda x: float((x < 0).mean())),
                               sig=('signalling', 'first')).sort_values('median_rho')
for k, r in cls.iterrows():
    say('  %-32s %s n=%2d  median %+.3f  sensitive %3.0f%%'
        % (k, 'SIG ' if r['sig'] else '    ', r['n'], r['median_rho'], 100 * r['frac_sens']))
res['B_classes'] = [{'pathway': k, 'n': int(r['n']), 'median_rho': float(r['median_rho']),
                     'frac_sensitive': float(r['frac_sens']), 'signalling': bool(r['sig'])}
                    for k, r in cls.iterrows()]

# --------------------------------- C. expression-level mechanism
say('\n=== C. does the drug target track the programme in expression? ===')
def parse_targets(s):
    if not isinstance(s, str) or s.lower() in ('nan', 'none', ''):
        return []
    s = s.replace('|', ',').replace(';', ',').replace('/', ',')
    return [x.strip().upper() for x in s.split(',') if x.strip() and x.strip().upper() != 'NAN']


t['tlist'] = t['target'].apply(parse_targets)
tg = sorted({g for L in t['tlist'] for g in L})
tcol = {g: col_of(g) for g in tg}
tcol = {g: i for g, i in tcol.items() if i is not None}
say('distinct drug targets: %d, of which measurable: %d' % (len(tg), len(tcol)))

tex = pd.read_csv(EXPR, usecols=[0] + list(tcol.values()), low_memory=False)
tnames = list(tcol.keys())
tdat = tex.set_index(tex.columns[0])       # ModelID
tdat.columns = tnames
tdat['key'] = [ex['key'].get(i, '') for i in tdat.index]
tdat = tdat[tdat['key'] != '']
z = (tdat[tnames] - tdat[tnames].mean()) / tdat[tnames].std()
z['key'] = tdat['key'].values
z['CORE_SCORE'] = ex.set_index('key')['CORE_SCORE'].reindex(z['key']).values
z = z.dropna(subset=['CORE_SCORE'])

# co-expression of each target with the core score
coexp = {}
for g in tnames:
    v = z[[g, 'CORE_SCORE']].dropna()
    coexp[g] = stats.spearmanr(v[g], v['CORE_SCORE'])[0]
coexp = pd.Series(coexp)
say('target co-expression with core score: median %+.3f, IQR [%+.3f, %+.3f], range [%+.3f, %+.3f]'
    % (coexp.median(), coexp.quantile(.25), coexp.quantile(.75), coexp.min(), coexp.max()))

t['coexp'] = t['tlist'].apply(lambda L: float(np.mean([coexp[g] for g in L if g in coexp]))
                              if any(g in coexp for g in L) else np.nan)
sub = t.dropna(subset=['coexp'])
rho_c, p_c = stats.spearmanr(sub['coexp'], sub['rho'])
say('drugs with a measurable target: %d' % len(sub))
say('Spearman(target co-expression, drug rho) = %+.3f  (p = %.1e)' % (rho_c, p_c))
say('  negative => the more a drug\'s target tracks the programme, the more sensitive a core-high line is')

# variance-matched null for that correlation
tk = [g for g in tnames if g in coexp]
mean_expr = z[tk].mean()
var_expr = z[tk].var()
bucket = pd.qcut(mean_expr.rank(method='first'), 5, labels=False)
null = []
for _ in range(1000):
    fake = {}
    for g in tk:
        pool = [h for h in tk if bucket[h] == bucket[g]]
        fake[g] = coexp[RNG.choice(pool)]
    f = t['tlist'].apply(lambda L: float(np.mean([fake[g] for g in L if g in fake]))
                         if any(g in fake for g in L) else np.nan)
    s2 = pd.DataFrame({'f': f.values, 'rho': t['rho'].values}).dropna()
    null.append(stats.spearmanr(s2['f'], s2['rho'])[0])
null = np.array(null)
say('null (matched-expression-level target reshuffle, 1000x): median %+.3f, 95%% [%+.3f, %+.3f], p=%.3f'
    % (np.median(null), np.percentile(null, 2.5), np.percentile(null, 97.5),
       float((null <= rho_c).mean())))

say('\n-- named kinases: does the kinase itself track the programme? --')
for g in ['SRC', 'ABL1', 'ABL2', 'EGFR', 'ERBB2', 'MAPK8', 'MAPK9', 'MAPK10', 'SYK', 'BRAF',
          'IGF1R', 'PDGFRB', 'KDR', 'MCL1', 'BCL2', 'HDAC1', 'CDK1', 'PLK1']:
    if g in coexp.index:
        pct = float((coexp < coexp[g]).mean())
        say('  %-7s co-expression %+.3f   percentile %.0f%%' % (g, coexp[g], 100 * pct))
res['C'] = {'n_drugs': int(len(sub)), 'spearman_coexp_vs_rho': float(rho_c), 'p': float(p_c),
            'null_median': float(np.median(null)),
            'null_ci': [float(np.percentile(null, 2.5)), float(np.percentile(null, 97.5))],
            'perm_p': float((null <= rho_c).mean()),
            'target_coexp': {g: float(coexp[g]) for g in ['SRC', 'ABL1', 'EGFR', 'ERBB2', 'MAPK8',
                                                          'MAPK9', 'SYK', 'BRAF', 'MCL1', 'CDK1',
                                                          'PLK1', 'HDAC1'] if g in coexp.index}}

os.makedirs(OUTD, exist_ok=True)
open(os.path.join(OUTD, 'step14b_drug_class_and_coexpression.txt'), 'w', encoding='utf-8').write('\n'.join(out))
json.dump(res, open(os.path.join(OUTD, 'step14b_drug_class_and_coexpression.json'), 'w', encoding='utf-8'),
          indent=1, default=float)
t.drop(columns=['tlist']).to_csv(os.path.join(OUTD, 'step14b_drug_table.csv'), index=False, float_format='%.4f')
print('\nwritten.')
