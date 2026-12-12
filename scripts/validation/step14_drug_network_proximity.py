# -*- coding: utf-8 -*-
"""
Step 14 -- Is the "sensitive end" actually the upstream of the core programme?

Turns one inferential sentence in the manuscript into a testable statistic.

H1  Does the drug-sensitivity signal reproduce in the independent GDSC1 screen?
H2  Across the whole GDSC2 panel, does directed network distance from drug target
    to the core (how far *upstream* the drug acts) predict the sign and size of
    rho(core expression score, AUC)?
H3  Two nulls: degree-matched random target sets, and degree-matched random
    ten-gene cores.  If the observed association sits inside either null, the
    relation is target popularity, not this core.

Writes:
  analysis/validation_outputs/step14_drug_network_proximity.txt
  analysis/validation_outputs/step14_drug_network_proximity.json
"""
import os, sys, json, itertools
import numpy as np
import pandas as pd
from scipy import stats
from collections import defaultdict, deque

sys.stdout.reconfigure(encoding='utf-8')

ROOT = r'D:\NO.1'
EDGES = r'C:\Users\高帅东\Desktop\JGenet_OralCancer_Submission\analysis\checkpoints\edge_list.csv'
OUTD = r'C:\Users\高帅东\Desktop\JGenet_OralCancer_Submission\analysis\validation_outputs'
DEP = os.path.join(ROOT, 'cancer_application', 'data', 'depmap')
GDS = os.path.join(ROOT, 'cancer_application', 'data', 'gdsc')

CORE = ['STAT1', 'JUN', 'FOSL1', 'RELA', 'CXCL8', 'CXCL10',
        'MMP9', 'PTGS2', 'E2F1', 'ETS1']

RNG = np.random.default_rng(20261212)
out = []
res = {'core': CORE, 'params': {'seed': 20261212, 'n_null_targets': 1000, 'n_null_cores': 200}}


def say(*a):
    s = ' '.join(str(x) for x in a)
    out.append(s)
    print(s, flush=True)


# ---------------------------------------------------------------- 1. graph
e = pd.read_csv(EDGES)
nodes = sorted(set(e['source_gene']) | set(e['target_gene']))
nid = {g: i for i, g in enumerate(nodes)}
N = len(nodes)
fwd = [[] for _ in range(N)]
rev = [[] for _ in range(N)]
deg = np.zeros(N, dtype=int)
for s, t in zip(e['source_gene'], e['target_gene']):
    a, b = nid[s], nid[t]
    fwd[a].append(b)
    rev[b].append(a)
    deg[a] += 1
    deg[b] += 1
say('graph: %d nodes, %d directed edges' % (N, len(e)))
say('edge provenance:', dict(e['source'].str.replace(r'pathway_.*', 'pathway_*', regex=True).value_counts()))


def bfs_from(sources, adj):
    d = np.full(N, -1, dtype=int)
    q = deque()
    for s in sources:
        d[s] = 0
        q.append(s)
    while q:
        u = q.popleft()
        for v in adj[u]:
            if d[v] < 0:
                d[v] = d[u] + 1
                q.append(v)
    return d


core_idx = [nid[g] for g in CORE if g in nid]
say('core genes present in graph: %d/%d' % (len(core_idx), len(CORE)))

# distance *from* a node *to* the core along edge direction == BFS on the reverse graph
d_up = bfs_from(core_idx, rev)
# distance from the core downstream
d_down = bfs_from(core_idx, fwd)
# undirected, for robustness
und = [[] for _ in range(N)]
for a in range(N):
    for b in fwd[a]:
        und[a].append(b)
        und[b].append(a)
d_un = bfs_from(core_idx, und)

reach_up = int((d_up >= 0).sum())
say('nodes that reach the core along edge direction: %d (%.1f%%)' % (reach_up, 100 * reach_up / N))
say('direct parents of the core (d_up == 1): %d' % int((d_up == 1).sum()))
res['graph'] = {'n_nodes': N, 'n_edges': int(len(e)), 'n_reaching_core': reach_up,
                'n_direct_parents': int((d_up == 1).sum()),
                'n_downstream': int((d_down >= 1).sum())}

# ------------------------------------------------------- 2. expression score
EXPR = os.path.join(DEP, 'OmicsExpressionProteinCodingGenesTPMLogp1.csv')
hdr = open(EXPR, encoding='utf-8', errors='ignore').readline().rstrip('\n').split(',')


def findcol(g):
    for i, c in enumerate(hdr):
        if c.startswith(g + ' ('):
            return i
    return None


idx = {g: findcol(g) for g in CORE}
idx = {g: i for g, i in idx.items() if i is not None}
say('core genes in DepMap expression: %d' % len(idx))
ex = pd.read_csv(EXPR, usecols=[0] + list(idx.values()), low_memory=False)
ex.columns = ['ModelID'] + list(idx.keys())
ex = ex.set_index('ModelID')
ex['CORE_SCORE'] = ((ex - ex.mean()) / ex.std()).mean(axis=1)

model = pd.read_csv(os.path.join(DEP, 'Model.csv'), low_memory=False)
model['key'] = model['CellLineName'].astype(str).str.upper().str.replace(r'[^A-Z0-9]', '', regex=True)
mod = model.drop_duplicates('ModelID').set_index('ModelID')   # index by ModelID, as step5a does
ex['cellname'] = [mod['CellLineName'].get(i, '') for i in ex.index]
ex['lineage'] = [mod['OncotreeLineage'].get(i, '') for i in ex.index]
ex['key'] = ex['cellname'].astype(str).str.upper().str.replace(r'[^A-Z0-9]', '', regex=True)
ex = ex[ex['key'] != '']
say('cell lines with a name key: %d' % len(ex))


def screen(path, tcol, name):
    gd = pd.read_csv(path, low_memory=False)
    gd['key'] = gd['CELL_LINE_NAME'].astype(str).str.upper().str.replace(r'[^A-Z0-9]', '', regex=True)
    d = gd.merge(ex[['key', 'CORE_SCORE', 'lineage']], on='key', how='inner')
    say('\n%s: rows=%d lines=%d drugs=%d' % (name, len(d), d['key'].nunique(), d['DRUG_NAME'].nunique()))
    rows = []
    for drug, g in d.groupby('DRUG_NAME'):
        g = g.dropna(subset=['CORE_SCORE', 'AUC'])
        if len(g) < 20:
            continue
        rho, p = stats.spearmanr(g['CORE_SCORE'], g['AUC'])
        rows.append({'drug': str(drug), 'n': len(g), 'rho': rho, 'p': p,
                     'target': str(g[tcol].iloc[0]) if tcol in g else '',
                     'pathway': str(g['PATHWAY_NAME'].iloc[0]) if 'PATHWAY_NAME' in g else '',
                     'tissue': str(g['TCGA_DESC'].iloc[0])})
    t = pd.DataFrame(rows)
    t['q'] = stats.false_discovery_control(t['p'].values) if len(t) else np.nan
    return t.sort_values('rho')


t2 = screen(os.path.join(GDS, 'GDSC2-dataset.csv'), 'PUTATIVE_TARGET', 'GDSC2')
t1 = screen(os.path.join(GDS, 'GDSC_DATASET.csv'), 'TARGET', 'GDSC1')
say('drugs with >=20 lines:  GDSC2=%d  GDSC1=%d' % (len(t2), len(t1)))
res['n_drugs'] = {'gdsc2': int(len(t2)), 'gdsc1': int(len(t1))}

# ------------------------------------------------------- H1 replication
m = t2.merge(t1, on='drug', suffixes=('_2', '_1'))
m = m[(m['n_2'] >= 20) & (m['n_1'] >= 20)]
r_rep, p_rep = stats.spearmanr(m['rho_2'], m['rho_1'])
sign_agr = float((np.sign(m['rho_2']) == np.sign(m['rho_1'])).mean())
say('\n=== H1  independent screen (GDSC1) replication ===')
say('drugs in both screens: %d' % len(m))
say('Spearman(rho_GDSC2, rho_GDSC1) = %+.3f  (p = %.1e)' % (r_rep, p_rep))
say('sign agreement = %.1f%%' % (100 * sign_agr))

# replicate the direction test: does core-high stay sensitive in GDSC1?
say('-- named drugs: GDSC2 vs GDSC1 --')
NAMED = ['Dasatinib', 'JNK Inhibitor VIII', 'Gefitinib', 'AZD3759', 'Vorinostat',
         'Sabutoclax', 'AZD5991', 'Cisplatin', 'Sorafenib', 'Axitinib']
names_rep = []
for nm in NAMED:
    h2 = t2[t2['drug'].astype(str).str.contains(nm, case=False, na=False)]
    h1 = t1[t1['drug'].astype(str).str.contains(nm, case=False, na=False)]
    r2 = h2['rho'].iloc[0] if len(h2) else np.nan
    r1 = h1['rho'].iloc[0] if len(h1) else np.nan
    tag = '' if (np.isnan(r1) or np.isnan(r2)) else ('  same sign' if np.sign(r1) == np.sign(r2) else '  SIGN FLIP')
    say('  %-24s GDSC2 %+.3f (n=%3s)   GDSC1 %+.3f (n=%3s)%s' % (
        nm, r2, h2['n'].iloc[0] if len(h2) else '-', r1, h1['n'].iloc[0] if len(h1) else '-', tag))
    names_rep.append({'drug': nm, 'rho_gdsc2': None if np.isnan(r2) else float(r2),
                      'n_gdsc2': None if not len(h2) else int(h2['n'].iloc[0]),
                      'rho_gdsc1': None if np.isnan(r1) else float(r1),
                      'n_gdsc1': None if not len(h1) else int(h1['n'].iloc[0])})
res['H1'] = {'n_both': int(len(m)), 'spearman_rho_2_vs_1': float(r_rep), 'p': float(p_rep),
             'sign_agreement': sign_agr, 'named_drugs': names_rep}

# ----------------------------------------------- H2 proximity -> sensitivity
def parse_targets(s):
    if not isinstance(s, str) or s.lower() in ('nan', 'none', ''):
        return []
    s = s.replace('|', ',').replace(';', ',').replace('/', ',')
    toks = [x.strip().upper() for x in s.split(',')]
    toks = [x for x in toks if x and x != 'NAN']
    return [x for x in toks if x in nid]


t2['targets'] = t2['target'].apply(parse_targets)
t2['k'] = t2['targets'].apply(len)
tt = t2[t2['k'] > 0].copy()
say('\n=== H2  directed distance from drug target to the core ===')
say('drugs with >=1 target mapped into the network: %d / %d' % (len(tt), len(t2)))
tt['d_up'] = [int(np.min(d_up[[nid[x] for x in tg]])) if any(d_up[[nid[x] for x in tg]] >= 0) else -1
              for tg in tt['targets']]
tt['d_un'] = [int(np.min(d_un[[nid[x] for x in tg]])) for tg in tt['targets']]
say('drugs whose targets can reach the core at all: %d' % int((tt['d_up'] >= 0).sum()))

sub = tt[tt['d_up'] >= 0].copy()
rho_h2, p_h2 = stats.spearmanr(sub['d_up'], sub['rho'])
rho_h2u, p_h2u = stats.spearmanr(sub['d_un'], sub['rho'])
say('n=%d drugs; Spearman(d_up, rho_AUC) = %+.3f  (p = %.1e)   [>0 => closer upstream = more sensitive]'
    % (len(sub), rho_h2, p_h2))
say('robustness, undirected distance:      %+.3f  (p = %.1e)' % (rho_h2u, p_h2u))

strata = []
say('-- by upstream layer --')
base_pos = float((sub['rho'] < 0).mean())
for d in [1, 2, 3]:
    g = sub[sub['d_up'] == d]
    if len(g) >= 3:
        say('  d_up = %d : n=%3d  median rho %+.3f  sensitive (rho<0) %.0f%%'
            % (d, len(g), g['rho'].median(), 100 * (g['rho'] < 0).mean()))
        strata.append({'d_up': d, 'n': int(len(g)), 'median_rho': float(g['rho'].median()),
                       'frac_sensitive': float((g['rho'] < 0).mean())})
for lab, g in [('d_up >= 4', sub[sub['d_up'] >= 4])]:
    if len(g) >= 3:
        say('  %-9s: n=%3d  median rho %+.3f  sensitive (rho<0) %.0f%%'
            % (lab, len(g), g['rho'].median(), 100 * (g['rho'] < 0).mean()))
        strata.append({'d_up': '>=4', 'n': int(len(g)), 'median_rho': float(g['rho'].median()),
                       'frac_sensitive': float((g['rho'] < 0).mean())})
say('  (panel-wide baseline: %.0f%% of drugs have rho<0)' % (100 * base_pos))

# ------------------------------------------------------ H3 null A: targets
deg_by_node = defaultdict(list)
for i in range(N):
    deg_by_node[int(deg[i])].append(i)


def degree_matched_set(targets):
    pick = []
    for x in targets:
        pool = deg_by_node[int(deg[nid[x]])]
        pick.append(pool[RNG.integers(len(pool))])
    return pick


nullA = []
for _ in range(1000):
    dv = []
    for tg in sub['targets']:
        s = degree_matched_set(tg)
        d = np.min(d_un[s])
        dv.append(d)
    dv = np.array(dv, dtype=float)
    ok = np.isfinite(dv)
    if ok.sum() > 10:
        nullA.append(stats.spearmanr(dv[ok], sub['rho'].values[ok])[0])
nullA = np.array(nullA)
say('\n=== H3 null A: degree-matched random target sets (1000x) ===')
say('observed Spearman(undirected d, rho) = %+.3f' % rho_h2u)
say('null median %+.3f   95%% interval [%+.3f, %+.3f]   empirical p = %.3f'
    % (np.median(nullA), np.percentile(nullA, 2.5), np.percentile(nullA, 97.5),
       float((nullA >= rho_h2u).mean())))

# --------------------------------------------- H3 null B: random cores
# ten-gene cores matched to the real core on total degree
core_deg = [int(deg[i]) for i in core_idx]
nullB = []
for _ in range(200):
    samp = []
    for d in core_deg:
        pool = deg_by_node[d] if deg_by_node.get(d) else list(range(N))
        samp.append(pool[RNG.integers(len(pool))])
    du2 = bfs_from(samp, und)
    dv = []
    for tg in sub['targets']:
        v = du2[[nid[x] for x in tg]]
        dv.append(np.min(v))
    dv = np.array(dv, dtype=float)
    ok = np.isfinite(dv)
    if ok.sum() > 10:
        nullB.append(stats.spearmanr(dv[ok], sub['rho'].values[ok])[0])
nullB = np.array(nullB)
say('=== H3 null B: degree-matched random ten-gene cores (200x) ===')
say('null median %+.3f   95%% interval [%+.3f, %+.3f]   empirical p = %.3f'
    % (np.median(nullB), np.percentile(nullB, 2.5), np.percentile(nullB, 97.5),
       float((nullB >= rho_h2u).mean())))

# ----------------------------------------- what actually separates the ends
say('\n=== descriptive: what the resistant end is made of ===')
say('-- 10 most sensitive --')
for _, r in sub.nsmallest(10, 'rho').iterrows():
    say('  %-26s rho %+.3f  d_up %d  %s' % (r['drug'][:26], r['rho'], r['d_up'], str(r['target'])[:34]))
say('-- 10 most resistant --')
for _, r in sub.nlargest(10, 'rho').iterrows():
    say('  %-26s rho %+.3f  d_up %d  %s' % (r['drug'][:26], r['rho'], r['d_up'], str(r['target'])[:34]))
# antimitotic annotation on the resistant end
mit = sub['pathway'].astype(str).str.contains('Mitosis|Cell cycle|Proliferation', case=False, na=False)
if mit.sum() >= 5:
    say('pathway-labelled mitosis/cell-cycle drugs: n=%d, median rho %+.3f (others %+.3f)'
        % (int(mit.sum()), sub.loc[mit, 'rho'].median(), sub.loc[~mit, 'rho'].median()))
    res['mitotic'] = {'n': int(mit.sum()), 'median_rho': float(sub.loc[mit, 'rho'].median()),
                      'others_median_rho': float(sub.loc[~mit, 'rho'].median())}

res['H2'] = {'n_drugs': int(len(sub)), 'spearman_d_up_vs_rho': float(rho_h2), 'p_up': float(p_h2),
             'spearman_d_undirected_vs_rho': float(rho_h2u), 'p_undirected': float(p_h2u),
             'baseline_frac_sensitive': base_pos, 'strata': strata}
res['H3'] = {'nullA_n': int(len(nullA)), 'nullA_median': float(np.median(nullA)),
             'nullA_ci': [float(np.percentile(nullA, 2.5)), float(np.percentile(nullA, 97.5))],
             'nullA_p': float((nullA >= rho_h2u).mean()),
             'nullB_n': int(len(nullB)), 'nullB_median': float(np.median(nullB)),
             'nullB_ci': [float(np.percentile(nullB, 2.5)), float(np.percentile(nullB, 97.5))],
             'nullB_p': float((nullB >= rho_h2u).mean())}

# --------------------------------------------------------------- verdict
say('\n=== verdict (criteria fixed before the run) ===')
if rho_h2 >= 0.20 and (nullA >= rho_h2u).mean() < 0.05:
    say('H2/H3 PASS -> the mechanistic sentence can be kept as a measured statement.')
    res['verdict'] = 'support'
elif abs(rho_h2) < 0.10 or (nullA >= rho_h2u).mean() >= 0.05:
    say('H2/H3 FAIL -> drop the mechanistic sentence; keep only the drug-response fact.')
    res['verdict'] = 'drop'
else:
    say('H2/H3 PARTIAL -> report as a trend with the null interval stated.')
    res['verdict'] = 'partial'

os.makedirs(OUTD, exist_ok=True)
open(os.path.join(OUTD, 'step14_drug_network_proximity.txt'), 'w', encoding='utf-8').write('\n'.join(out))
json.dump(res, open(os.path.join(OUTD, 'step14_drug_network_proximity.json'), 'w', encoding='utf-8'),
          indent=1, default=float)
tt.drop(columns=['targets']).to_csv(os.path.join(OUTD, 'step14_drug_table.csv'), index=False,
                                    float_format='%.4f')
print('\nwritten.')
