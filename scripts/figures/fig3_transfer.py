# -*- coding: utf-8 -*-
"""Figure 3, redesigned -- "the edges do not transfer, the core does".

Layout: (a) and (b) share the top row, the braid (c) takes a full-width second
row, the raincloud (d) a full-width third.  Four encodings, none of which is
spent anywhere else in the paper (Fig. 2 already uses capsule bars, a dumbbell,
a lollipop and a dot matrix):

  a) the distribution of |rho| between the two partners of an edge, network
     edges against a degree-matched null, one ridge per Indian cohort
                                                                    -> density
  b) the null distribution of the sign-agreement rate, built from random pairs
     carrying the degree distribution of the edge endpoints, with the observed
     rate marked over it; the naive 50% baseline is shown for contrast
                                                                -> null curve
  c) why the overlap cannot test direction: none of the 104 estimator edges that
     share a gene pair with TRRUST can keep the curated arrow, because the merge
     drops a pair that is already present; the reference braid is the same 104
     pairs had none been dropped                                       -> braid
  d) the standardised tumour-minus-normal difference in TCGA-HNSC, the 324
     replicating core genes against 4 000 random genes           -> raincloud

All numbers recomputed from shipped artefacts; nothing copied from the previous
version of this figure.  Sources: _fig3_rho_full.py, _fig3_tcga.py and
checkpoints/edge_list.csv (re-derived here).
"""
import os
import sys
import csv
import json
from collections import Counter

import numpy as np
from scipy import stats

SPEC = r'C:\Users\高帅东\Desktop\作图心得与模板\00_核心规范'
sys.path.insert(0, SPEC)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.collections import LineCollection

from figstyle import (GREY, INK, MM, PAL, TRACK, card, dots, haloed_text,
                      panel_letters, tidy)
from palette import FRAME, GRID, SHADOW, TICK

OUT = r'C:\Users\高帅东\Desktop\JGenet_OralCancer_Submission\figures_src'
REPO = r'C:\Users\高帅东\Desktop\JGenet_OralCancer_Submission\analysis'
IND = r'D:/NO.1/cancer_application/data/indian_oral'
CO = ['GSE85195', 'GSE23558']
CC = {'GSE85195': PAL['mist'], 'GSE23558': PAL['moss']}
TITLE = dict(loc='left', fontsize=8, color=INK, pad=5)
W_MM, H_MM = 159.2, 160.0

for need in ('_fig3_rho_full.json', '_fig3_tcga.json'):
    if not os.path.exists(os.path.join(OUT, need)):
        raise SystemExit('missing %s -- run the recomputation script first' % need)
RHO = json.load(open(os.path.join(OUT, '_fig3_rho_full.json'), encoding='utf-8'))
TG = json.load(open(os.path.join(OUT, '_fig3_tcga.json'), encoding='utf-8'))

rows = list(csv.DictReader(open(os.path.join(REPO, 'checkpoints', 'edge_list.csv'),
                                encoding='utf-8')))
disc = [(r['source_gene'].upper(), r['target_gene'].upper()) for r in rows
        if (r.get('source') or '') == 'discovered']
cur = [(r['source_gene'].upper(), r['target_gene'].upper()) for r in rows
       if (r.get('source') or '') == 'TRRUST']
cur_set = set(cur)
shared = [(s, t) for (s, t) in disc if (s, t) in cur_set or (t, s) in cur_set]
N_EST, N_CUR, N_SH = len(disc), len(cur), len(shared)
N_KEEP = sum(1 for (s, t) in shared if (s, t) in cur_set)
assert (N_SH, N_KEEP) == (104, 0), (N_SH, N_KEEP)

gw = json.load(open(os.path.join(IND, 'indian_genomewide_de.json'), encoding='utf-8'))

# ---------------------------------------------------------- b) sign agreement
SIGN = {}
for acc in CO:
    d = gw['delta'][acc]
    deg = Counter()
    for (s, t) in disc:
        deg[s] += 1
        deg[t] += 1
    pool = [g for g in deg if g in d]
    sgn = np.array([1 if d[g] > 0 else -1 for g in pool])
    w = np.array([deg[g] for g in pool], float)
    w /= w.sum()
    eset = [(s, t) for (s, t) in disc if s in d and t in d]
    a = np.array([1 if d[s] > 0 else -1 for s, _ in eset])
    b = np.array([1 if d[t] > 0 else -1 for _, t in eset])
    obs = 100.0 * float((a == b).mean())
    n = len(eset)
    # Moments of the degree-matched null in closed form.  The two partners are
    # drawn independently, so the agreement rate over n pairs is Binomial/n
    # with P(agree) = p+^2 + p-^2, for the degree-weighted share p+ of up genes.
    pp = float(w[sgn > 0].sum())
    P = pp ** 2 + (1.0 - pp) ** 2
    null_mean, null_sd = 100.0 * P, 100.0 * np.sqrt(P * (1.0 - P) / n)
    p_one = float(1.0 - stats.norm.cdf((obs - null_mean) / null_sd))
    # A finite sample of draws only supplies the shape of the null histogram.
    rr = np.random.default_rng(11)
    ns = np.empty(2000)
    for k in range(2000):
        ns[k] = (sgn[rr.choice(len(pool), n, p=w)]
                 == sgn[rr.choice(len(pool), n, p=w)]).mean()
    ns *= 100.0
    edges = np.linspace(48.0, 58.0, 121)
    SIGN[acc] = {'obs': obs, 'n': n, 'null_mean': null_mean,
                 'null_sd': null_sd, 'p': p_one,
                 'hist': np.histogram(ns, bins=edges)[0].tolist(),
                 'edges': edges.tolist()}

RB = np.linspace(0.0, 1.0, 121)


def dens(h, w, sigma=2.6):
    k = int(6 * sigma) | 1
    x = np.arange(k) - k // 2
    g = np.exp(-0.5 * (x / sigma) ** 2)
    g /= g.sum()
    y = np.convolve(np.asarray(h, float), g, mode='same')
    return y / (y.max() + 1e-12) * w


fig = plt.figure(figsize=(W_MM * MM, H_MM * MM))
gs = gridspec.GridSpec(3, 2, figure=fig, width_ratios=[1.16, 1.0],
                       height_ratios=[1.15, 0.95, 0.88], hspace=0.50, wspace=0.40,
                       left=0.128, right=0.988, top=0.953, bottom=0.054)

# =========================================================== a) co-expression
ax = fig.add_subplot(gs[0, 0])
ax.set_xlim(0.0, 0.78)
ax.set_ylim(-0.72, 2.44)
ax.set_yticks([0, 1])
ax.set_yticklabels(CO, fontsize=7.5)
ax.set_xticks([0, 0.2, 0.4, 0.6])
ax.set_xlabel(r'$|\rho|$ between the partners of an edge')
for k, acc in enumerate(CO):
    y, r = k, RHO[acc]
    ax.plot([0, 0.78], [y, y], color=FRAME, lw=0.7, zorder=1)
    ho, hn = dens(r['hist_obs'], 0.86), dens(r['hist_null'], 0.86)
    ax.fill_between(RB[:-1], y, y + hn, color=PAL['lilac'], alpha=0.60, lw=0,
                    zorder=2)
    ax.plot(RB[:-1], y + hn, color=PAL['lilac'], lw=1.2, zorder=3)
    ax.fill_between(RB[:-1], y, y + ho, color=PAL['mist'], alpha=0.32, lw=0,
                    zorder=4)
    ax.plot(RB[:-1], y + ho, color=PAL['mist'], lw=1.5, zorder=5)
    haloed_text(ax, 0.762, y + 0.46, '%.3f vs %.3f'
                % (r['mean_obs'], r['mean_null']), size=7.5, va='center',
                ha='right', color=INK, fontweight='bold')
    haloed_text(ax, 0.762, y + 0.10, 'fold %.2f' % r['fold'], size=7.5,
                va='center', ha='right', color=GREY)
ax.set_title('the edges are no more co-expressed than random pairs', **TITLE)
tidy(ax, grid=None)
h = [ax.plot([], [], color=PAL['mist'], lw=1.5)[0],
     ax.plot([], [], color=PAL['lilac'], lw=1.2)[0]]
ax.legend(h, ['network edges', 'degree-matched null'], fontsize=7.5,
          frameon=False, loc='upper right', handletextpad=0.45, borderpad=0.05,
          labelspacing=0.45)
card(fig, ax)
A_ = ax

# ============================================================ b) sign of change
ax = fig.add_subplot(gs[0, 1])
ax.set_xlim(48.5, 57.4)
ax.set_ylim(-0.86, 2.30)
ax.axvline(50.0, ls=(0, (4, 2)), color=PAL['indigo'], lw=0.9, alpha=0.5, zorder=1)
ax.text(49.92, 2.20, 'the naive 50% baseline', fontsize=7.5,
        color=PAL['indigo'], va='top', ha='left')
for k, acc in enumerate(CO):
    s, y = SIGN[acc], k
    e = (np.array(s['edges'])[:-1] + np.array(s['edges'])[1:]) / 2
    ax.plot([48.5, 57.4], [y, y], color=FRAME, lw=0.7, zorder=1)
    d = dens(s['hist'], 0.80)
    ax.fill_between(e, y, y + d, color=PAL['lilac'], alpha=0.45, lw=0, zorder=2)
    ax.plot(e, y + d, color=PAL['lilac'], lw=1.4, zorder=3)
    ax.plot([s['obs'], s['obs']], [y - 0.08, y + 0.60], color=INK, lw=1.0,
            zorder=6)
    dots(ax, [s['obs']], [y + 0.62], 20, PAL['mist'], z=7)
    haloed_text(ax, s['obs'], y + 0.48, '%.1f%%' % s['obs'], size=7.5,
                va='top', ha='center', color=INK, fontweight='bold')
    haloed_text(ax, 57.3, y + 0.70, 'matched null %.1f%%   $p$ = %.2f'
                % (s['null_mean'], s['p']), size=7.5, va='center', ha='right',
                color=GREY)
ax.set_yticks([0, 1])
ax.set_yticklabels(CO, fontsize=7.5)
ax.set_xticks([50, 52, 54, 56])
ax.set_xlabel('edges whose partners move together (%)')
ax.set_title('their partners do not move together either', **TITLE)
tidy(ax, grid=None)
card(fig, ax)
B_ = ax

# ============================================================= c) the direction
ax = fig.add_subplot(gs[1, :])
ax.set_xlim(-0.38, 2.86)
ax.set_ylim(-1.00, 2.00)
ax.axis('off')
BT, BH = 0.05, 0.40
X2 = 1.60


def braid(x0, n, mask, colour, alpha, lw, pts=44):
    """mask[i] is True when thread i crosses from one track to the other."""
    nA = max(int(round(n / 2.0)), 1)
    nB = n - nA
    segs = []
    for i in range(n):
        if i < nA:
            y0 = BT + BH + (i + 0.5) / nA * BH
            y1 = BT + ((nA - 1 - i) + 0.5) / nA * BH
        else:
            y0 = BT + (i - nA + 0.5) / nB * BH
            y1 = BT + BH + ((nB - 1 - (i - nA)) + 0.5) / nB * BH
        if mask[i]:
            t = np.linspace(0.0, 1.0, pts)
            yy = y0 + (y1 - y0) * (0.5 - 0.5 * np.cos(np.pi * t))
        else:
            t, yy = np.array([0.0, 1.0]), np.array([y0, y0])
        segs.append(np.column_stack([x0 + t * 0.82, yy]))
    ax.add_collection(LineCollection(segs, colors=colour, linewidths=lw,
                                     alpha=alpha, zorder=3, capstyle='round'))


# Reference braid: the same 104 pairs if the two sets of orientations carried
# no information about each other.  Each thread crosses with probability one
# half, so K_EXP of them are expected to cross.
K_EXP = int(round(0.5 * N_SH))
_m = np.zeros(N_SH, dtype=bool)
_m[np.random.default_rng(7).permutation(N_SH)[:K_EXP]] = True

for x0, mask, col, name, hint, foot in [
        # The wording is deliberate (2026-12-12, second pass).  An earlier version
        # said "every thread crosses over / 0 of 104 keep the curated direction",
        # which announces a finding that the merge rule guarantees; the caption and
        # the text now say the panel is the residue of the drop, so the labels say
        # the same thing.
        (0.00, np.ones(N_SH, dtype=bool), PAL['mist'], 'estimator',
         'all disagree by construction',
         'none can agree: agreeing pairs are dropped'),
        (X2, _m, PAL['lilac'], 'independent',
         'half would agree if none were dropped',
         '%d of %d without the drop' % (K_EXP, N_SH))]:
    ax.plot([x0, x0], [BT, BT + 2 * BH], color=FRAME, lw=0.8, zorder=6)
    ax.plot([x0 + 0.82, x0 + 0.82], [BT, BT + 2 * BH], color=FRAME, lw=0.8,
            zorder=6)
    braid(x0, N_SH, mask, col, 0.88, 0.55)
    ax.text(x0 - 0.05, BT + 2 * BH + 0.22, 'TRRUST', fontsize=7.5, ha='right',
            va='center', color=TICK)
    ax.text(x0 + 0.87, BT + 2 * BH + 0.22, name, fontsize=7.5, ha='left',
            va='center', color=col, fontweight='bold')
    for y, lab in ((BT + BH * 1.5, 'A$\\rightarrow$B'),
                   (BT + BH * 0.5, 'B$\\rightarrow$A')):
        ax.text(x0 - 0.05, y, lab, fontsize=7.5, ha='right', va='center',
                color=TICK)
        ax.text(x0 + 0.87, y, lab, fontsize=7.5, ha='left', va='center',
                color=col)
    ax.text(x0 + 0.41, -0.32, hint, fontsize=7.5, ha='center', va='center',
            color=GREY)
    ax.text(x0 + 0.41, -0.75, foot, fontsize=7.5, ha='center', va='center',
            color=col, fontweight='bold')
ax.text(-0.38, 1.70, 'the %d estimator-proposed edges that share a gene pair '
        'with TRRUST v2' % N_SH, fontsize=7.5, ha='left', va='center',
        color=GREY)
ax.set_title('the shared pairs cannot test direction', **TITLE)
card(fig, ax)
C_ = ax

# =============================================================== d) the core
ax = fig.add_subplot(gs[2, :])
ax.set_xlim(-3.3, 4.5)
ax.set_ylim(-0.95, 2.12)
ax.axvline(0.0, ls=(0, (4, 2)), color=PAL['indigo'], lw=0.9, alpha=0.5, zorder=1)
JIT = np.random.default_rng(3)


def half_violin(vals, y, col, fill, lo, hi, width=0.70, npts=240):
    xs = np.linspace(lo, hi, npts)
    kde = stats.gaussian_kde(vals)(xs)
    ax.fill_between(xs, y, y + kde / kde.max() * width, color=col, alpha=fill,
                    lw=0, zorder=3)
    ax.plot(xs, y + kde / kde.max() * width, color=col, lw=1.2, zorder=4)


def strip(vals, y, col, show=300):
    v = np.asarray(vals)
    if len(v) > show:
        v = v[JIT.choice(len(v), show, replace=False)]
    ax.scatter(v, y - 0.07 - 0.22 * JIT.random(len(v)), s=5, c=col, alpha=0.35,
               lw=0, zorder=3)


def box(vals, y, col):
    v = np.asarray(vals)
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    ax.plot([q1, q3], [y + 0.05] * 2, color=col, lw=2.6, alpha=0.9,
            solid_capstyle='round', zorder=5)
    dots(ax, [med], [y + 0.05], 18, col, z=6)


for y, vals, col, up, sig in [
        (1, TG['core_d'], PAL['mist'], TG['up'], TG['sig']),
        (0, TG['bg_d'], PAL['lilac'], TG['bg_up'], TG['bg_sig'])]:
    ax.plot([-3.3, 4.5], [y, y], color=FRAME, lw=0.7, zorder=1)
    half_violin(np.asarray(vals), y, col, 0.30 if y else 0.20, -3.2, 4.3)
    box(vals, y, col)
    strip(vals, y, col)
    haloed_text(ax, 4.42, y + 0.92, '%.1f%% up' % up, size=7.5, ha='right',
                va='center', color=INK, fontweight='bold', hw=2.6)
    haloed_text(ax, 4.42, y + 0.44, '%.1f%% at $p < 0.05$' % sig, size=7.5,
                ha='right', va='center', color=GREY, hw=2.6)
ax.set_yticks([0, 1])
ax.set_yticklabels(['random\n(%s)' % format(TG['n_bg'], ','),
                    'Indian core\n(%d genes)' % TG['n_core']], fontsize=7.5,
                   linespacing=1.7)
for lab, y in zip(ax.get_yticklabels(), [0, 1]):
    lab.set_color(INK if y else TICK)
ax.set_xticks([-2, 0, 2, 4])
ax.set_xlabel('standardised $\\Delta$ (tumour $-$ normal, SD)')
ax.set_title('but the core transfers to TCGA-HNSC', **TITLE)
tidy(ax, grid=None)
haloed_text(ax, 4.42, -0.80, 'odds ratio %.1f' % TG['or'], size=7.5, ha='right',
            va='center', color=INK)
card(fig, ax)
D_ = ax

panel_letters(fig, [(A_, 'a'), (B_, 'b'), (C_, 'c'), (D_, 'd')])

os.makedirs(OUT, exist_ok=True)
p = os.path.join(OUT, 'fig3_transfer.pdf')
fig.savefig(p)
fig.savefig(os.path.join(OUT, 'fig3_transfer.png'), dpi=220)

print('wrote', p, os.path.getsize(p), 'bytes')
print('canvas mm %.1f x %.1f' % (W_MM, H_MM))
print('edges: estimator %s  curated %s  shared %d  keeping %d'
      % (format(N_EST, ','), format(N_CUR, ','), N_SH, N_KEEP))
for acc in CO:
    r, s = RHO[acc], SIGN[acc]
    print('%s |rho| %.4f vs %.4f fold %.3f p %.3f | signs %.2f%% vs null '
          '%.2f%% (sd %.2f) p %.3f' % (acc, r['mean_obs'], r['mean_null'],
                                       r['fold'], r['p'], s['obs'],
                                       s['null_mean'], s['null_sd'], s['p']))
print('TCGA core %d up %.1f sig %.1f | random %d up %.1f sig %.1f | OR %.2f'
      % (TG['n_core'], TG['up'], TG['sig'], TG['n_bg'], TG['bg_up'],
         TG['bg_sig'], TG['or']))
