# -*- coding: utf-8 -*-
"""Figure 2 (redesigned) -- the causal network and its activation.

Six panels in the house style (作图心得与模板/00_核心规范):
  a) transcription factors with the most connections emanating   count -> capsule
  b) effectors with the most connections terminating             count -> capsule
  c) regulator x effector wiring of the core                     logical -> dot matrix
  d) Delta (tumour - control) in both Indian cohorts             signed  -> dumbbell
  e) combined significance of the nine genes                     lollipop
  f) does each of the nine reach FDR 5% in each cohort?          logical -> dot matrix

Numbers come from artefacts the manuscript already ships
(checkpoints/edge_list.csv, indian_oral/indian_genomewide_de.json,
indian_oral/oral_final_numbers.json).  The per-cohort FDR values are recomputed
here over the 2 809 measurable network genes and reproduce the manuscript's
cohort totals (1 409 / 831 / 578).
"""
import os
import sys
import csv
import json

import numpy as np

SPEC = r'C:\Users\高帅东\Desktop\作图心得与模板\00_核心规范'
sys.path.insert(0, SPEC)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import gridspec

from figstyle import (GREY, INK, PAL, TRACK, MM, capsule, card, dots,
                      haloed_text, panel_letters, tidy)
from palette import FRAME, GRID, SHADOW, TICK

# J Genet: genotype symbols italic, protein/complex/pathway names roman.  The
# decision is made per label text, so 'regulators' stays roman while 'NFKB1'
# does not (see _fig_gene_italic.py).
sys.path.insert(0, r'C:\Users\高帅东\WorkBuddy\Claw_New2')
from _fig_gene_italic import GENES as GENE_SET

# the submission tree was renamed after this figure was first drawn: the edge list
# now ships inside the package under analysis/checkpoints/
REPO = r'C:\Users\高帅东\Desktop\JGenet_OralCancer_Submission\analysis'
EDGE = os.path.join(REPO, 'checkpoints', 'edge_list.csv')
IND = r'D:/NO.1/cancer_application/data/indian_oral'
OUT = r'C:\Users\高帅东\Desktop\JGenet_OralCancer_Submission\figures_src'

CO = ['GSE85195', 'GSE23558']
NINE = ['STAT1', 'FOSL1', 'CXCL8', 'MMP9', 'E2F1', 'CXCL10', 'JUN', 'RELA', 'ETS1']
REG = ['NFKB1', 'RELA', 'STAT1', 'STAT3', 'JUN', 'FOSL1', 'SP1', 'ETS1']
TGT = ['CXCL8', 'CXCL10', 'MMP9', 'PTGS2', 'IL6', 'CCL5', 'IL1B',
       'CCND1', 'CDKN1A', 'VEGFA']
CORE19 = ['NFKB1', 'RELA', 'STAT1', 'STAT3', 'JUN', 'FOSL1', 'SP1',
          'ETS1', 'E2F1', 'CXCL8', 'CXCL10', 'MMP9', 'PTGS2', 'IL6',
          'CCL5', 'IL1B', 'CCND1', 'CDKN1A', 'VEGFA']
EMAN_HL = {'NFKB1', 'RELA', 'STAT1', 'STAT3', 'JUN', 'FOSL1'}
TERM_HL = {'CDKN1A', 'CCND1', 'BCL2', 'VEGFA'}

# ---------------------------------------------------------------- read data
FN = json.load(open(os.path.join(IND, 'oral_final_numbers.json'), encoding='utf-8'))
DE = json.load(open(os.path.join(IND, 'indian_genomewide_de.json'), encoding='utf-8'))
P, D = DE['p'], DE['delta']

genes_all, sub = set(), {}
for r in csv.DictReader(open(EDGE, encoding='utf-8')):
    s, t = r['source_gene'].upper(), r['target_gene'].upper()
    genes_all.add(s)
    genes_all.add(t)
    if s in REG and t in TGT:
        tag = 'estimator' if (r.get('source') or '').strip() == 'discovered' else 'curated'
        sub.setdefault((s, t), {})[tag] = abs(float(r['weight']))
N_EST = sum(1 for v in sub.values() if 'estimator' in v)
N_CUR = sum(1 for v in sub.values() if 'curated' in v)


def bh(pv):
    pv = np.asarray(pv, float)
    o = np.argsort(pv)
    q = np.empty(pv.size)
    prev = 1.0
    for rank in range(pv.size - 1, -1, -1):
        i = o[rank]
        prev = min(prev, pv[i] * pv.size / (rank + 1.0))
        q[i] = prev
    return q


meas = [g for g in genes_all if g in P[CO[0]] and g in P[CO[1]]]
QFDR = {c: dict(zip(meas, bh([P[c][g] for g in meas]))) for c in CO}
comb = {r[0]: r[5] for r in FN['fisher']}

# ---------------------------------------------------------------- canvas
W2, H2 = 159.2 * MM, 195.0 * MM
fig = plt.figure(figsize=(W2, H2))
gs = gridspec.GridSpec(3, 2, figure=fig, height_ratios=[0.64, 1.00, 0.55],
                       hspace=0.40, wspace=0.42, left=0.128, right=0.985,
                       top=0.972, bottom=0.068)
TITLE = dict(loc='left', fontsize=8, color=INK, pad=5)


def axis_rows(ax, names, ys, hl=frozenset(), colour=None):
    """y ticks at the positions the marks were actually drawn at.

    Signature is unchanged on purpose: all five call sites pass (ax, names, ys,
    hl) positionally.  Every label here IS a gene symbol, so each one goes
    italic; the bold/highlight flag rides on top (Arial Bold Italic exists).
    """
    ax.set_yticks(list(ys))
    ax.set_yticklabels(names, fontsize=7.5)
    for lab, g in zip(ax.get_yticklabels(), names):
        on = g in hl
        lab.set_color(colour or (PAL['mist'] if on else TICK))
        lab.set_fontweight('bold' if on else 'normal')
        lab.set_fontstyle('italic' if g in GENE_SET else 'normal')


# ---------------------------------------------------------------- a) out
ax = fig.add_subplot(gs[0, 0])
items = [(g, v) for g, v in FN['hubs_out']]
ax.set_xlim(0, max(v for _, v in items) * 1.17)
ax.set_ylim(-0.75, len(items) - 0.25)
ys = list(range(len(items)))[::-1]
for y, (g, v) in zip(ys, items):
    capsule(ax, 0.0, ax.get_xlim()[1], y, 0.58, TRACK, z=2)
    capsule(ax, 0.0, float(v), y, 0.58,
            PAL['mist'] if g in EMAN_HL else PAL['lilac'], z=3)
    haloed_text(ax, v + ax.get_xlim()[1] * 0.015, y, str(v), va='center',
                ha='left', size=7.5)
axis_rows(ax, [g for g, _ in items], ys, EMAN_HL)
ax.set_xticks([0, 100, 200, 300])
ax.set_xlabel('connections emanating')
ax.set_title('regulators', **TITLE)
tidy(ax, grid='x')
card(fig, ax)
A_ = ax

# ---------------------------------------------------------------- b) in
ax = fig.add_subplot(gs[0, 1])
items = [(g, v) for g, v in FN['hubs_in']]
ax.set_xlim(0, max(v for _, v in items) * 1.20)
ax.set_ylim(-0.75, len(items) - 0.25)
ys = list(range(len(items)))[::-1]
for y, (g, v) in zip(ys, items):
    capsule(ax, 0.0, ax.get_xlim()[1], y, 0.58, TRACK, z=2)
    capsule(ax, 0.0, float(v), y, 0.58,
            PAL['mist'] if g in TERM_HL else PAL['lilac'], z=3)
    haloed_text(ax, v + ax.get_xlim()[1] * 0.015, y, str(v), va='center',
                ha='left', size=7.5)
axis_rows(ax, [g for g, _ in items], ys, TERM_HL)
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xlabel('connections terminating')
ax.set_title('effectors', **TITLE)
tidy(ax, grid='x')
card(fig, ax)
B_ = ax

# ---------------------------------------------------------------- c) wiring
ax = fig.add_subplot(gs[1, 0])
ax.set_xlim(-0.62, len(TGT) - 0.38)
ax.set_ylim(len(REG) - 0.35, -0.65)
for j in range(len(TGT) + 1):
    ax.plot([j - 0.5] * 2, [-0.65, len(REG) - 0.35], color=GRID, lw=0.5, zorder=1)
for i in range(len(REG) + 1):
    ax.plot([-0.62, len(TGT) - 0.38], [i - 0.5] * 2, color=GRID, lw=0.5, zorder=1)
for (s, t), tags in sub.items():
    i, j = REG.index(s), TGT.index(t)
    if 'curated' in tags:
        ax.scatter([j], [i], s=16, facecolors='none', edgecolors=PAL['lilac'],
                   linewidths=0.8, zorder=3)
    if 'estimator' in tags:
        dots(ax, [j], [i], 34 + 130 * tags['estimator'], PAL['mist'], z=4)
axis_rows(ax, REG, range(len(REG)), set(NINE) & set(REG))
ax.set_xticks(range(len(TGT)))
ax.set_xticklabels(TGT, fontsize=7.5, rotation=52, ha='right')
for lab, g in zip(ax.get_xticklabels(), TGT):
    lab.set_color(INK if g in NINE else TICK)
    lab.set_fontweight('bold' if g in NINE else 'normal')
    lab.set_fontstyle('italic' if g in GENE_SET else 'normal')
ax.tick_params(length=0)
for sp in ('left', 'bottom'):
    ax.spines[sp].set_visible(False)
ax.text(0.0, 1.022, '\u25cf estimator (%d)' % N_EST, transform=ax.transAxes,
        ha='left', va='bottom', fontsize=7.5, color=PAL['mist'])
ax.text(1.0, 1.022, '\u25cb TRRUST (%d)' % N_CUR, transform=ax.transAxes,
        ha='right', va='bottom', fontsize=7.5, color=PAL['lilac'])
card(fig, ax)
C_ = ax

# ---------------------------------------------------------------- d) Delta
ax = fig.add_subplot(gs[1, 1])
n = len(CORE19)
ax.set_ylim(n - 0.35, -0.65)
ax.set_xlim(-1.30, 6.10)
ax.axvspan(-0.13, 0.13, color=GRID, zorder=0)
for k, g in enumerate(CORE19):
    d1, d2 = D[CO[0]][g], D[CO[1]][g]
    ax.plot([d1, d2], [k, k], color=SHADOW, lw=1.5, alpha=0.55, zorder=2,
            solid_capstyle='round')
    dots(ax, [d1], [k], 24, PAL['mist'], z=4)
    dots(ax, [d2], [k], 24, PAL['moss'], z=4)
ax.axvline(0.0, ls=(0, (4, 2)), color=PAL['indigo'], lw=0.9, alpha=0.6, zorder=3)
axis_rows(ax, CORE19, range(n), set(NINE) & set(CORE19))
ax.set_xticks([0, 2, 4, 6])
ax.set_xlabel(r'$\Delta$ (log$_2$, tumour $-$ control)')
ax.set_title('activation in the two Indian cohorts', **TITLE)
tidy(ax, grid=None)
h1 = ax.scatter([], [], s=24, c=PAL['mist'], zorder=5)
h2 = ax.scatter([], [], s=24, c=PAL['moss'], zorder=5)
ax.legend([h1, h2], ['GSE85195', 'GSE23558'], fontsize=7.5, frameon=False,
          loc='lower right', handletextpad=0.4, borderpad=0.2)
ax.plot([-1.30, 6.10], [8.5, 8.5], color=FRAME, lw=0.7, zorder=1)
ax.text(-1.16, 4.0, 'regulators', rotation=90, ha='center', va='center',
        fontsize=7.5, color=GREY)
ax.text(-1.16, 13.5, 'effectors', rotation=90, ha='center', va='center',
        fontsize=7.5, color=GREY)
card(fig, ax)
D_ = ax

# ---------------------------------------------------------------- e) Fisher
ax = fig.add_subplot(gs[2, 0])
order = sorted(NINE, key=lambda g: comb[g])
vals = [-np.log10(comb[g]) for g in order]
ax.set_xlim(0, max(vals) * 1.19)
ax.set_ylim(-0.75, len(order) - 0.25)
ys = list(range(len(order)))[::-1]
for y, g, v in zip(ys, order, vals):
    ax.plot([0, v], [y, y], color=PAL['mist'], lw=1.25, alpha=0.32,
            solid_capstyle='round', zorder=3)
    dots(ax, [v], [y], 32, PAL['mist'], z=4)
    haloed_text(ax, v + max(vals) * 0.026, y, '%.1f' % v, va='center',
                ha='left', size=7.5)
ax.axvline(-np.log10(0.05), ls=(0, (4, 2)), color=PAL['indigo'], lw=0.9,
           alpha=0.6, zorder=2)
axis_rows(ax, order, ys, set(order), colour=INK)
ax.set_xticks([0, 3, 6, 9])
ax.set_xlabel(r'$-\log_{10}$ combined $p$ (Fisher)')
ax.set_title('combined evidence', **TITLE)
tidy(ax, grid='x')
ax.text(-np.log10(0.05) + 0.20, len(order) - 0.85, r'$p = 0.05$', fontsize=7.5,
        color=PAL['indigo'], va='top')
card(fig, ax)
E_ = ax

# ---------------------------------------------------------------- f) FDR
ax = fig.add_subplot(gs[2, 1])
ax.set_xlim(-2.55, 3.55)
ax.set_ylim(len(NINE) - 0.35, -0.65)
ax.plot([-0.5] * 2, [-0.65, len(NINE) - 0.35], color=GRID, lw=0.5, zorder=1)
ax.plot([1.5] * 2, [-0.65, len(NINE) - 0.35], color=GRID, lw=0.5, zorder=1)
for i in range(len(NINE) + 1):
    ax.plot([-0.5, 1.5], [i - 0.5] * 2, color=GRID, lw=0.5, zorder=1)
counts = []
for c_i, c in enumerate(CO):
    k = 0
    for i, g in enumerate(NINE):
        if QFDR[c][g] < 0.05:
            k += 1
            dots(ax, [c_i], [i], 40, PAL['mist'], z=4)
        else:
            ax.scatter([c_i], [i], s=32, facecolors='white',
                       edgecolors=PAL['lilac'], linewidths=1.1, zorder=4)
    counts.append(k)
axis_rows(ax, NINE, range(len(NINE)), set(NINE), colour=INK)
ax.set_xticks([0, 1])
ax.set_xticklabels(['GSE\n%s\n%d of 9' % (c[-5:], k)
                    for c, k in zip(CO, counts)], fontsize=7.5)
ax.tick_params(length=0)
for sp in ('left', 'bottom'):
    ax.spines[sp].set_visible(False)
ax.set_title('FDR 5%, each cohort alone', **TITLE)
h1 = ax.scatter([], [], s=40, c=PAL['mist'])
h2 = ax.scatter([], [], s=32, facecolors='white', edgecolors=PAL['lilac'],
                linewidths=1.1)
ax.legend([h1, h2], [r'$q < 0.05$', 'not significant'], fontsize=7.5,
          frameon=False, loc='lower right', handletextpad=0.4, borderpad=0.2)
card(fig, ax)
F_ = ax

panel_letters(fig, [(A_, 'a'), (B_, 'b'), (C_, 'c'), (D_, 'd'), (E_, 'e'),
                    (F_, 'f')])

os.makedirs(OUT, exist_ok=True)
fig.savefig(os.path.join(OUT, 'fig2_combined.pdf'))
fig.savefig(os.path.join(OUT, 'fig2_combined.png'), dpi=400)
plt.close(fig)

print('wrote', os.path.join(OUT, 'fig2_combined.pdf'))
print('core wiring: estimator %d / curated %d' % (N_EST, N_CUR))
print('FDR per cohort:', counts)
print('Fisher -log10 p:', [(g, round(-np.log10(comb[g]), 2)) for g in order])
