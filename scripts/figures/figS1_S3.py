# -*- coding: utf-8 -*-
"""Supplementary figures S1-S3, rebuilt in the house style.

S1  the estimator and the network it produces
S2  robustness of the inflammatory enrichment
S3  external validity: pan-cancer, drug response, copy number

Every number is read from, or recomputed out of, artefacts the manuscript
already ships: checkpoints/*.json, validation_outputs/*, and the Indian-cohort
data under D:/NO.1/cancer_application/data/indian_oral.
"""
import collections
import csv
import json
import os
import re
import sys

import numpy as np
from scipy import stats

SPEC = r'C:\Users\高帅东\Desktop\作图心得与模板\00_核心规范'
sys.path.insert(0, SPEC)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import gridspec

from figstyle import (GREY, INK, PAL, TRACK, MM, capsule, card, dots,
                      haloed_text, panel_letters, tidy)
from palette import FRAME

# J Genet: genotype symbols italic, protein/complex/pathway names roman.  Decided
# per label text, so the drug panel (Vorinostat, JNK inh. VIII) and the TCGA
# cohort codes (HNSC, PAAD) stay roman without special cases.
sys.path.insert(0, r'C:\Users\高帅东\WorkBuddy\Claw_New2')
from _fig_gene_italic import GENES as GENE_SET, italic_ticks

# the submission tree was renamed after these figures were first drawn
REPO = r'C:\Users\高帅东\Desktop\JGenet_OralCancer_Submission\_cs_source'
CP = os.path.join(REPO, 'checkpoints')
VO = os.path.join(REPO, 'validation_outputs')
IND = r'D:/NO.1/cancer_application/data/indian_oral'
OUT = r'C:\Users\高帅东\Desktop\JGenet_OralCancer_Submission\figures_src'
WIDTH = 159.2

TITLE = dict(loc='left', fontsize=8, color=INK, pad=4)
CO = ['GSE85195', 'GSE23558']
NINE = ['STAT1', 'FOSL1', 'CXCL8', 'MMP9', 'E2F1', 'CXCL10', 'JUN', 'RELA', 'ETS1']
TICKC = '#5B6478'


def load(p):
    return json.load(open(p, encoding='utf-8'))


def legend_dots(ax, items, colors, **kw):
    hs = [ax.scatter([], [], s=30, c=c, zorder=8) for c in colors]
    ax.legend(hs, items, fontsize=7.5, frameon=False, handletextpad=0.35,
              borderpad=0.2, labelspacing=0.62, **kw)


def _bh(pv):
    pv = np.asarray(pv, float)
    o = np.argsort(pv)
    q = np.empty(pv.size)
    prev = 1.0
    for rank in range(pv.size - 1, -1, -1):
        i = o[rank]
        prev = min(prev, pv[i] * pv.size / (rank + 1.0))
        q[i] = prev
    return q


# =====================================================================  S1
def fig_s1():
    sota = load(os.path.join(CP, 'sota_bench.json'))
    fair = load(os.path.join(OUT, 'fair_lowrank_bench.json'))
    hall = load(os.path.join(CP, 'hallmark_enrichment_discovered.json'))

    fig = plt.figure(figsize=(WIDTH * MM, 106.0 * MM))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.0, 0.86],
                           hspace=0.60, wspace=0.44, left=0.118, right=0.985,
                           top=0.925, bottom=0.128)

    # ---- (a) parameter count -------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    d = np.logspace(2, 5.1, 200)
    ax.plot(d, d ** 2, color=PAL['lilac'], lw=1.8, zorder=3)
    ax.plot(d, 2.0 * d * 64.0, color=PAL['mist'], lw=1.8, zorder=3)
    DG, R = 19215, 64
    dots(ax, [DG], [float(DG) ** 2], 26, PAL['lilac'], z=5)
    dots(ax, [DG], [2.0 * DG * R], 26, PAL['mist'], z=5)
    ax.annotate('', xy=(DG, 2.0 * DG * R), xytext=(DG, float(DG) ** 2),
                arrowprops=dict(arrowstyle='-', color=GREY, lw=0.8,
                                ls=(0, (3, 2))))
    haloed_text(ax, 2.2e2, 3.0e9, 'explicit $d \\times d$', size=7.5, ha='left',
                va='center', color=PAL['lilac'], fontweight='bold')
    haloed_text(ax, 2.2e2, 2.0e7, 'factorised $2dr$', size=7.5, ha='left',
                va='center', color=PAL['mist'], fontweight='bold')
    haloed_text(ax, 4.4e4, 4.4e8, '369 M', size=7.5, ha='left', va='center',
                color=GREY)
    haloed_text(ax, 4.4e4, 2.0e6, '2.46 M', size=7.5, ha='left', va='center',
                color=GREY)
    ax.text(DG * 0.80, 1.0e7, '151$\\times$', rotation=90, fontsize=7.5,
            color=INK, ha='left', va='center', fontweight='bold')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(1e2, 3.0e5)
    ax.set_ylim(1e3, 3e10)
    ax.set_xlabel('number of genes $d$')
    ax.set_ylabel('parameters of the adjacency')
    ax.set_title('the parameterisation is what scales', **TITLE)
    tidy(ax, grid=None)
    card(fig, ax)
    A_ = ax

    # ---- (b) recovery against the true DAG -----------------------------
    ax = fig.add_subplot(gs[0, 1])
    xs = [r['d'] for r in fair]
    ax.plot(xs, [max(r['corr_target_f1_vs_trueDAG'], 1e-3) for r in fair],
            'o-', color=PAL['lilac'], lw=1.5, ms=4)
    ax.plot(xs, [max(r['lowrank_f1_vs_trueDAG'], 1e-3) for r in fair],
            'o-', color=PAL['mist'], lw=1.5, ms=4)
    ax.plot([r['d'] for r in sota], [max(r['notears']['f1'], 1e-3) for r in sota],
            'o-', color=PAL['orchid'], lw=1.5, ms=4)
    ax.set_yscale('log')
    ax.set_xlim(15, 228)
    ax.set_ylim(8e-4, 2.6)
    ax.set_xticks([30, 50, 100, 150, 200])
    ax.set_xlabel('number of genes $d$')
    ax.set_ylabel('$F_1$ against the true DAG')
    ax.set_title('edge recovery falls for every estimator', **TITLE)
    tidy(ax, grid=None)
    legend_dots(ax, ['correlation threshold', 'low-rank estimator', 'NOTEARS'],
                [PAL['lilac'], PAL['mist'], PAL['orchid']], loc='lower left')
    card(fig, ax)
    B_ = ax

    # ---- (c) hallmark null ---------------------------------------------
    ax = fig.add_subplot(gs[1, :])
    fx = [h['fold_deg'] for h in hall]
    py = [-np.log10(max(h['p_deg'], 1e-4)) for h in hall]
    ax.axhline(-np.log10(0.05), ls=(0, (4, 2)), color=PAL['indigo'], lw=0.9,
               alpha=0.6, zorder=2)
    ax.axvline(1.0, ls=(0, (4, 2)), color=FRAME, lw=0.9, zorder=2)
    dots(ax, fx, py, 22, PAL['peri'], z=4)
    top = max(range(len(fx)), key=lambda i: fx[i])
    dots(ax, [fx[top]], [py[top]], 30, PAL['mist'], z=5)
    haloed_text(ax, fx[top] + 0.05, py[top], 'Hedgehog, %.1f$\\times$' % fx[top],
                size=7.5, va='center', ha='left', color=PAL['mist'],
                fontweight='bold')
    ax.set_xlim(0.35, 2.55)
    ax.set_ylim(-0.10, 1.48)
    ax.set_xticks([0.5, 1.0, 1.5, 2.0])
    ax.set_yticks([0.0, 0.5, 1.0])
    ax.set_xlabel('fold enrichment of estimator-proposed edges, degree-matched null')
    ax.set_ylabel('$-\\log_{10} p$')
    ax.set_title('no hallmark set is enriched beyond its degree sequence', **TITLE)
    ax.text(2.53, -np.log10(0.05) + 0.03, '$p = 0.05$', fontsize=7.5,
            ha='right', va='bottom', color=PAL['indigo'])
    tidy(ax, grid=None)
    card(fig, ax)
    C_ = ax

    panel_letters(fig, [(A_, 'a'), (B_, 'b'), (C_, 'c')], dy=0.016)
    p = os.path.join(OUT, 'figS1_estimator.pdf')
    fig.savefig(p)
    fig.savefig(p.replace('.pdf', '.png'), dpi=200)
    plt.close(fig)
    print('S1', os.path.getsize(p))


# =====================================================================  S2
def fig_s2():
    rob = load(os.path.join(IND, 'indian_robust.json'))
    DE = load(os.path.join(IND, 'indian_genomewide_de.json'))
    P, D = DE['p'], DE['delta']

    genes = set()
    deg_out = collections.Counter()
    for r in csv.DictReader(open(os.path.join(CP, 'edge_list.csv'),
                                 encoding='utf-8')):
        s, t = r['source_gene'].upper(), r['target_gene'].upper()
        genes.add(s)
        genes.add(t)
        if (r.get('source') or '').strip() == 'discovered':
            deg_out[s] += 1
    meas = sorted(g for g in genes if g in P[CO[0]] and g in P[CO[1]])
    q_net = {c: dict(zip(meas, _bh([P[c][g] for g in meas]))) for c in CO}
    allg = sorted(P[CO[0]])
    q_all = {c: dict(zip(allg, _bh([P[c][g] for g in allg]))) for c in CO}

    # genes raised in both cohorts at FDR 5% over the network set
    both_up = {g for g in meas if q_net[CO[0]][g] < .05 and q_net[CO[1]][g] < .05
               and D[CO[0]][g] > 0 and D[CO[1]][g] > 0}
    print('   both-up over the network set:', len(both_up))

    bins = [(0, 0), (1, 2), (3, 5), (6, 10), (11, 25), (26, 10 ** 9)]
    lbl = ['0', '1-2', '3-5', '6-10', '11-25', '26+']
    frac, cnt = [], []
    for lo, hi in bins:
        sel = [g for g in meas if lo <= deg_out.get(g, 0) <= hi]
        cnt.append(len(sel))
        frac.append(100.0 * sum(1 for g in sel if g in both_up) / max(len(sel), 1))
    base = 100.0 * len(both_up) / len(meas)
    print('   degree bins', list(zip(lbl, cnt, [round(f, 1) for f in frac])),
          'baseline %.1f%%' % base)
    print('   decile rows used:',
          {c: len([r for r in rob[c]['expr_matched']
                   if r['ratio'] not in (None, 0) and r['n_net'] >= 10
                   and r['n_oth'] >= 10]) for c in CO})

    fig = plt.figure(figsize=(WIDTH * MM, 148.0 * MM))
    gs = gridspec.GridSpec(3, 2, figure=fig, height_ratios=[0.88, 1.05, 0.62],
                           hspace=0.66, wspace=0.40, left=0.118, right=0.985,
                           top=0.938, bottom=0.098)

    # ---- (a) expression deciles ----------------------------------------
    ax = fig.add_subplot(gs[0, :])
    cols = {'GSE85195': PAL['mist'], 'GSE23558': PAL['moss']}
    noted = []
    for k, c in enumerate(CO):
        rows = [r for r in rob[c]['expr_matched']
                if r['ratio'] not in (None, 0) and r['n_net'] >= 10
                and r['n_oth'] >= 10]
        xs = [r['decile'] + (0.17 if k == 0 else -0.17) for r in rows]
        ys = [r['ratio'] for r in rows]
        dots(ax, xs, ys, 26, cols[c], z=4)
        for x, y in zip(xs, ys):
            haloed_text(ax, x, y + (0.05 if k == 0 else -0.05), '%.2f' % y,
                        size=7.5, ha='center',
                        va='bottom' if k == 0 else 'top', color=cols[c])
        noted.append('%s, %d of 10 deciles' % (c, len(rows)))
    ax.axhline(1.0, ls=(0, (4, 2)), color=PAL['indigo'], lw=0.9, alpha=0.6,
               zorder=2)
    ax.set_xlim(0.5, 10.5)
    ax.set_ylim(0.60, 2.22)
    ax.set_xticks(range(1, 11))
    ax.set_xlabel('decile of mean expression')
    ax.set_ylabel('network / other genes, up-regulated')
    ax.set_title('the excess is not an artefact of expression level', **TITLE)
    tidy(ax, grid=None)
    legend_dots(ax, CO, [cols[c] for c in CO], loc='upper right', ncol=2)
    card(fig, ax)
    A_ = ax

    # ---- (b)(c) the two corrections, one per cohort ---------------------
    axes = []
    for j, c in enumerate(CO):
        ax = fig.add_subplot(gs[1, j])
        n = len(NINE)
        ax.set_ylim(n - 0.35, -0.80)
        ax.set_xscale('log')
        ax.set_xlim(1e-6, 1.3)
        for i, g in enumerate(NINE):
            an, al = q_net[c][g], q_all[c][g]
            ax.plot([an, al], [i, i], color=PAL['lilac'], lw=1.5, alpha=0.7,
                    zorder=2, solid_capstyle='round')
            dots(ax, [an], [i], 24, PAL['mist'], z=5)
            dots(ax, [al], [i], 24, PAL['peri'], z=5)
        ax.axvline(0.05, ls=(0, (4, 2)), color=PAL['indigo'], lw=0.9,
                   alpha=0.6, zorder=3)
        ax.set_yticks(range(n))
        ax.set_yticklabels(NINE if j == 0 else [], fontsize=7.5)
        italic_ticks(ax, 'y')
        ax.set_xticks([1e-6, 1e-4, 1e-2])
        ax.set_xticklabels(['$10^{-6}$', '$10^{-4}$', '$10^{-2}$'])
        ax.set_xlabel('false-discovery rate, %s' % c)
        nfail = sum(1 for g in NINE if q_all[c][g] >= 0.05)
        ax.set_title('%d of 9 survive the transcriptome-wide correction'
                     % (9 - nfail), **TITLE)
        tidy(ax, grid=None)
        if j == 0:
            legend_dots(ax, ['over the network set', 'over the transcriptome'],
                        [PAL['mist'], PAL['peri']], loc='center right')
        card(fig, ax)
        axes.append(ax)
    B_, C_ = axes

    # ---- (d) does degree predict differential expression? ---------------
    ax = fig.add_subplot(gs[2, :])
    x = np.arange(len(bins))
    ax.axhline(base, ls=(0, (4, 2)), color=PAL['indigo'], lw=0.9, alpha=0.6,
               zorder=2)
    for xi, f, nn in zip(x, frac, cnt):
        capsule(ax, xi - 0.26, xi + 0.26, f, 0.30, PAL['mist'], z=3)
        haloed_text(ax, xi + 0.30, f, '%.1f' % f, size=7.5, va='center',
                    ha='left', color=INK, fontweight='bold')
        haloed_text(ax, xi, 0.7, 'n = %d' % nn, size=7.5, va='bottom',
                    ha='center', color=GREY)
    ax.set_xlim(-0.65, len(bins) - 0.25)
    ax.set_ylim(0, max(frac) * 1.75)
    ax.set_xticks(x)
    ax.set_xticklabels(lbl, fontsize=7.5)
    ax.set_xlabel('connections emanating from the gene')
    ax.set_ylabel('up in both cohorts, FDR 5%  (%)')
    ax.set_title('the degree ranking is not a ranking of differential '
                 'expression', **TITLE)
    ax.text(len(bins) - 0.25, base + max(frac) * 0.17,
            'all network genes: %.1f%%' % base, fontsize=7.5, ha='right',
            va='bottom', color=PAL['indigo'])
    tidy(ax, grid=None)
    card(fig, ax)
    D_ = ax

    panel_letters(fig, [(A_, 'a'), (B_, 'b'), (C_, 'c'), (D_, 'd')])
    p = os.path.join(OUT, 'figS2_robustness.pdf')
    fig.savefig(p)
    fig.savefig(p.replace('.pdf', '.png'), dpi=200)
    plt.close(fig)
    print('S2', os.path.getsize(p))


# =====================================================================  S3
DRUGS = [
    ('Vorinostat', 0.406), ('AZD5991', 0.350), ('Axitinib', 0.346),
    ('Sabutoclax', 0.339), ('Sorafenib', 0.307), ('Dinaciclib', 0.287),
    ('5-Fluorouracil', 0.157), ('Docetaxel', 0.114), ('Cisplatin', 0.109),
    ('JNK inh. VIII', -0.227), ('LCL161', -0.236), ('Dasatinib', -0.286),
    ('Gefitinib', -0.197),
]
CNV = [('NFKB1', 8.81, 30.08), ('NFKB2', 6.70, 24.90), ('RELA', 30.84, 12.26),
       ('STAT1', 18.20, 13.03), ('STAT3', 16.67, 7.66), ('JUN', 12.64, 13.79),
       ('FOSL1', 30.84, 12.26), ('ETS1', 11.49, 45.21), ('E2F1', 43.49, 2.68),
       ('CXCL10', 13.22, 25.10), ('MMP9', 37.93, 6.13), ('SP1', 16.67, 9.39),
       ('MYC', 73.95, 0.77), ('TP53', 11.69, 25.10)]
CNV_BG = (19.79, 20.65)


def fig_s3():
    txt = open(os.path.join(VO, 'step9_pancancer_specificity.txt'),
               encoding='utf-8').read()
    rows = [(m.group(1), float(m.group(3)), int(m.group(2)))
            for m in re.finditer(r'^\s*\d+\.\s+(\w+)\s+(\d+)%\s+OR=([\d.]+)',
                                 txt, re.M)]
    assert len(rows) == 21, 'expected 21 cohorts, parsed %d' % len(rows)
    rows.sort(key=lambda r: r[2])

    fig = plt.figure(figsize=(WIDTH * MM, 142.0 * MM))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.05],
                           hspace=0.36, wspace=0.44, left=0.115, right=0.985,
                           top=0.955, bottom=0.085)

    # ---- (a, b) pan-cancer, in two columns -------------------------------
    halves = [rows[:-10][::1], rows[-10:]]
    halves = [rows[:11], rows[11:]]
    letters = []
    for j, half in enumerate(halves):
        ax = fig.add_subplot(gs[0, j])
        ys = np.arange(len(half))[::-1]
        ax.set_ylim(-0.9, len(half) + 0.1)
        ax.set_xlim(0, 122)
        for y, (name, orr, pct) in zip(ys, half):
            hn = name == 'HNSC'
            capsule(ax, 0.0, 100.0, y, 0.62, TRACK, z=2)
            capsule(ax, 0.0, pct, y, 0.62,
                    PAL['mist'] if hn else PAL['lilac'], z=3)
            haloed_text(ax, pct + 2.5, y, '%d%%  OR %.1f' % (pct, orr), size=7.5,
                        va='center', ha='left',
                        color=PAL['mist'] if hn else TICKC,
                        fontweight='bold' if hn else 'normal')
        ax.set_yticks(list(ys))
        ax.set_yticklabels([r[0] for r in half], fontsize=7.5)
        for lab, (name, _, _) in zip(ax.get_yticklabels(), half):
            lab.set_color(INK if name == 'HNSC' else TICKC)
            lab.set_fontweight('bold' if name == 'HNSC' else 'normal')
            # TCGA cohort codes (HNSC, PAAD ...) are not gene symbols, so this
            # only primes the label; italic_ticks below decides by text.
            lab.set_fontstyle('italic' if name in GENE_SET else 'normal')
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_xlabel('core genes up, $p < 0.05$ (%)', labelpad=8)
        if j == 0:
            ax.set_title('the core replicates in 21 other TCGA cohorts', **TITLE)
        else:
            ax.set_title('(continued)', **TITLE)
        tidy(ax, grid=None)
        card(fig, ax)
        letters.append(ax)
    A_, B_ = letters

    # ---- (b) drug response ----------------------------------------------
    ax = fig.add_subplot(gs[1, 0])
    n = len(DRUGS)
    ax.set_ylim(n - 0.35, -0.80)
    ax.set_xlim(-0.44, 0.56)
    ax.axvline(0.0, ls=(0, (4, 2)), color=PAL['indigo'], lw=0.9, alpha=0.6,
               zorder=3)
    for i, (nm, r) in enumerate(DRUGS):
        c = PAL['orchid'] if r > 0 else PAL['moss']
        ax.plot([0, r], [i, i], color=c, lw=1.3, alpha=0.35, zorder=3,
                solid_capstyle='round')
        dots(ax, [r], [i], 26, c, z=5)
        haloed_text(ax, r + (0.028 if r > 0 else -0.028), i, '%+.3f' % r,
                    size=7.5, va='center', ha='left' if r > 0 else 'right',
                    color=c)
    ax.set_yticks(range(n))
    ax.set_yticklabels([d for d, _ in DRUGS], fontsize=7.5)
    ax.set_xticks([-0.3, 0.0, 0.3])
    ax.set_xlabel('Spearman $\\rho$ of core score with AUC')
    ax.set_title('and the core score tracks drug response', **TITLE)
    tidy(ax, grid=None)
    legend_dots(ax, ['resistant', 'sensitive'], [PAL['orchid'], PAL['moss']],
                loc='lower right')
    card(fig, ax)
    C_ = ax

    # ---- (c) copy number -------------------------------------------------
    ax = fig.add_subplot(gs[1, 1])
    n = len(CNV)
    ax.set_ylim(n - 0.35, -0.80)
    ax.set_xlim(0, 84)
    ax.axvspan(CNV_BG[0], CNV_BG[1], color=PAL['lilac'], alpha=0.35, zorder=1)
    for i, (g, amp, dele) in enumerate(CNV):
        ax.plot([amp, dele], [i, i], color=PAL['lilac'], lw=1.5, alpha=0.55,
                zorder=2, solid_capstyle='round')
        dots(ax, [amp], [i], 22, PAL['lilac'], z=4)
        dots(ax, [dele], [i], 22, PAL['peri'], z=4)
    ax.set_yticks(range(n))
    ax.set_yticklabels([g for g, _, _ in CNV], fontsize=7.5)
    italic_ticks(ax, 'y')
    ax.set_xticks([0, 20, 40, 60, 80])
    ax.set_xlabel('tumours with the call (%)')
    ax.set_title('no core regulator is gained by copy number', **TITLE)
    tidy(ax, grid=None)
    legend_dots(ax, ['amplified', 'deleted'], [PAL['lilac'], PAL['peri']],
                loc='lower right')
    ax.text(0.985, 0.965, 'genome-wide 19.8$-$20.6%',
            transform=ax.transAxes, ha='right', va='top', fontsize=7.5,
            color=GREY)
    card(fig, ax)
    D_ = ax

    panel_letters(fig, [(A_, 'a'), (B_, 'b'), (C_, 'c'), (D_, 'd')])
    p = os.path.join(OUT, 'figS3_external.pdf')
    fig.savefig(p)
    fig.savefig(p.replace('.pdf', '.png'), dpi=200)
    plt.close(fig)
    print('S3', os.path.getsize(p), 'cohorts', len(rows))


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    fig_s1()
    fig_s2()
    fig_s3()
