#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figs. 1-6 do artigo (Protein Science) em layout compacto "alto impacto" (estilo Nature/Cell/Science):
largura de 2 colunas (183 mm), paineis em grade justa, cor consistente por sistema em todas as figuras
(GORE1,2T = azul #0072B2; GORE1,2T(GGS)3 = laranja #D55E00), eixos y compartilhados para comparar
sistemas, estatisticas dentro do painel, barras de cor finas. Regras da Protein Science mantidas:
Arial 8 pt, rotulos A-D maiusculos 12 pt, linhas >= 0,5 pt, RGB, TIFF 600 dpi (Figs. 5-6 tambem EPS).
Reusa os helpers de make_fig1_fig4_proteinscience.py e make_fig5_fig6_proteinscience.py.
Uso: python make_figs_modern.py
"""
import os, json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image, ImageChops, ImageDraw
import make_fig1_fig4_proteinscience as F14
import make_fig5_fig6_proteinscience as F56

MM = 1 / 25.4; W = 183 * MM
C1, C2 = '#0072B2', '#D55E00'
ROOT, PAPER, OUT = F14.ROOT, F14.PAPER, F14.OUT
F14.mpl.rcParams.update({'axes.labelpad': 2, 'xtick.major.pad': 2, 'ytick.major.pad': 2})


def L(ax, s, x=-0.02, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=12, fontweight='bold', va='bottom', ha='right')


def aap_fill(ax, x, y, xlim, xticks):
    ax.axhline(0, color='#333333', lw=0.5, zorder=1)
    ax.fill_between(x, 0, y, where=y >= 0, color='#ff4d4d', lw=0, interpolate=True, zorder=2)
    ax.fill_between(x, 0, y, where=y <= 0, color='#4d4dff', lw=0, interpolate=True, zorder=2)
    ax.plot(x, y, color='#222222', lw=0.5, zorder=3)
    ax.set_xlim(*xlim); ax.set_xticks(xticks); ax.set_xlabel('Residue'); ax.set_ylabel('AAP score')


def vkey(fig, rect):
    ax = fig.add_axes(rect)
    cm = LinearSegmentedColormap.from_list('aap', ['#0000ff', '#ffffff', '#ff0000'])
    ax.imshow(np.linspace(1, 0, 256)[:, None], aspect='auto', cmap=cm)
    ax.set_xticks([]); ax.yaxis.tick_right(); ax.set_yticks([0, 255]); ax.set_yticklabels(['High', 'Low'])
    ax.tick_params(length=0, pad=2)
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_ylabel('Aggregation propensity', fontsize=8, labelpad=3)
    return ax


def fig1():
    old = Image.open(os.path.join(ROOT, 'figuras', '_render_fig1_3', 'old_fig1_composite.png'))
    c = F14.autocrop(old, (150, 560, 800, 900)); d = F14.autocrop(old, (1090, 440, 1640, 960))
    fig = plt.figure(figsize=(W, 78 * MM))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 2.6], height_ratios=[1, 1.15], left=0.06, right=0.895, top=0.93, bottom=0.10, hspace=0.40, wspace=0.18)
    a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[0, 1])
    x, y = F14.csv_scores('fig 1A - GORE12t.csv'); aap_fill(a, x, y, (0, 22), [0, 5, 10, 15, 20])
    x, y = F14.csv_scores('Fig 1B - GORE12t_GST.csv'); aap_fill(b, x, y, (0, 320), [0, 50, 100, 150, 200, 250, 300])
    a.set_title('GORE1,2T', fontweight='bold', pad=3); b.set_title('GORE1,2T fused to GST', fontweight='bold', pad=3)
    cc = fig.add_subplot(gs[1, 0]); F14.show(cc, c); dd = fig.add_subplot(gs[1, 1]); F14.show(dd, d)
    L(a, 'A', -0.2); L(b, 'B', -0.07); L(cc, 'C', 0.0, 0.95); L(dd, 'D', 0.0, 0.95)
    vkey(fig, [0.925, 0.10, 0.014, 0.42])
    F14.save(fig, 'Figure_1')


def fig2():
    pae = np.array(json.load(open(os.path.join(PAPER, 'fold_ggsx3_full_data_0.json')))['pae'])
    B = F14.autocrop(Image.open(os.path.join(ROOT, 'figuras', '_render_fig2', 'fig2B_plddt.png')))
    C = F14.autocrop(Image.open(os.path.join(ROOT, 'figuras', '_render_fig2', 'fig2C_motifs.png')))
    fig = plt.figure(figsize=(W, 62 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.8, 1.35, 1.35], left=0.075, right=0.995, top=0.90, bottom=0.17, wspace=0.12)
    a = fig.add_subplot(gs[0, 0])
    im = a.imshow(pae, cmap='Greens_r', vmin=0, vmax=30)
    t = [0, 14, 29, 44, 59, 74]; lab = [1, 15, 30, 45, 60, 75]
    a.set_xticks(t); a.set_xticklabels(lab); a.set_yticks(t); a.set_yticklabels(lab)
    a.set_xlabel('Scored residue'); a.set_ylabel('Aligned residue')
    for s in ('top', 'right'): a.spines[s].set_visible(True)
    cb = fig.colorbar(im, ax=a, orientation='horizontal', fraction=0.06, pad=0.30, aspect=18); cb.set_label('Expected position error (Å)'); cb.set_ticks([0, 10, 20, 30])
    b = fig.add_subplot(gs[0, 1]); F14.show(b, B)
    b.legend(handles=[Patch(color='#0054d6', label='>90'), Patch(color='#65cbf3', label='70–90'), Patch(color='#ffdb13', label='50–70'), Patch(color='#ff7d45', label='<50')],
             title='pLDDT', loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=4, frameon=False, handlelength=1.0, columnspacing=1.0, title_fontsize=8, handletextpad=0.5)
    c = fig.add_subplot(gs[0, 2]); F14.show(c, C)
    c.legend(handles=[Patch(color='#d55e00', label='GORE 1/2 motifs'), Patch(color='#009e73', label='(GGS)3 spacers')],
             loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False, handlelength=1.0, columnspacing=1.2, handletextpad=0.5)
    L(a, 'A', -0.28); L(b, 'B', 0.0, 0.99); L(c, 'C', 0.0, 0.99)
    F14.save(fig, 'Figure_2')


def fig3():
    old = Image.open(os.path.join(ROOT, 'figuras', '_render_fig1_3', 'old_fig3_composite.png')).convert('RGB')
    dr = ImageDraw.Draw(old); dr.rectangle((40, 15, 92, 75), fill='white'); dr.rectangle((690, 200, 752, 400), fill='white')
    s1 = F14.autocrop(F14.clean_specks(F14.autocrop(old, (40, 15, 575, 400))), None)
    s2 = F14.autocrop(F14.clean_specks(F14.autocrop(old, (700, 15, 1270, 400))), None)
    fig = plt.figure(figsize=(W, 76 * MM))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 0.22, 1], height_ratios=[1.25, 0.9], left=0.06, right=0.895, top=0.95, bottom=0.12, hspace=0.30, wspace=0.03)
    a1 = fig.add_subplot(gs[0, 0]); F14.show(a1, s1); a2 = fig.add_subplot(gs[0, 2]); F14.show(a2, s2)
    m = fig.add_subplot(gs[0, 1]); m.axis('off'); m.set_xlim(0, 1); m.set_ylim(0, 1)
    m.text(0.5, 0.68, '180°', ha='center', va='center')
    m.add_patch(FancyArrowPatch((0.05, 0.42), (0.95, 0.42), connectionstyle='arc3,rad=-0.5', arrowstyle='-|>', mutation_scale=9, lw=0.9, color='black'))
    b = fig.add_subplot(gs[1, :]); x, y = F14.csv_scores('Fig 3B - GGS3.csv'); aap_fill(b, x, y, (0, 78), list(range(0, 80, 10)))
    L(a1, 'A', 0.0, 0.99); L(b, 'B', -0.04, 1.04)
    vkey(fig, [0.925, 0.52, 0.014, 0.40])
    F14.save(fig, 'Figure_3')


def fig4():
    p1 = Image.open(os.path.join(ROOT, 'figuras', '_render', 'boltz_pose_gore12t.png')).convert('RGB')
    p2 = Image.open(os.path.join(ROOT, 'figuras', '_render', 'boltz_pose_ggs3.png')).convert('RGB')
    bg = Image.new('RGB', p1.size, (255, 255, 255))
    bb = [ImageChops.difference(p, bg).convert('L').point(lambda v: 255 if v > 10 else 0).getbbox() for p in (p1, p2)]
    u = (min(bb[0][0], bb[1][0]) - 8, min(bb[0][1], bb[1][1]) - 8, max(bb[0][2], bb[1][2]) + 8, max(bb[0][3], bb[1][3]) + 8)
    wi, hi = u[2] - u[0], u[3] - u[1]
    h = 0.5 * W * hi / wi + 14 * MM
    fig = plt.figure(figsize=(W, h))
    gs = fig.add_gridspec(1, 2, left=0.005, right=0.995, top=0.90, bottom=0.12, wspace=0.01)
    for j, (im, t, col) in enumerate(((p1, 'DN2954 + GORE1,2T', C1), (p2, 'DN2954 + GORE1,2T(GGS)3', C2))):
        ax = fig.add_subplot(gs[0, j]); F14.show(ax, im.crop(u)); ax.set_title(t, fontweight='bold', pad=2, color=col)
        L(ax, 'AB'[j], 0.03, 0.97)
    fig.legend(handles=[Patch(color='#bfbfbf', label='Trypsin DN2954 (chain A)'), Patch(color=C1, label='GORE1,2T'),
                        Patch(color=C2, label='GORE1,2T(GGS)3'), Patch(color='#2e8b57', label='Catalytic residues (sticks)')],
               loc='lower center', ncol=4, frameon=False, handlelength=1.0, columnspacing=1.6, handletextpad=0.5)
    F14.save(fig, 'Figure_4')


def stat(ax, R, fmt, col, y=0.97):
    pm = np.array([r[:, 1].mean() for r in R])
    ax.text(0.03, y, (fmt + ' ± ' + fmt).format(pm.mean(), pm.std(ddof=1)), transform=ax.transAxes, ha='left', va='top', fontsize=8, color=col)


def ser(ax, R, col, win=5.0):
    n = min(len(r) for r in R); t = R[0][:n, 0]; w = max(1, int(round(win / (t[1] - t[0]))))
    S = np.array([F56.smooth(r[:n, 1], w) for r in R]); m = S.mean(0); sd = S.std(0, ddof=1); k = 10
    for s in S: ax.plot(t[::k], s[::k], color='#b3b3b3', lw=0.5, zorder=2)
    ax.fill_between(t[::k], (m - sd)[::k], (m + sd)[::k], color=F56.tint(col, 0.25), lw=0, zorder=1)
    ax.plot(t[::k], m[::k], color=col, lw=1.2, zorder=3)
    ax.set_xlim(0, 200)


def headroom(axs, f=1.3):
    lo = min(a.get_ylim()[0] for a in axs); hi = max(a.get_ylim()[1] for a in axs)
    for a in axs: a.set_ylim(lo, lo + (hi - lo) * f)


def fig5(outdir):
    fig, axes = plt.subplots(2, 4, figsize=(W, 82 * MM))
    fig.subplots_adjust(left=0.115, right=0.995, top=0.93, bottom=0.10, wspace=0.42, hspace=0.42)
    SYS = [('GORE1,2T', 'DN2954-GORE1-2T', 21, C1), ('GORE1,2T(GGS)3', 'DN2954-GORE1-2T-GGS3', 75, C2)]
    spec = [('rmsd_backbone.xvg', 'Backbone RMSD (nm)', '{:.2f}'), ('rmsd_ligante.xvg', 'Ligand RMSD (nm)', '{:.2f}'), ('gyrate.xvg', 'Rg (nm)', '{:.2f}')]
    for i, (name, d, ll, col) in enumerate(SYS):
        for j, (f, yl, fmt) in enumerate(spec):
            R = F56.reps(d, f); ax = axes[i, j]; ser(ax, R, col); ax.set_ylabel(yl)
            ax.set_xlabel('Time (ns)' if i == 1 else ''); ax.set_xticks([0, 100, 200])
            if i == 0: ax.tick_params(labelbottom=True)
        R = F56.reps(d, 'rmsf_residuos.xvg'); ax = axes[i, 3]
        n = min(len(r) for r in R); res = R[0][:n, 0]; V = np.array([r[:n, 1] for r in R]); m = V.mean(0); sd = V.std(0, ddof=1)
        cols = np.array(['#8c8c8c'] * n, dtype=object); cols[-ll:] = col
        ax.bar(res, m, width=1.0, color=list(cols), lw=0, zorder=2); ax.errorbar(res, m, yerr=sd, fmt='none', ecolor='#444444', elinewidth=0.4, zorder=3)
        ax.set_xlim(res.min() - 1, res.max() + 1); ax.set_ylabel('RMSF (nm)'); ax.set_xlabel('Residue' if i == 1 else '')
    for j in range(4):
        pair = [axes[0, j], axes[1, j]]; lo = 0
        for a in pair: a.set_ylim(bottom=lo if j in (1, 3) else None)
        headroom(pair, 1.28)
    for i, (name, d, ll, col) in enumerate(SYS):
        for j, (f, yl, fmt) in enumerate(spec):
            stat(axes[i, j], F56.reps(d, f), fmt, col)
        axes[i, 0].annotate(name, xy=(-0.50, 0.5), xycoords='axes fraction', rotation=90, ha='center', va='center', fontweight='bold', color=col)
    from matplotlib.patches import Patch as P
    axes[0, 3].legend(handles=[P(color='#8c8c8c', label='Receptor'), P(color=C1, label='Peptide')], frameon=False, loc='upper left', handlelength=1.0, borderaxespad=0.2)
    for j, s in enumerate('ABCD'): L(axes[0, j], s, -0.18 if j else -0.42, 1.04)
    F56.save(fig, outdir, 'Figure_5')


def fig6(outdir):
    fig, axes = plt.subplots(1, 3, figsize=(W, 56 * MM))
    fig.subplots_adjust(left=0.095, right=0.985, top=0.90, bottom=0.30, wspace=0.30)
    SYS = [('GORE1,2T', 'DN2954-GORE1-2T', C1), ('GORE1,2T(GGS)3', 'DN2954-GORE1-2T-GGS3', C2)]
    ax = axes[0]
    for k, (name, d, col) in enumerate(SYS):
        R = F56.reps(d, 'numcont.xvg'); ser(ax, R, col)
        pm = np.array([r[:, 1].mean() for r in R])
        ax.text(0.03, 0.97 - 0.11 * k, f'{pm.mean():.0f} ± {pm.std(ddof=1):.0f}', transform=ax.transAxes, va='top', color=col)
    ax.set_xlabel('Time (ns)'); ax.set_ylabel('Contacts (< 0.4 nm)'); ax.set_xticks([0, 100, 200])
    ax.legend(handles=[Patch(color=C1, label='GORE1,2T'), Patch(color=C2, label='GORE1,2T(GGS)3')], loc='upper center', bbox_to_anchor=(0.5, -0.30), ncol=2, frameon=False, handlelength=1.0, columnspacing=1.2, handletextpad=0.5)
    names = [('His79', 'dist_r1.xvg', '#009E73'), ('Asp126', 'dist_r2.xvg', '#0072B2'), ('Ser222', 'dist_r3.xvg', '#D55E00'), ('Asp216 (S1)', 'dist_r4.xvg', '#E69F00')]
    for k, (name, d, col) in enumerate(SYS):
        ax = axes[k + 1]
        for lab, f, c in names:
            R = F56.reps(d, f); n = min(len(r) for r in R); t = R[0][:n, 0]; w = int(round(5.0 / (t[1] - t[0])))
            S = np.array([F56.smooth(r[:n, 1], w) for r in R]); m = S.mean(0); sd = S.std(0, ddof=1)
            ax.fill_between(t[::10], (m - sd)[::10], (m + sd)[::10], color=F56.tint(c, 0.18), lw=0)
            ax.plot(t[::10], m[::10], color=c, lw=1.0, label=lab)
        ax.axhline(0.5, ls='--', color='#888888', lw=0.6); ax.set_xlim(0, 200); ax.set_xticks([0, 100, 200])
        ax.set_xlabel('Time (ns)'); ax.set_ylabel('Min. distance (nm)'); ax.set_title(name, fontweight='bold', color=col, pad=3)
    lo = 0; hi = max(a.get_ylim()[1] for a in axes[1:])
    for a in axes[1:]: a.set_ylim(lo, hi)
    h, l = axes[1].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, ncol=4, loc='lower center', bbox_to_anchor=(0.68, 0.0), columnspacing=1.6, handlelength=1.4, handletextpad=0.5)
    for a, s in zip(axes, 'ABC'): L(a, s, -0.22 if a is not axes[0] else -0.20)
    F56.save(fig, outdir, 'Figure_6')


if __name__ == '__main__':
    fig1(); fig2(); fig3(); fig4(); fig5(OUT); fig6(OUT)
