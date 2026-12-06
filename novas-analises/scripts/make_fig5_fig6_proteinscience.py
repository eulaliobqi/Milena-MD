#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figs. 5 e 6 do artigo (Protein Science) a partir dos .xvg brutos da triplicata.

Especificação: Author Guidelines da Protein Science (lidas em 06/12/2026, secoes 14-15):
  - SÓ .EPS ou .TIFF (PDF/PNG/JPG inaceitaveis); sem figura embutida no texto
  - Helvetica/Arial 8-10 pt; rotulos de painel A, B, C... MAIUSCULOS em 12 pt
  - linhas >= 0,5 pt; cor RGB, >= 300 dpi (line art 1200 dpi EPS; combo 600 dpi TIFF)
  - chave de cores DENTRO da figura; legenda curta, sem metodos
  - largura 180 mm (composto de varios paineis; coluna unica nao especificada)
  - saida: Figure_5.eps + Figure_5.tiff (600 dpi RGB, LZW); previa PNG em _preview/
  - EPS nao suporta transparencia: bandas sao desenhadas em cor opaca clara
Estatística: banda = SD AMOSTRAL (n-1) ENTRE as 3 réplicas, em cada instante,
suavizada por média móvel de 5 ns (curva fina = cada réplica, suavizada igual).
Os valores "média ± SD" dos painéis são médias por réplica ± SD entre réplicas.

Uso: make_fig5_fig6_proteinscience.py --outdir novas-analises/figuras/proteinscience
"""
import argparse, os, sys
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SYS = [('GORE1,2T', 'DN2954-GORE1-2T', 21), ('GORE1,2T(GGS)3', 'DN2954-GORE1-2T-GGS3', 75)]
MM = 1 / 25.4
OI = dict(blue='#0072B2', orange='#E69F00', green='#009E73', verm='#D55E00',
          purple='#CC79A7', sky='#56B4E9', yellow='#F0E442', black='#000000')
REP_COL = ['#7f7f7f', '#aaaaaa', '#cccccc']

mpl.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 9, 'xtick.labelsize': 8,
    'ytick.labelsize': 8, 'legend.fontsize': 8, 'axes.linewidth': 0.6,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5,
    'ytick.major.size': 2.5, 'lines.linewidth': 1.0, 'pdf.fonttype': 42, 'ps.fonttype': 42,
    'axes.spines.top': False, 'axes.spines.right': False,
})


def ld(path):
    rows = []
    for ln in open(path):
        if ln[0] in '#@' or not ln.strip():
            continue
        rows.append([float(x) for x in ln.split()])
    return np.array(rows)


def tint(color, a):
    """Mistura a cor com branco (equivale a alpha=a sobre fundo branco; EPS nao tem transparencia)."""
    r, g, b = mpl.colors.to_rgb(color)
    return (1 - a + a * r, 1 - a + a * g, 1 - a + a * b)


def smooth(v, w):
    pad = w // 2
    vp = np.pad(v.astype(float), (pad, w - pad - 1), mode='edge')
    cs = np.cumsum(np.insert(vp, 0, 0.0))
    return ((cs[w:] - cs[:-w]) / w)[:len(v)]


def reps(d, fname):
    base = os.path.join(ROOT, d, 'md', 'analise_triplicata_raw')
    return [ld(os.path.join(base, f'r{i}', fname)) for i in (1, 2, 3)]


def series_panel(ax, R, color, ylabel, unit='nm', fmt='{:.3f}', win_ns=5.0):
    t = R[0][:, 0]
    n = min(len(r) for r in R)
    t = t[:n]
    dt = t[1] - t[0]
    w = max(1, int(round(win_ns / dt)))
    V = np.array([r[:n, 1] for r in R])
    S = np.array([smooth(v, w) for v in V])
    m = S.mean(0); sd = S.std(0, ddof=1)
    k = 10  # plota 1 ponto a cada 0,1 ns (EPS < 10 MB; sem perda visivel apos suavizar 5 ns)
    for s, c in zip(S, REP_COL):
        ax.plot(t[::k], s[::k], color=c, lw=0.6, zorder=2)
    ax.fill_between(t[::k], (m - sd)[::k], (m + sd)[::k], color=tint(color, 0.25), lw=0, zorder=1)
    ax.plot(t[::k], m[::k], color=color, lw=1.4, zorder=3)
    pm = V.mean(1)
    ax.text(1.0, 1.02, ('mean ± SD (n = 3): ' + fmt + ' ± ' + fmt + ' ' + unit).format(pm.mean(), pm.std(ddof=1)),
            transform=ax.transAxes, ha='right', va='bottom', fontsize=8)
    ax.set_xlim(0, 200); ax.set_xlabel('Time (ns)'); ax.set_ylabel(ylabel)


def rmsf_panel(ax, R, lig_len):
    n = min(len(r) for r in R)
    res = R[0][:n, 0]
    V = np.array([r[:n, 1] for r in R])
    m = V.mean(0); sd = V.std(0, ddof=1)
    cols = np.array([OI['green']] * n, dtype=object); cols[-lig_len:] = OI['verm']
    ax.bar(res, m, width=1.0, color=list(cols), lw=0, zorder=2)
    ax.errorbar(res, m, yerr=sd, fmt='none', ecolor='#555555', elinewidth=0.5, zorder=3)
    ax.set_xlabel('Residue'); ax.set_ylabel('RMSF (nm)'); ax.set_xlim(res.min() - 1, res.max() + 1)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=OI['green'], label='Receptor'),
                       Patch(color=OI['verm'], label=f'Ligand (last {lig_len} aa)')],
              frameon=False, loc='upper left')


def label(ax, letter):
    ax.text(-0.15, 1.08, letter, transform=ax.transAxes, fontsize=12, fontweight='bold', va='bottom', ha='left')


def save(fig, outdir, name):
    os.makedirs(outdir, exist_ok=True)
    prev = os.path.join(outdir, '_preview'); os.makedirs(prev, exist_ok=True)
    fig.savefig(os.path.join(outdir, f'{name}.eps'))
    png = os.path.join(prev, f'{name}_preview.png')
    fig.savefig(png, dpi=300)
    fig.savefig(os.path.join(prev, f'{name}_600.png'), dpi=600)
    im = Image.open(os.path.join(prev, f'{name}_600.png')).convert('RGB')
    im.save(os.path.join(outdir, f'{name}.tiff'), dpi=(600, 600), compression='tiff_lzw')
    os.remove(os.path.join(prev, f'{name}_600.png'))
    for p in (os.path.join(outdir, f'{name}.eps'), os.path.join(outdir, f'{name}.tiff')):
        print(f'{p}  {os.path.getsize(p)/1e6:.2f} MB')
    print(name, 'pixels:', im.size)


def fig5(outdir):
    fig, axes = plt.subplots(4, 2, figsize=(180 * MM, 200 * MM))
    for j, (title, d, ll) in enumerate(SYS):
        axes[0, j].set_title(title, fontweight='bold', pad=14)
        series_panel(axes[0, j], reps(d, 'rmsd_backbone.xvg'), OI['blue'], 'Backbone RMSD (nm)')
        series_panel(axes[1, j], reps(d, 'rmsd_ligante.xvg'), OI['orange'], 'Ligand RMSD (nm)')
        series_panel(axes[2, j], reps(d, 'gyrate.xvg'), OI['purple'], 'Rg (nm)')
        rmsf_panel(axes[3, j], reps(d, 'rmsf_residuos.xvg'), ll)
    for i, L in enumerate('ABCD'):
        label(axes[i, 0], L)
    fig.tight_layout(h_pad=1.0, w_pad=1.5)
    save(fig, outdir, 'Figure_5')


def fig6(outdir):
    fig, axes = plt.subplots(2, 2, figsize=(180 * MM, 100 * MM))
    names = [('His79', 'dist_r1.xvg', OI['green']), ('Asp126', 'dist_r2.xvg', OI['blue']),
             ('Ser222', 'dist_r3.xvg', OI['verm']), ('Asp216 (S1)', 'dist_r4.xvg', OI['orange'])]
    for j, (title, d, ll) in enumerate(SYS):
        axes[0, j].set_title(title, fontweight='bold', pad=14)
        series_panel(axes[0, j], reps(d, 'numcont.xvg'), OI['sky'], 'Contacts (< 0.4 nm)', unit='', fmt='{:.0f}')
        ax = axes[1, j]
        for lab, f, c in names:
            R = reps(d, f); t = R[0][:, 0]; n = min(len(r) for r in R); t = t[:n]
            w = int(round(5.0 / (t[1] - t[0])))
            S = np.array([smooth(r[:n, 1], w) for r in R]); m = S.mean(0); sd = S.std(0, ddof=1)
            ax.fill_between(t[::10], (m - sd)[::10], (m + sd)[::10], color=tint(c, 0.18), lw=0)
            ax.plot(t[::10], m[::10], color=c, lw=1.2, label=lab)
        ax.axhline(0.5, ls='--', color='#888888', lw=0.6)
        ax.set_xlim(0, 200); ax.set_xlabel('Time (ns)'); ax.set_ylabel('Minimum distance (nm)')
    h, l = axes[1, 0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, ncol=4, loc='lower center', columnspacing=2.0, handlelength=1.8)
    label(axes[0, 0], 'A'); label(axes[1, 0], 'B')
    fig.tight_layout(h_pad=1.2, w_pad=1.5, rect=(0, 0.05, 1, 1))
    save(fig, outdir, 'Figure_6')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--outdir', default=os.path.join(ROOT, 'figuras', 'proteinscience'))
    a = ap.parse_args()
    fig5(a.outdir); fig6(a.outdir)
