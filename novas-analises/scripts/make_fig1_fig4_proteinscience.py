#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figs. 1-4 do artigo (Protein Science), mesmo padrao das Figs. 5-6
(make_fig5_fig6_proteinscience.py; normas lidas em 06/12/2026):
Arial 8 pt, rotulos A-D em 12 pt maiusculos, 180 mm, TIFF RGB 600 dpi
(figuras com imagens raster 3D saem so em TIFF: EPS com raster passaria de 10 MB).

Fontes dos dados:
  Fig. 1A/1B  paper/fig 1A - GORE12t.csv, paper/Fig 1B - GORE12t_GST.csv (AGGRESCAN, AAP por residuo)
  Fig. 1C/1D  PROVISORIO: recortes da figura antiga do artigo (sem as estruturas AF3/AGGRESCAN3D aqui)
  Fig. 2A     paper/fold_ggsx3_full_data_0.json (PAE do AlphaFold3, modelo 0)
  Fig. 2B/2C  PyMOL no servidor: scripts/render_fig2_af3_pymol.py sobre paper/fold_ggsx3_model_0.cif
  Fig. 3A     PROVISORIO: recorte da figura antiga; Fig. 3B paper/Fig 3B - GGS3.csv
  Fig. 4      figuras/_render/boltz_pose_{gore12t,ggs3}.png (PyMOL, 600 dpi, pose Boltz-2 model_0)
"""
import os, json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, FancyArrowPatch, Arc
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image, ImageChops

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
PAPER = os.path.join(os.path.dirname(ROOT), 'paper')
OUT = os.path.join(ROOT, 'figuras', 'proteinscience'); PREV = os.path.join(OUT, '_preview')
os.makedirs(PREV, exist_ok=True)
MM = 1 / 25.4
BLUE = '#0072B2'
mpl.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'legend.fontsize': 8, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'axes.spines.top': False, 'axes.spines.right': False,
})


def csv_scores(name):
    xs, ys = [], []
    for ln in open(os.path.join(PAPER, name), encoding='utf-8-sig').read().splitlines()[1:]:
        a, b = ln.split(';')
        xs.append(int(a)); ys.append(float(b.replace(',', '.')))
    return np.array(xs), np.array(ys)


def autocrop(im, box=None, pad=6, thr=245):
    im = im.convert('RGB')
    if box: im = im.crop(box)
    bg = Image.new('RGB', im.size, (255, 255, 255))
    diff = ImageChops.difference(im, bg).convert('L').point(lambda v: 255 if v > 255 - thr else 0)
    bb = diff.getbbox()
    if bb is None: return im
    l, t, r, b = bb
    return im.crop((max(0, l - pad), max(0, t - pad), min(im.width, r + pad), min(im.height, b + pad)))


def clean_specks(im, min_frac=0.02):
    """Remove fragmentos soltos (restos de setas/rotulos do desenho antigo): mantem so componentes grandes."""
    from scipy import ndimage
    a = np.asarray(im.convert('RGB')).astype(int)
    mask = (255 * 3 - a.sum(axis=2)) > 30
    lab, n = ndimage.label(mask, structure=np.ones((3, 3)))
    if n == 0: return im
    sizes = ndimage.sum(mask, lab, range(1, n + 1)); keep = np.where(sizes >= min_frac * sizes.max())[0] + 1
    out = np.asarray(im.convert('RGB')).copy(); out[~np.isin(lab, keep)] = 255
    return Image.fromarray(out)


def letter(ax, L, dx=-0.02, dy=1.0):
    ax.text(dx, dy, L, transform=ax.transAxes, fontsize=12, fontweight='bold', va='bottom', ha='right')


def show(ax, im):
    ax.imshow(im, interpolation='lanczos'); ax.axis('off')


def aap_plot(ax, x, y, xlim, xticks):
    ax.axhline(0, color='black', lw=0.6, zorder=1)
    ax.plot(x, y, color=BLUE, lw=1.0, zorder=2)
    ax.set_xlim(*xlim); ax.set_xticks(xticks); ax.set_xlabel('Residue'); ax.set_ylabel('AAP score')


def aap_key(ax):
    """Chave de cor DENTRO da figura (a revista pede): superficie colorida por propensao a agregacao."""
    cm = LinearSegmentedColormap.from_list('aap', ['#0000ff', '#ffffff', '#ff0000'])
    g = np.linspace(0, 1, 256)[None, :]
    ax.imshow(g, aspect='auto', cmap=cm); ax.set_yticks([])
    ax.set_xticks([0, 127.5, 255]); ax.set_xticklabels(['Low', '', 'High'])
    ax.set_xlabel('Aggregation propensity (surface)', labelpad=2)
    for s in ax.spines.values(): s.set_visible(False)
    ax.tick_params(length=0)


def save(fig, name):
    png = os.path.join(PREV, f'{name}_600.png')
    fig.savefig(png, dpi=600)
    im = Image.open(png).convert('RGB')
    im.save(os.path.join(OUT, f'{name}.tiff'), dpi=(600, 600), compression='tiff_lzw')
    im.resize((im.width // 2, im.height // 2), Image.LANCZOS).save(os.path.join(PREV, f'{name}_preview.png'))
    os.remove(png)
    p = os.path.join(OUT, f'{name}.tiff'); print(name, im.size, f'{os.path.getsize(p)/1e6:.2f} MB')


def fig1():
    old = Image.open(os.path.join(ROOT, 'figuras', '_render_fig1_3', 'old_fig1_composite.png'))
    c = autocrop(old, (150, 560, 800, 900)); d = autocrop(old, (1090, 440, 1640, 960))
    fig = plt.figure(figsize=(180 * MM, 100 * MM))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.0, 0.22], width_ratios=[1, 1.9], hspace=0.5, wspace=0.28)
    a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[0, 1])
    x, y = csv_scores('fig 1A - GORE12t.csv'); aap_plot(a, x, y, (0, 22), [0, 5, 10, 15, 20])
    x, y = csv_scores('Fig 1B - GORE12t_GST.csv'); aap_plot(b, x, y, (0, 320), [0, 50, 100, 150, 200, 250, 300])
    a.set_title('GORE1,2T', fontweight='bold'); b.set_title('GORE1,2T fused to GST', fontweight='bold')
    cc = fig.add_subplot(gs[1, 0]); show(cc, c); dd = fig.add_subplot(gs[1, 1]); show(dd, d)
    k = fig.add_subplot(gs[2, :]); k.set_position([0.36, 0.10, 0.28, 0.028]); aap_key(k)
    letter(a, 'A', -0.22, 1.05); letter(b, 'B', -0.10, 1.05); letter(cc, 'C', 0.0, 0.98); letter(dd, 'D', -0.0, 0.98)
    save(fig, 'Figure_1')


def fig2():
    pae = np.array(json.load(open(os.path.join(PAPER, 'fold_ggsx3_full_data_0.json')))['pae'])
    B = autocrop(Image.open(os.path.join(ROOT, 'figuras', '_render_fig2', 'fig2B_plddt.png')))
    C = autocrop(Image.open(os.path.join(ROOT, 'figuras', '_render_fig2', 'fig2C_motifs.png')))
    fig = plt.figure(figsize=(180 * MM, 140 * MM))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05], width_ratios=[0.8, 1.5], hspace=0.38, wspace=0.12)
    a = fig.add_subplot(gs[0, 0])
    im = a.imshow(pae, cmap='Greens_r', vmin=0, vmax=30, origin='upper')
    t = [0, 14, 29, 44, 59, 74]; a.set_xticks(t); a.set_xticklabels([1, 15, 30, 45, 60, 75]); a.set_yticks(t); a.set_yticklabels([1, 15, 30, 45, 60, 75])
    a.set_xlabel('Scored residue'); a.set_ylabel('Aligned residue')
    for s in ('top', 'right'): a.spines[s].set_visible(True)
    cb = fig.colorbar(im, ax=a, orientation='horizontal', fraction=0.07, pad=0.22); cb.set_label('Expected position error (Å)'); cb.ax.tick_params(labelsize=8)
    b = fig.add_subplot(gs[0, 1]); show(b, B)
    b.legend(handles=[Patch(color='#0054d6', label='pLDDT > 90'), Patch(color='#65cbf3', label='70-90'),
                      Patch(color='#ffdb13', label='50-70'), Patch(color='#ff7d45', label='< 50')],
             loc='lower center', bbox_to_anchor=(0.5, -0.12), ncol=4, frameon=False, handlelength=1.2, columnspacing=1.2)
    c = fig.add_subplot(gs[1, :]); show(c, C)
    c.legend(handles=[Patch(color='#d55e00', label='GORE 1 / GORE 2 motifs'), Patch(color='#009e73', label='(GGS)3 spacers')],
             loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False, handlelength=1.2)
    letter(a, 'A', -0.22, 1.04); letter(b, 'B', 0.0, 1.0); letter(c, 'C', 0.0, 1.0)
    save(fig, 'Figure_2')


def fig3():
    old = Image.open(os.path.join(ROOT, 'figuras', '_render_fig1_3', 'old_fig3_composite.png')).convert('RGB')
    from PIL import ImageDraw
    dr = ImageDraw.Draw(old)
    dr.rectangle((40, 15, 92, 75), fill='white')      # rotulo "A" do desenho antigo
    dr.rectangle((690, 200, 752, 400), fill='white')   # resto da seta antiga
    s1 = autocrop(clean_specks(autocrop(old, (40, 15, 575, 400))), None); s2 = autocrop(clean_specks(autocrop(old, (700, 15, 1270, 400))), None)
    fig = plt.figure(figsize=(180 * MM, 105 * MM))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.3, 0.2, 0.95], width_ratios=[1, 0.28, 1], hspace=0.6, wspace=0.05)
    a1 = fig.add_subplot(gs[0, 0]); show(a1, s1); a2 = fig.add_subplot(gs[0, 2]); show(a2, s2)
    m = fig.add_subplot(gs[0, 1]); m.axis('off'); m.set_xlim(0, 1); m.set_ylim(0, 1)
    m.text(0.5, 0.72, '180°', ha='center', va='center')
    m.add_patch(FancyArrowPatch((0.12, 0.45), (0.88, 0.45), connectionstyle='arc3,rad=-0.5', arrowstyle='-|>', mutation_scale=9, lw=0.9, color='black'))
    k = fig.add_subplot(gs[1, :]); k.set_position([0.36, 0.49, 0.28, 0.025]); aap_key(k)
    b = fig.add_subplot(gs[2, :]); x, y = csv_scores('Fig 3B - GGS3.csv'); aap_plot(b, x, y, (0, 78), [0, 10, 20, 30, 40, 50, 60, 70])
    letter(a1, 'A', 0.0, 1.0); letter(b, 'B', -0.05, 1.05)
    save(fig, 'Figure_3')


def fig4():
    p1 = Image.open(os.path.join(ROOT, 'figuras', '_render', 'boltz_pose_gore12t.png')).convert('RGB')
    p2 = Image.open(os.path.join(ROOT, 'figuras', '_render', 'boltz_pose_ggs3.png')).convert('RGB')
    bg = Image.new('RGB', p1.size, (255, 255, 255))
    bb1 = ImageChops.difference(p1, bg).convert('L').point(lambda v: 255 if v > 10 else 0).getbbox()
    bb2 = ImageChops.difference(p2, bg).convert('L').point(lambda v: 255 if v > 10 else 0).getbbox()
    u = (min(bb1[0], bb2[0]) - 10, min(bb1[1], bb2[1]) - 10, max(bb1[2], bb2[2]) + 10, max(bb1[3], bb2[3]) + 10)  # mesmo quadro => mesma escala
    fig = plt.figure(figsize=(180 * MM, 95 * MM))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 0.07], hspace=0.02, wspace=0.02)
    for j, (im, t) in enumerate(((p1, 'DN2954 + GORE1,2T'), (p2, 'DN2954 + GORE1,2T(GGS)3'))):
        ax = fig.add_subplot(gs[0, j]); show(ax, im.crop(u)); ax.set_title(t, fontweight='bold', pad=2)
        letter(ax, 'AB'[j], 0.0, 0.98)
    k = fig.add_subplot(gs[1, :]); k.axis('off')
    k.legend(handles=[Patch(color='#bfbfbf', label='Trypsin DN2954 (chain A)'), Patch(color='#0072B2', label='GORE1,2T'),
                      Patch(color='#d55e00', label='GORE1,2T(GGS)3'), Patch(color='#2e8b57', label='Catalytic tetrad (sticks)')],
             loc='center', ncol=4, frameon=False, handlelength=1.2, columnspacing=1.5)
    save(fig, 'Figure_4')


if __name__ == '__main__':
    fig1(); fig2(); fig3(); fig4()
