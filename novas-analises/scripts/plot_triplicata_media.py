#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Une as 3 réplicas de uma mesma MD triplicata numa única figura por análise,
mostrando o comportamento médio (média ± DP ENTRE réplicas em cada instante/
resíduo), no mesmo estilo visual do bin/plot_results.py usado por réplica.

Uso:
  plot_triplicata_media.py --raw-dir <dir com r1/ r2/ r3/> --lig-len N \
      --titulo "..." --outdir <dir de saida>
"""
import argparse, os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams.update({
    'font.size':       10,
    'axes.titlesize':  11,
    'axes.labelsize':  10,
    'legend.fontsize':  8,
    'figure.dpi':     150,
})

REPLICA_COLORS = ['#4c72b0', '#dd8452', '#55a868']  # r1, r2, r3 (individuais, finas)


def load_xvg(path):
    if not path or not os.path.exists(path):
        return None
    data = []
    for ln in open(path):
        if ln.startswith(('#', '@')):
            continue
        try:
            data.append([float(x) for x in ln.split()])
        except ValueError:
            pass
    return np.array(data) if data else None


def rolling_stats(values, window):
    n = len(values)
    w = max(1, min(window, n))
    v = values.astype(float)
    pad = w // 2
    vp = np.pad(v, (pad, w - pad - 1), mode='edge')
    cs = np.cumsum(np.insert(vp, 0, 0.0))
    mean = (cs[w:] - cs[:-w]) / w
    cs2 = np.cumsum(np.insert(vp ** 2, 0, 0.0))
    var = (cs2[w:] - cs2[:-w]) / w - mean ** 2
    std = np.sqrt(np.maximum(var, 0.0))
    return mean[:n], std[:n]


def _missing(ax):
    ax.text(0.5, 0.5, "(file not found)", ha='center', va='center',
            transform=ax.transAxes, fontsize=9, color='gray')
    ax.set_xticks([]); ax.set_yticks([])


def load_replicas(raw_dir, fname, n_rep=3):
    reps = []
    for i in range(1, n_rep + 1):
        d = load_xvg(os.path.join(raw_dir, f"r{i}", fname))
        reps.append(d)
    return reps


def plot_mean_series(ax, reps, ylabel, color, title, window_ns=5.0,
                      xlabel="Time (ns)", hline_global_mean=False):
    """Sobrepõe as 3 réplicas (finas, translúcidas) + média-entre-réplicas
    (linha grossa) ± DP entre réplicas (banda), no grid de tempo comum."""
    reps = [r for r in reps if r is not None]
    if not reps:
        _missing(ax); return

    t = reps[0][:, 0]
    n = min(len(r) for r in reps)
    t = t[:n]
    vals = np.stack([r[:n, 1] for r in reps], axis=0)  # (n_rep, n_frames)

    dt = float(t[1] - t[0]) if len(t) > 1 else 0.01
    window = max(3, int(window_ns / dt))

    # linhas individuais por réplica (média móvel só, sem banda, mais finas)
    for i, v in enumerate(vals):
        rm, _ = rolling_stats(v, window)
        ax.plot(t, rm, lw=0.9, color=REPLICA_COLORS[i % 3], alpha=0.55,
                label=f'r{i+1}', zorder=2)

    # média entre réplicas (ponto a ponto) + banda ±DP entre réplicas
    mean_across = vals.mean(axis=0)
    std_across = vals.std(axis=0)
    rm_mean, _ = rolling_stats(mean_across, window)
    rm_std, _ = rolling_stats(std_across, window)

    ax.fill_between(t, rm_mean - rm_std, rm_mean + rm_std,
                     alpha=0.22, color=color, zorder=1, label='±SD (réplicas)')
    ax.plot(t, rm_mean, lw=2.0, color=color, zorder=3, label='Média')

    grand_mean = mean_across.mean()
    grand_sd = mean_across.std()

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(f"{title}\n(média global: {grand_mean:.3f} ± {grand_sd:.3f})")
    if hline_global_mean:
        ax.axhline(grand_mean, ls='--', color='red', alpha=0.5, lw=0.9)
    ax.legend(ncol=2, fontsize=7)
    ax.grid(alpha=0.25)


def plot_mean_rmsf(ax, reps, lig_len):
    reps = [r for r in reps if r is not None]
    if not reps:
        _missing(ax); return
    n = min(len(r) for r in reps)
    resid = reps[0][:n, 0]
    vals = np.stack([r[:n, 1] for r in reps], axis=0)
    mean = vals.mean(axis=0)
    sd = vals.std(axis=0)

    is_lig = np.arange(n) >= (n - lig_len)
    colors = np.where(is_lig, 'crimson', 'seagreen')

    ax.bar(resid, mean, width=1.0, color=colors, alpha=0.85,
           yerr=sd, error_kw=dict(lw=0.4, alpha=0.35, ecolor='black'))
    ax.legend(handles=[
        plt.Rectangle((0, 0), 1, 1, color='seagreen', label='Receptor'),
        plt.Rectangle((0, 0), 1, 1, color='crimson', label=f'Ligand (last {lig_len} aa)'),
    ])
    ax.set_xlabel("Residue")
    ax.set_ylabel("RMSF (nm)")
    ax.set_title("Per-residue fluctuation (RMSF)\n(média ± DP entre 3 réplicas)")
    ax.grid(alpha=0.25, axis='y')


def plot_mean_sasa_dual(ax, reps_prot, reps_lig, window_ns):
    reps_prot = [r for r in reps_prot if r is not None]
    reps_lig = [r for r in reps_lig if r is not None]
    if not reps_prot and not reps_lig:
        _missing(ax); return

    cor_p, cor_l = 'steelblue', 'tomato'
    ax2 = ax.twinx()

    def _add(axis, reps, color, label, ylabel):
        n = min(len(r) for r in reps)
        t = reps[0][:n, 0]
        vals = np.stack([r[:n, 1] for r in reps], axis=0)
        dt = float(t[1] - t[0]) if len(t) > 1 else 0.01
        win = max(3, int(window_ns / dt))
        mean_across = vals.mean(axis=0)
        std_across = vals.std(axis=0)
        rm, _ = rolling_stats(mean_across, win)
        rs, _ = rolling_stats(std_across, win)
        axis.fill_between(t, rm - rs, rm + rs, alpha=0.18, color=color)
        axis.plot(t, rm, lw=1.8, color=color, label=label)
        axis.set_ylabel(ylabel, color=color)
        axis.tick_params(axis='y', labelcolor=color)

    if reps_prot:
        _add(ax, reps_prot, cor_p, 'Receptor (média 3 réplicas)', 'SASA receptor (nm²)')
    if reps_lig:
        _add(ax2, reps_lig, cor_l, 'Ligand (média 3 réplicas)', 'SASA ligand (nm²)')

    ax.set_xlabel("Time (ns)")
    ax.set_title("Solvent Accessible Surface Area (SASA)\n(média ± DP entre réplicas)")
    if reps_prot: ax.legend(loc='upper left', fontsize=7)
    if reps_lig: ax2.legend(loc='upper right', fontsize=7)
    ax.grid(alpha=0.25)


def plot_mean_triad_lines(ax, raw_dir, labels, window_ns):
    cores = ['forestgreen', 'royalblue', 'crimson', 'darkorange']
    keys = ['dist_r1', 'dist_r2', 'dist_r3', 'dist_r4']
    any_ = False

    for key, label, cor in zip(keys, labels, cores):
        reps = load_replicas(raw_dir, f"{key}.xvg")
        reps = [r for r in reps if r is not None]
        if not reps:
            continue
        any_ = True
        n = min(len(r) for r in reps)
        t = reps[0][:n, 0]
        vals = np.stack([r[:n, 1] for r in reps], axis=0)
        dt = float(t[1] - t[0]) if len(t) > 1 else 0.01
        win = max(3, int(window_ns / dt))
        mean_across = vals.mean(axis=0)
        std_across = vals.std(axis=0)
        rm, _ = rolling_stats(mean_across, win)
        rs, _ = rolling_stats(std_across, win)
        ax.fill_between(t, rm - rs, rm + rs, alpha=0.14, color=cor)
        ax.plot(t, rm, lw=1.6, color=cor, label=label)

    if not any_:
        _missing(ax); return

    ax.axhline(0.5, ls='--', color='gray', alpha=0.6, lw=0.9, label='0.5 nm')
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel("Minimum distance (nm)")
    ax.set_title("Distances to Catalytic Residues\n(média entre 3 réplicas)")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.25)


def plot_mean_triad_bars(ax, raw_dir, labels):
    cores = ['forestgreen', 'royalblue', 'crimson', 'darkorange']
    keys = ['dist_r1', 'dist_r2', 'dist_r3', 'dist_r4']
    lbs, ms, ss, cs = [], [], [], []

    for key, label, cor in zip(keys, labels, cores):
        reps = load_replicas(raw_dir, f"{key}.xvg")
        reps = [r for r in reps if r is not None]
        if not reps:
            continue
        per_rep_means = [r[:, 1].mean() for r in reps]
        lbs.append(label)
        ms.append(np.mean(per_rep_means))
        ss.append(np.std(per_rep_means))
        cs.append(cor)

    if not lbs:
        _missing(ax); return

    bars = ax.bar(lbs, ms, yerr=ss, color=cs, alpha=0.80,
                  capsize=5, edgecolor='black', linewidth=0.5)
    ax.axhline(0.5, ls='--', color='gray', alpha=0.6, lw=0.9, label='0.5 nm')
    for bar, m in zip(bars, ms):
        ax.text(bar.get_x() + bar.get_width() / 2,
                bar.get_height() + 0.02,
                f"{m:.3f} nm", ha='center', fontsize=9)
    ax.set_ylabel("Mean distance (nm)")
    ax.set_title("Mean Catalytic Triad Occupancy\n(média das 3 réplicas ± DP entre réplicas)")
    ax.legend()
    ax.grid(alpha=0.25, axis='y')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", required=True,
                     help="Diretório com subpastas r1/ r2/ r3/ contendo os .xvg")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--titulo", default="MD Triplicate")
    ap.add_argument("--window-ns", type=float, default=5.0)
    ap.add_argument("--lig-len", type=int, required=True)
    args = ap.parse_args()

    D, O, wns = args.raw_dir, args.outdir, args.window_ns
    os.makedirs(O, exist_ok=True)

    xvg = {
        "rmsd_bb":   load_replicas(D, "rmsd_backbone.xvg"),
        "rmsd_lig":  load_replicas(D, "rmsd_ligante.xvg"),
        "rmsf":      load_replicas(D, "rmsf_residuos.xvg"),
        "rg":        load_replicas(D, "gyrate.xvg"),
        "ncont":     load_replicas(D, "numcont.xvg"),
        "hbond":     load_replicas(D, "hbond.xvg"),
        "sasa_prot": load_replicas(D, "sasa_protein.xvg"),
        "sasa_lig":  load_replicas(D, "sasa_ligante.xvg"),
    }

    triad_info = os.path.join(D, "r1", "triad_info.txt")
    if os.path.exists(triad_info):
        raw = [l.strip() for l in open(triad_info) if l.strip()]
        triad_labels = (raw + ["?"] * 4)[:4]
    else:
        triad_labels = ["Res1", "Res2", "Res3", "S1"]

    has_sasa = any(r is not None for r in xvg["sasa_prot"] + xvg["sasa_lig"])
    has_triad = os.path.exists(os.path.join(D, "r1", "dist_r1.xvg"))

    nrows = 3 + has_sasa + has_triad
    fig, axes = plt.subplots(nrows, 2, figsize=(14, nrows * 4))
    fig.suptitle(f"{args.titulo} — média das 3 réplicas", fontsize=14, fontweight='bold', y=1.0)

    plot_mean_series(axes[0, 0], xvg["rmsd_bb"], "RMSD (nm)", "navy",
                      "Backbone RMSD", window_ns=wns, hline_global_mean=True)
    plot_mean_series(axes[0, 1], xvg["rmsd_lig"], "RMSD (nm)", "darkorange",
                      "Ligand RMSD (peptide)", window_ns=wns)

    plot_mean_rmsf(axes[1, 0], xvg["rmsf"], lig_len=args.lig_len)
    plot_mean_series(axes[1, 1], xvg["rg"], "Rg (nm)", "purple",
                      "Radius of Gyration", window_ns=wns)

    plot_mean_series(axes[2, 0], xvg["ncont"], "N. atoms", "teal",
                      "Receptor–ligand contacts (<0.4 nm)", window_ns=wns)
    plot_mean_series(axes[2, 1], xvg["hbond"], "N. H-bonds", "indianred",
                      "Receptor–ligand hydrogen bonds", window_ns=wns)

    next_row = 3
    if has_sasa:
        plot_mean_sasa_dual(axes[next_row, 0], xvg["sasa_prot"], xvg["sasa_lig"], wns)
        plot_mean_series(axes[next_row, 1], xvg["sasa_lig"], "SASA (nm²)", "tomato",
                          "Ligand SASA (burial)", window_ns=wns)
        next_row += 1

    if has_triad:
        plot_mean_triad_lines(axes[next_row, 0], D, triad_labels, wns)
        plot_mean_triad_bars(axes[next_row, 1], D, triad_labels)
        next_row += 1

    plt.tight_layout(rect=(0, 0, 1, 0.97))
    out = os.path.join(O, "painel_triplicata_media.png")
    plt.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"Saved: {out}")

    # ── PNGs individuais (uma figura por métrica, média das 3 réplicas) ──────
    specs_line = [
        ("rmsd_bb",   "RMSD (nm)",  "navy",       "Backbone RMSD",                       "rmsd_bb_media.png"),
        ("rmsd_lig",  "RMSD (nm)",  "darkorange", "Ligand RMSD (peptide)",                "rmsd_lig_media.png"),
        ("rg",        "Rg (nm)",    "purple",     "Radius of Gyration",                   "rg_media.png"),
        ("ncont",     "N. atoms",   "teal",       "Receptor–ligand contacts (<0.4 nm)",   "ncont_media.png"),
        ("hbond",     "N. H-bonds", "indianred",  "Receptor–ligand hydrogen bonds",       "hbond_media.png"),
        ("sasa_lig",  "SASA (nm²)", "tomato",     "Ligand SASA (burial)",                 "sasa_ligante_media.png"),
        ("sasa_prot", "SASA (nm²)", "steelblue",  "Receptor SASA",                        "sasa_protein_media.png"),
    ]
    for key, ylabel, color, title, fname in specs_line:
        if all(r is None for r in xvg.get(key, [])):
            continue
        fig, ax = plt.subplots(figsize=(9, 5))
        plot_mean_series(ax, xvg[key], ylabel, color, title, window_ns=wns)
        plt.tight_layout()
        plt.savefig(os.path.join(O, fname), dpi=150, bbox_inches='tight')
        plt.close()

    if any(r is not None for r in xvg["rmsf"]):
        fig, ax = plt.subplots(figsize=(9, 5))
        plot_mean_rmsf(ax, xvg["rmsf"], lig_len=args.lig_len)
        plt.tight_layout()
        plt.savefig(os.path.join(O, "rmsf_media.png"), dpi=150, bbox_inches='tight')
        plt.close()

    if has_triad:
        fig, ax = plt.subplots(figsize=(9, 5))
        plot_mean_triad_lines(ax, D, triad_labels, wns)
        plt.tight_layout()
        plt.savefig(os.path.join(O, "triad_distances_media.png"), dpi=150, bbox_inches='tight')
        plt.close()

    print("Done.")


if __name__ == "__main__":
    main()
