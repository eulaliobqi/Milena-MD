#!/usr/bin/env python3
"""Fig. 9 do artigo (Bloco 2): DeltaG bind (MM-GBSA) por replica, nos dois
sistemas da MD triplicata (CHARMM36, 200 ns). Mesmo estilo/paleta das
Fig. 1-6 (skill scientific-visualization, style_context nature/okabe_ito).

Numeros hardcoded a partir de
novas-analises/{DN2954-GORE1-2T,DN2954-GORE1-2T-GGS3}/md/mmgbsa_triplicata/
mmgbsa_summary_r{1,2,3}.txt (linha "DeltaGbind (media)"/"(+-SD)"), nao
recalculados aqui -- este script so plota.
"""
import sys
from pathlib import Path

SKILL_SCRIPTS = Path(r"C:\Users\eulal\.claude\skills\scientific-visualization\scripts")
sys.path.insert(0, str(SKILL_SCRIPTS))

from style_presets import style_context  # noqa: E402
from figure_export import export_figure  # noqa: E402

import numpy as np  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "figuras"
OUT.mkdir(exist_ok=True)

# sistema -> [(media, sd), r1, r2, r3]
DATA = {
    "GORE1-2T":       [(-55.34, 6.07), (-63.88, 7.47), (-55.17, 5.34)],
    "GORE1-2T(GGS)3": [(-53.08, 9.47), (-40.03, 8.17), (-39.71, 8.18)],
}

PROVENANCE = {
    "raw_data": "novas-analises/{DN2954-GORE1-2T,DN2954-GORE1-2T-GGS3}/md/mmgbsa_triplicata/mmgbsa_summary_r{1,2,3}.txt",
    "transformations": ["nenhuma alem da leitura direta de DeltaGbind (media +- SD) por replica"],
    "method": "gmx_MMPBSA 1.5.0.3, GB (igb=2), PBRadii=3 (mbondi2), saltcon=0,10 M, ~145-146 frames/replica "
              "(janela estavel da trajetoria, ver Metodos 3.6)",
}

with style_context("nature", palette_name="okabe_ito_on_white") as info:
    w, h = (110 / 25.4, 68 / 25.4)
    fig, ax = plt.subplots(figsize=(w, h), layout="constrained")
    palette = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    systems = list(DATA.keys())
    n_rep = 3
    group_w = 0.8
    bar_w = group_w / n_rep
    x0 = np.arange(len(systems))

    for j in range(n_rep):
        means = [DATA[s][j][0] for s in systems]
        sds = [DATA[s][j][1] for s in systems]
        xs = x0 + (j - (n_rep - 1) / 2) * bar_w
        ax.bar(xs, means, width=bar_w * 0.92, yerr=sds, capsize=2.5,
               color=palette[j % len(palette)], edgecolor="black", linewidth=0.4,
               label=f"r{j+1}")

    ax.axhline(0, color="black", lw=0.6)
    ax.set_xticks(x0)
    ax.set_xticklabels(systems)
    ax.set_ylabel(r"$\Delta G_{bind}$ MM-GBSA (kcal/mol)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3, frameon=False)

    report = export_figure(
        fig, OUT / "fig9_mmgbsa_bind", formats=["pdf", "png"], dpi=600,
        bbox_inches=None, font_mode="truetype", overwrite=True,
        write_manifest=True, provenance=PROVENANCE,
    )
    plt.close(fig)
    for o in report["outputs"]:
        print(" ->", o["path"], o["size_bytes"], "bytes")
