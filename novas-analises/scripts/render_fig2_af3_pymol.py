# Roda no servidor: pymol -cq render_fig2_af3_pymol.py -- <model.cif> <outdir>
# Fig. 2B: cartoon colorido por pLDDT (B-factor do mmCIF do AlphaFold, escala AF).
# Fig. 2C: motivos GORE (VLR/VLK, 3 aa a cada 12) em vermelho; espacadores (GGS)3 em verde.
import sys
from pymol import cmd
cif, out = sys.argv[-2], sys.argv[-1]
cmd.load(cif, 'm'); cmd.hide('everything'); cmd.show('cartoon')
cmd.bg_color('white'); cmd.set('cartoon_fancy_helices', 1); cmd.set('cartoon_loop_radius', 0.25)
cmd.set('cartoon_oval_length', 1.2); cmd.set('ray_opaque_background', 1); cmd.set('antialias', 2)
cmd.set('ray_trace_mode', 0); cmd.set('specular', 0.2)
cmd.orient('m')
for name, rgb in (('c_vh', [0.0, 0.325, 0.839]), ('c_h', [0.396, 0.796, 0.953]),
                  ('c_l', [1.0, 0.859, 0.075]), ('c_vl', [1.0, 0.490, 0.271]),
                  ('c_motif', [0.835, 0.369, 0.0]), ('c_link', [0.0, 0.620, 0.451])):
    cmd.set_color(name, rgb)
cmd.color('c_vl', 'm'); cmd.color('c_l', 'm and b>50'); cmd.color('c_h', 'm and b>70'); cmd.color('c_vh', 'm and b>90')
cmd.png(f'{out}/fig2B_plddt.png', width=2400, height=1500, dpi=600, ray=1)
cmd.color('c_link', 'm')
sel = ' or '.join(f'resi {12*i+1}-{12*i+3}' for i in range(7))
cmd.color('c_motif', f'm and ({sel})')
cmd.show('sticks', f'm and ({sel}) and not name N+C+O'); cmd.set('stick_radius', 0.12)
cmd.png(f'{out}/fig2C_motifs.png', width=2400, height=1500, dpi=600, ray=1)
cmd.save(f'{out}/fig2_session_info.txt') if False else None
