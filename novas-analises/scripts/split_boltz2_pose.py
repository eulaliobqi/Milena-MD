#!/usr/bin/env python3
"""
Divide um model_N.pdb de co-folding Boltz-2 (receptor cadeia A 1-235 +
peptideo cadeia B) em dois PDBs separados para o pipeline de MD:
- receptor: cadeia A renumerada +34 (convencao original DN2954, 35-269,
  triade catalitica His79/Asp126/Ser222/Asp216 -- ver commit 74c2e62).
- ligante: cadeia B, numeracao do Boltz-2 mantida como esta (1..N).

Uso: split_boltz2_pose.py <model_0.pdb> <out_receptor.pdb> <out_ligand.pdb> \
    --receptor-remark TXT --ligand-remark TXT [--offset 34]
"""
import argparse


def read_atoms(path, chain):
    lines = []
    with open(path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")) and line[21] == chain:
                lines.append(line)
    return lines


def shift_resnum(line, offset):
    resnum = int(line[22:26])
    new = f"{resnum + offset:4d}"
    return line[:22] + new + line[26:]


def write_pdb(path, remark, lines):
    with open(path, "w") as f:
        f.write(f"REMARK   {remark}\n")
        f.writelines(lines)
        f.write("TER\nEND\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("model_pdb")
    ap.add_argument("out_receptor")
    ap.add_argument("out_ligand")
    ap.add_argument("--receptor-remark", required=True)
    ap.add_argument("--ligand-remark", required=True)
    ap.add_argument("--offset", type=int, default=34)
    args = ap.parse_args()

    rec = read_atoms(args.model_pdb, "A")
    lig = read_atoms(args.model_pdb, "B")
    if not rec or not lig:
        raise SystemExit(f"ERRO: cadeia A ({len(rec)} atomos) ou B ({len(lig)} atomos) vazia")

    rec = [shift_resnum(l, args.offset) for l in rec]
    write_pdb(args.out_receptor, args.receptor_remark, rec)
    write_pdb(args.out_ligand, args.ligand_remark, lig)
    print(f"Receptor: {len(rec)} atomos -> {args.out_receptor}")
    print(f"Ligante : {len(lig)} atomos -> {args.out_ligand}")


if __name__ == "__main__":
    main()
