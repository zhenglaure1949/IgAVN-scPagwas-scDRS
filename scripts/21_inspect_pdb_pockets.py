import os
from Bio.PDB import PDBParser
import numpy as np

PDB_DIR = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS\data\raw\pdb"
parser = PDBParser(QUIET=True)

skip_res = {"HOH", "DOD", "SO4", "PO4", "GOL", "EDO", "PEG", "DMS", "ACE", "CL", "NA", "MG", "MN", "ZN", "CA", "K", "ACT", "BME", "MPD"}

for fn in sorted(os.listdir(PDB_DIR)):
    if not fn.endswith(".pdb"):
        continue
    pdb_id = fn[:-4]
    struct = parser.get_structure(pdb_id, os.path.join(PDB_DIR, fn))
    model = struct[0]
    chains_info = []
    ligands = []
    for ch in model:
        aa_cnt = 0
        for res in ch:
            if res.id[0] == " ":
                aa_cnt += 1
            elif res.id[0].startswith("H_"):
                rname = res.resname.strip()
                if rname not in skip_res:
                    coords = np.array([a.coord for a in res.get_atoms()])
                    if len(coords) >= 8:
                        center = coords.mean(axis=0)
                        span = coords.max(axis=0) - coords.min(axis=0)
                        ligands.append((ch.id, rname, res.id[1], len(coords), np.round(center, 2).tolist(), np.round(span, 2).tolist()))
        if aa_cnt > 0:
            chains_info.append((ch.id, aa_cnt))
    print(f"=== {pdb_id} | Protein chains: {chains_info} ===")
    for l in ligands:
        print(f"  Ligand chain={l[0]} name={l[1]} resi={l[2]} natoms={l[3]} center={l[4]} span={l[5]}")
