from Bio.PDB import PDBParser
import numpy as np
import os

PDB_DIR = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS\data\raw\pdb"
p = PDBParser(QUIET=True)
targets = [("IKBKB", "4KIK", "KSA"), ("IRAK4", "2OIC", "STU"), ("STAT3", "6NUQ", "KQV"), ("TGFBR2", "5QIN", "J2V"), ("ROCK2", "7JOV", "VFS")]

for gene, pdb, lig in targets:
    s = p.get_structure(pdb, os.path.join(PDB_DIR, f"{pdb}.pdb"))[0]["A"]
    lig_coords = np.array([a.coord for r in s if r.resname.strip() == lig for a in r])
    ctr = lig_coords.mean(axis=0)
    span = lig_coords.max(axis=0) - lig_coords.min(axis=0)
    box = np.maximum(22.0, np.ceil(span + 12.0))
    pocket = []
    for r in s:
        if r.id[0] == " ":
            rc = np.array([a.coord for a in r])
            d = float(np.linalg.norm(rc[:, None, :] - lig_coords[None, :, :], axis=-1).min())
            if d <= 5.0:
                pocket.append((r.resname, r.id[1], round(d, 2)))
    pocket.sort(key=lambda x: x[2])
    print(f"{gene} ({pdb}/{lig}): ctr={np.round(ctr,2).tolist()} span={np.round(span,2).tolist()} box={box.tolist()}")
    print(f"  pocket <=5A ({len(pocket)} res): {pocket[:15]}")
