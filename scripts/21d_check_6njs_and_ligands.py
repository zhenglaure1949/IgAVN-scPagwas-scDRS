import os
import re
import subprocess
import numpy as np
from Bio.PDB import PDBParser
from rdkit import Chem
from rdkit.Chem import AllChem

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
PDB_DIR = os.path.join(BASE, "data", "raw", "pdb")
LIG_DIR = os.path.join(PDB_DIR, "ccd_ligands")
TEST_DIR = os.path.join(BASE, "data", "processed", "docking_test")
MK_REC = os.path.join(BASE, ".venv", "Scripts", "mk_prepare_receptor.exe")
p = PDBParser(QUIET=True)

# 1. Inspect 6NJS.pdb
p6 = os.path.join(PDB_DIR, "6NJS.pdb")
s6 = p.get_structure("6NJS", p6)[0]
print("=== 6NJS Chains & Ligands ===")
for ch in s6:
    aas = [r for r in ch if r.id[0] == " "]
    hets = [(r.resname.strip(), r.id[1], len(list(r.get_atoms()))) for r in ch if r.id[0].startswith("H_") and len(list(r.get_atoms())) >= 10]
    print(f"  Chain {ch.id}: n_aa={len(aas)} hets={hets}")

# Test 6NJS Chain A receptor prep and check near-pocket missing residues
lines_6njs = [l[:16] + " " + l[17:] for l in open(p6) if l.startswith("ATOM") and l[21] == "A" and l[16] in (" ", "A")]
out_6njs = os.path.join(TEST_DIR, "6NJS_A.pdb")
open(out_6njs, "w").write("".join(lines_6njs) + "END\n")
r = subprocess.run([MK_REC, "--read_pdb", out_6njs, "-o", os.path.join(TEST_DIR, "6NJS_rec"), "-p", "--allow_bad_res"], capture_output=True, text=True)
bad6 = set(int(x) for x in re.findall(r"A:(\d+)", r.stderr))
print("6NJS rc=", r.returncode, "n_bad=", len(bad6))
chA = s6["A"]
for res in chA:
    if res.id[0].startswith("H_") and len(list(res.get_atoms())) >= 15 and res.resname.strip() != "PTR":
        lig_c = np.array([a.coord for a in res])
        near = []
        for aa in chA:
            if aa.id[0] == " " and aa.id[1] in bad6:
                d = float(np.linalg.norm(np.array([a.coord for a in aa])[:, None, :] - lig_c[None, :, :], axis=-1).min())
                if d < 10.0:
                    near.append((aa.resname, aa.id[1], round(d, 2), [a.name for a in aa]))
        print(f"6NJS lig {res.resname} near_bad (<10A):", near)
        for rid in [591, 595, 601, 609, 611, 612, 613]:
            if (" ", rid, " ") in chA:
                aa = chA[(" ", rid, " ")]
                print(f"  6NJS res {aa.resname} {rid}: {[a.name for a in aa]}")

# 2. Test Assigning Bond Orders from RCSB ideal SDF to crystallographic HETATM ligands
print("\n=== Test Native Crystallographic Ligand Bond Order Assignment ===")
for pdb, lig, cid in [("4KIK", "KSA", "KSA"), ("2OIC", "STU", "STU"), ("6NUQ", "KQV", "KQV"), ("5QIN", "J2V", "J2V"), ("7JOV", "VFS", "VFS")]:
    pdb_lines = open(os.path.join(PDB_DIR, f"{pdb}.pdb")).read().splitlines()
    het_block = "\n".join([l[:16] + " " + l[17:] for l in pdb_lines if l.startswith("HETATM") and l[17:20].strip() == lig and l[21] == "A" and l[16] in (" ", "A")] + [l for l in pdb_lines if l.startswith("CONECT")])
    pdb_mol = Chem.MolFromPDBBlock(het_block, sanitize=False, removeHs=True)
    tmpl = next(Chem.SDMolSupplier(os.path.join(LIG_DIR, f"{cid}_ideal.sdf"), removeHs=True, sanitize=True))
    try:
        assigned = AllChem.AssignBondOrdersFromTemplate(tmpl, pdb_mol)
        Chem.SanitizeMol(assigned)
        print(f"  {pdb}/{lig}: OK atoms={assigned.GetNumAtoms()} == tmpl {tmpl.GetNumAtoms()} | smiles={Chem.MolToSmiles(assigned)[:70]}")
    except Exception as e:
        print(f"  {pdb}/{lig}: ERR {e} (pdb_atoms={pdb_mol.GetNumAtoms() if pdb_mol else None}, tmpl_atoms={tmpl.GetNumAtoms()})")
