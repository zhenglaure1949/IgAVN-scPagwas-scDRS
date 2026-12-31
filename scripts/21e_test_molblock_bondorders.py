import os
from rdkit import Chem
from rdkit.Chem import AllChem

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
PDB_DIR = os.path.join(BASE, "data", "raw", "pdb")
LIG_DIR = os.path.join(PDB_DIR, "ccd_ligands")

for pdb, lig, cid in [("4KIK", "KSA", "KSA"), ("2OIC", "STU", "STU"), ("6NJS", "KQV", "KQV"), ("5QIN", "J2V", "J2V"), ("7JOV", "VFS", "VFS")]:
    with open(os.path.join(PDB_DIR, f"{pdb}.pdb"), "r", encoding="utf-8") as fh:
        pdb_lines = fh.read().splitlines()
    het_block = "\n".join(
        [l[:16] + " " + l[17:] for l in pdb_lines if l.startswith("HETATM") and l[17:20].strip() == lig and l[21] == "A" and l[16] in (" ", "A")]
        + [l for l in pdb_lines if l.startswith("CONECT")]
    )
    pdb_mol = Chem.MolFromPDBBlock(het_block, sanitize=False, removeHs=True)
    with open(os.path.join(LIG_DIR, f"{cid}_ideal.sdf"), "r", encoding="utf-8") as sf:
        mol_block = sf.read()
    tmpl = Chem.MolFromMolBlock(mol_block, sanitize=True, removeHs=True)
    try:
        assigned = AllChem.AssignBondOrdersFromTemplate(tmpl, pdb_mol)
        Chem.SanitizeMol(assigned)
        print(f"  {pdb}/{lig}: OK atoms={assigned.GetNumAtoms()} | smi={Chem.MolToSmiles(assigned)[:70]}")
    except Exception as e:
        print(f"  {pdb}/{lig}: ERR {e} (pdb={pdb_mol.GetNumAtoms() if pdb_mol else None}, tmpl={tmpl.GetNumAtoms()})")
