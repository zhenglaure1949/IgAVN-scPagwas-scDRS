import os
import re
import subprocess
import numpy as np
from Bio.PDB import PDBParser

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
PDB_DIR = os.path.join(BASE, "data", "raw", "pdb")
TEST_DIR = os.path.join(BASE, "data", "processed", "docking_test")
MK_REC = os.path.join(BASE, ".venv", "Scripts", "mk_prepare_receptor.exe")
os.makedirs(TEST_DIR, exist_ok=True)

p = PDBParser(QUIET=True)
in_p = os.path.join(PDB_DIR, "7JOV.pdb")
out_p = os.path.join(TEST_DIR, "7JOV_A.pdb")
lines = [l[:16] + " " + l[17:] for l in open(in_p) if l.startswith("ATOM") and l[21] == "A" and l[16] in (" ", "A")]
with open(out_p, "w") as f:
    f.writelines(lines)
    f.write("END\n")

r = subprocess.run([MK_REC, "--read_pdb", out_p, "-o", os.path.join(TEST_DIR, "7JOV_rec"), "-p", "--allow_bad_res"], capture_output=True, text=True)
bad = set(int(x) for x in re.findall(r"A:(\d+)", r.stderr))
print("7JOV rc=", r.returncode, "n_bad=", len(bad), "bad=", sorted(bad))

s = p.get_structure("7JOV", in_p)[0]["A"]
lig = np.array([a.coord for res in s if res.resname.strip() == "VFS" for a in res])
near = []
for res in s:
    if res.id[0] == " " and res.id[1] in bad:
        rc = np.array([a.coord for a in res])
        d = float(np.linalg.norm(rc[:, None, :] - lig[None, :, :], axis=-1).min())
        if d < 10.0:
            near.append((res.resname, res.id[1], round(d, 2), [a.name for a in res]))
print("7JOV near_bad (<10A):", near)

# Check how close Lys591 in 6NUQ is to KQV, and check if sidechains can be checked cleanly
s6 = p.get_structure("6NUQ", os.path.join(PDB_DIR, "6NUQ.pdb"))[0]["A"]
lig6 = np.array([a.coord for res in s6 if res.resname.strip() == "KQV" for a in res])
for res in s6:
    if res.id[1] in (591, 595, 601, 609, 611, 612, 613):
        rc = np.array([a.coord for a in res])
        d = float(np.linalg.norm(rc[:, None, :] - lig6[None, :, :], axis=-1).min())
        print("6NUQ key res", res.resname, res.id[1], "dist=", round(d, 2), "atoms=", [a.name for a in res])
