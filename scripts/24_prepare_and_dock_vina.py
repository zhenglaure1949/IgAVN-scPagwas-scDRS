from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import math
import os
import re
import subprocess
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate

BASE = r"e:\郑桂敏\google\IgAVN\Title1_scPagwas_scDRS"
PDB_DIR = os.path.join(BASE, "data", "raw", "pdb")
LIG_DIR = os.path.join(PDB_DIR, "ccd_ligands")
VINA_EXE = os.path.join(BASE, "tools", "vina_1.2.7_win.exe")
MK_REC = os.path.join(BASE, ".venv", "Scripts", "mk_prepare_receptor.exe")

WORK_DIR = os.path.join(BASE, "data", "processed", "docking")
REC_DIR = os.path.join(WORK_DIR, "receptors")
LIG_PDBQT_DIR = os.path.join(WORK_DIR, "ligands")
OUT_PDBQT_DIR = os.path.join(WORK_DIR, "poses")
RES_DIR = os.path.join(BASE, "results", "docking")
for d in [WORK_DIR, REC_DIR, LIG_PDBQT_DIR, OUT_PDBQT_DIR, RES_DIR]:
    os.makedirs(d, exist_ok=True)

TARGETS = [
    {"gene": "IKBKB", "pdb": "4KIK", "chain": "A", "lig": "KSA", "resi": 800, "res_ang": 2.83, "role": "NF-kB IKKb kinase (IgAVN top#1 PCC)"},
    {"gene": "IRAK4", "pdb": "2OIC", "chain": "A", "lig": "STU", "resi": 1,   "res_ang": 2.40, "role": "TLR/IL-1R innate signaling kinase"},
    {"gene": "STAT3", "pdb": "6NJS", "chain": "A", "lig": "KQV", "resi": 701, "res_ang": 2.70, "role": "STAT3 SH2 domain transcriptional hub"},
    {"gene": "TGFBR2","pdb": "5QIN", "chain": "A", "lig": "J2V", "resi": 601, "res_ang": 1.57, "role": "TGF-beta profibrotic endothelial receptor"},
    {"gene": "ROCK2", "pdb": "7JOV", "chain": "A", "lig": "VFS", "resi": 502, "res_ang": 2.59, "role": "RhoA/ROCK2 contractile VSMC/MC kinase"},
]

with open(os.path.join(BASE, "data", "raw", "external_discovery.json"), "r", encoding="utf-8") as f:
    ext = json.load(f)

TCM_LIGANDS = [
    {"name": "Astragaloside_IV", "cn": "黄芪甲苷", "herb": "黄芪", "cid": ext["pubchem"]["Astragaloside IV"]["CID"], "mw": float(ext["pubchem"]["Astragaloside IV"]["MolecularWeight"]), "smiles": ext["pubchem"]["Astragaloside IV"]["SMILES"]},
    {"name": "Tanshinone_IIA",   "cn": "丹参酮IIA","herb": "丹参", "cid": ext["pubchem"]["Tanshinone IIA"]["CID"],   "mw": float(ext["pubchem"]["Tanshinone IIA"]["MolecularWeight"]),   "smiles": ext["pubchem"]["Tanshinone IIA"]["SMILES"]},
    {"name": "Baicalin",         "cn": "黄芩苷",   "herb": "黄芩", "cid": ext["pubchem"]["Baicalin"]["CID"],         "mw": float(ext["pubchem"]["Baicalin"]["MolecularWeight"]),         "smiles": ext["pubchem"]["Baicalin"]["SMILES"]},
    {"name": "Shikonin",         "cn": "紫草素",   "herb": "紫草", "cid": ext["pubchem"]["Shikonin"]["CID"],         "mw": float(ext["pubchem"]["Shikonin"]["MolecularWeight"]),         "smiles": ext["pubchem"]["Shikonin"]["SMILES"]},
    {"name": "Catalpol",         "cn": "梓醇",     "herb": "地黄", "cid": ext["pubchem"]["Catalpol"]["CID"],         "mw": float(ext["pubchem"]["Catalpol"]["MolecularWeight"]),         "smiles": ext["pubchem"]["Catalpol"]["SMILES"]},
    {"name": "Triptolide",       "cn": "雷公藤甲素","herb": "雷公藤","cid": ext["pubchem"]["Triptolide"]["CID"],      "mw": float(ext["pubchem"]["Triptolide"]["MolecularWeight"]),       "smiles": ext["pubchem"]["Triptolide"]["SMILES"]},
]


def prepare_receptors_and_native():
    keep_het = {"SEP", "TPO", "PTR", "KCX", "CSO"}
    parser = PDBParser(QUIET=True)
    meta_rows = []
    for t in TARGETS:
        gene, pdb, ch, lig, resi = t["gene"], t["pdb"], t["chain"], t["lig"], t["resi"]
        in_pdb = os.path.join(PDB_DIR, f"{pdb}.pdb")
        with open(in_pdb, "r", encoding="utf-8") as fh:
            raw_lines = fh.read().splitlines()

        # 1. Clean Chain A receptor PDB (protein + modified active-site phosphorylated aa)
        rec_lines = []
        for l in raw_lines:
            if l.startswith("ATOM") and len(l) > 21 and l[21] == ch and l[16] in (" ", "A"):
                rec_lines.append(l[:16] + " " + l[17:])
            elif l.startswith("HETATM") and len(l) > 21 and l[21] == ch and l[17:20].strip() in keep_het and l[16] in (" ", "A"):
                rec_lines.append(l[:16] + " " + l[17:])
            elif l.startswith("TER") and len(l) > 21 and l[21] == ch:
                rec_lines.append(l)
                break
        clean_pdb = os.path.join(REC_DIR, f"{gene}_{pdb}_clean.pdb")
        with open(clean_pdb, "w", encoding="utf-8") as fw:
            fw.write("\n".join(rec_lines) + "\nEND\n")

        # Prepare receptor PDBQT via Meeko using cwd=REC_DIR + ASCII relative paths
        rec_prefix = f"{gene}_{pdb}"
        r = subprocess.run(
            [MK_REC, "--read_pdb", f"{gene}_{pdb}_clean.pdb", "-o", rec_prefix, "-p", "--allow_bad_res"],
            cwd=REC_DIR, capture_output=True, text=True
        )
        if r.returncode != 0:
            raise RuntimeError(f"mk_prepare_receptor failed for {gene}: {r.stderr}")

        # 2. Extract native crystallographic heavy-atom ligand + assign exact bond orders
        het_lines = []
        for l in raw_lines:
            if l.startswith("HETATM") and len(l) > 21 and l[21] == ch and l[17:20].strip() == lig and l[16] in (" ", "A"):
                if int(l[22:26].strip()) == resi:
                    elem = l[76:78].strip() if len(l) >= 78 else ""
                    if elem != "H" and not l[12:16].strip().startswith("H"):
                        het_lines.append(l[:16] + " " + l[17:])
        con_lines = [l for l in raw_lines if l.startswith("CONECT")]
        pdb_mol = Chem.MolFromPDBBlock("\n".join(het_lines + con_lines), sanitize=False, removeHs=True)
        with open(os.path.join(LIG_DIR, f"{lig}_ideal.sdf"), "r", encoding="utf-8") as sf:
            tmpl = Chem.MolFromMolBlock(sf.read(), sanitize=True, removeHs=True)
        native_mol = AllChem.AssignBondOrdersFromTemplate(tmpl, pdb_mol)
        Chem.SanitizeMol(native_mol)

        # Save native heavy-atom crystal pose SDF for exact RMSD reference
        native_ref_sdf = os.path.join(LIG_PDBQT_DIR, f"native_{gene}_{lig}_ref.sdf")
        with open(native_ref_sdf, "w", encoding="utf-8") as nf:
            nf.write(Chem.MolToMolBlock(native_mol))

        # Protonate & prepare native ligand PDBQT
        native_h = Chem.AddHs(native_mol, addCoords=True)
        prep = MoleculePreparation()
        setups = prep.prepare(native_h)
        pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(setups[0])
        if not is_ok:
            raise RuntimeError(f"Meeko native ligand failed for {gene}/{lig}: {err}")
        with open(os.path.join(LIG_PDBQT_DIR, f"native_{gene}_{lig}.pdbqt"), "w", encoding="utf-8") as lf:
            lf.write(pdbqt_str)

        # Box geometry around co-crystal ligand
        conf = native_mol.GetConformer()
        coords = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z] for i in range(native_mol.GetNumAtoms())])
        ctr = np.round(coords.mean(axis=0), 3)
        span = coords.max(axis=0) - coords.min(axis=0)
        box = np.round(np.maximum(20.0, np.ceil(span + 10.0)), 1)
        meta_rows.append({
            **t,
            "rec_pdbqt": f"{rec_prefix}.pdbqt",
            "native_pdbqt": f"native_{gene}_{lig}.pdbqt",
            "native_ref_sdf": native_ref_sdf,
            "cx": float(ctr[0]), "cy": float(ctr[1]), "cz": float(ctr[2]),
            "sx": float(box[0]), "sy": float(box[1]), "sz": float(box[2]),
            "n_heavy_native": int(native_mol.GetNumAtoms()),
        })
        print(f"Prepared receptor {gene} ({pdb}/{lig}): ctr={ctr.tolist()} box={box.tolist()}", flush=True)
    return meta_rows


def prepare_tcm_ligands():
    out = []
    for lig in TCM_LIGANDS:
        mol = Chem.MolFromSmiles(lig["smiles"])
        mol_h = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        cids = AllChem.EmbedMultipleConfs(mol_h, numConfs=20, params=params)
        if len(cids) == 0:
            AllChem.EmbedMolecule(mol_h, randomSeed=42)
            cids = [0]
        res = AllChem.MMFFOptimizeMoleculeConfs(mol_h, maxIters=500, numThreads=0)
        best_cid = int(min(range(len(cids)), key=lambda i: res[i][1] if res[i][0] == 0 else 1e9))
        # Isolate lowest-energy conformer
        best_mol = Chem.Mol(mol_h, False, best_cid)
        prep = MoleculePreparation()
        setups = prep.prepare(best_mol)
        pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(setups[0])
        if not is_ok:
            raise RuntimeError(f"Meeko failed for TCM {lig['name']}: {err}")
        fn = f"tcm_{lig['name']}.pdbqt"
        with open(os.path.join(LIG_PDBQT_DIR, fn), "w", encoding="utf-8") as f:
            f.write(pdbqt_str)
        sdf_fn = os.path.join(LIG_PDBQT_DIR, f"tcm_{lig['name']}.sdf")
        with open(sdf_fn, "w", encoding="utf-8") as f:
            f.write(Chem.MolToMolBlock(best_mol))
        out.append({**lig, "pdbqt": fn, "sdf": sdf_fn, "n_heavy": int(mol.GetNumHeavyAtoms()), "n_rot": int(Chem.rdMolDescriptors.CalcNumRotatableBonds(mol))})
        print(f"Prepared TCM ligand {lig['name']} (CID={lig['cid']}): heavy={out[-1]['n_heavy']}, rot={out[-1]['n_rot']}", flush=True)
    return out


def run_vina_job(rec_file, lig_file, out_file, cx, cy, cz, sx, sy, sz, exhaustiveness=16, num_modes=9, seed=42, cpus=4):
    abs_out = os.path.join(OUT_PDBQT_DIR, out_file)
    log_txt_path = abs_out.replace(".pdbqt", ".log")
    if os.path.exists(abs_out) and os.path.getsize(abs_out) > 200 and os.path.exists(log_txt_path):
        with open(log_txt_path, "r", encoding="utf-8") as lf:
            stdout_txt = lf.read()
    else:
        rel_rec = os.path.relpath(os.path.join(REC_DIR, rec_file), WORK_DIR).replace("\\", "/")
        rel_lig = os.path.relpath(os.path.join(LIG_PDBQT_DIR, lig_file), WORK_DIR).replace("\\", "/")
        rel_out = os.path.relpath(abs_out, WORK_DIR).replace("\\", "/")
        cmd = [
            VINA_EXE,
            "--receptor", rel_rec,
            "--ligand", rel_lig,
            "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz),
            "--size_x", str(sx), "--size_y", str(sy), "--size_z", str(sz),
            "--exhaustiveness", str(exhaustiveness),
            "--num_modes", str(num_modes),
            "--seed", str(seed),
            "--cpu", str(cpus),
            "--out", rel_out,
        ]
        res = subprocess.run(cmd, cwd=WORK_DIR, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"Vina failed ({out_file}): {res.stderr}\n{res.stdout}")
        stdout_txt = res.stdout
        with open(log_txt_path, "w", encoding="utf-8") as lf:
            lf.write(stdout_txt)
    # Parse affinities from stdout table
    modes = []
    for line in stdout_txt.splitlines():
        m = re.match(r"^\s*(\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)", line)
        if m:
            modes.append({
                "mode": int(m.group(1)),
                "affinity_kcal": float(m.group(2)),
                "rmsd_lb": float(m.group(3)),
                "rmsd_ub": float(m.group(4)),
            })
    return modes, abs_out


def analyze_pose_contacts(clean_pdb_path, rec_pdbqt_path, pose_pdbqt_path):
    # Parse residues physically present in the docked receptor PDBQT (ignores residues dropped by --allow_bad_res)
    present_resnums = set()
    with open(rec_pdbqt_path, "r", encoding="utf-8") as rfh:
        for line in rfh:
            if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 26:
                try:
                    present_resnums.add(int(line[22:26].strip()))
                except ValueError:
                    pass
    with open(pose_pdbqt_path, "r", encoding="utf-8") as fh:
        pdbqt_txt = fh.read()
    pmol = PDBQTMolecule(pdbqt_txt)
    rdk_mols = RDKitMolCreate.from_pdbqt_mol(pmol)
    # Use top-1 pose (conformer 0 of first mol or split)
    top_mol = rdk_mols[0]
    lig_noH = Chem.RemoveHs(top_mol)
    conf0 = lig_noH.GetConformer(0)

    # Extract ligand heavy atoms and polar N/O/S/F/P atoms
    lig_pts = []
    lig_polar = []
    lig_hydrophobic = []
    for i, a in enumerate(lig_noH.GetAtoms()):
        pos = conf0.GetAtomPosition(i)
        xyz = np.array([pos.x, pos.y, pos.z])
        sym = a.GetSymbol()
        lig_pts.append(xyz)
        if sym in ("N", "O", "S", "P"):
            lig_polar.append((i, sym, xyz))
        elif sym in ("C", "F", "CL", "BR"):
            lig_hydrophobic.append((i, sym, xyz))

    parser = PDBParser(QUIET=True)
    chA = parser.get_structure("rec", clean_pdb_path)[0]["A"]

    hbonds = []
    hydrophobic = []
    res_min_dist = {}
    for res in chA:
        rname = res.resname.strip()
        rid = res.id[1]
        if rid not in present_resnums:
            continue
        rkey = f"{rname}{rid}"
        min_d = 99.0
        has_hb = False
        has_hp = False
        best_hb = 99.0
        best_hp = 99.0
        for atom in res:
            aname = atom.name.strip()
            el = atom.element.strip()
            if el == "H":
                continue
            axyz = atom.coord
            for lxyz in lig_pts:
                d = float(np.linalg.norm(axyz - lxyz))
                if d < min_d:
                    min_d = d
            if el in ("N", "O", "S"):
                for _, lsym, lxyz in lig_polar:
                    d = float(np.linalg.norm(axyz - lxyz))
                    if d <= 3.5 and d < best_hb:
                        best_hb = d
                        has_hb = True
            if el == "C":
                for _, lsym, lxyz in lig_hydrophobic:
                    d = float(np.linalg.norm(axyz - lxyz))
                    if d <= 4.0 and d < best_hp:
                        best_hp = d
                        has_hp = True
        if min_d <= 4.5:
            res_min_dist[rkey] = round(min_d, 2)
        if has_hb:
            hbonds.append((rkey, round(best_hb, 2)))
        if has_hp:
            hydrophobic.append((rkey, round(best_hp, 2)))

    hbonds.sort(key=lambda x: x[1])
    hydrophobic.sort(key=lambda x: x[1])
    return top_mol, hbonds, hydrophobic, res_min_dist


if __name__ == "__main__":
    print("=== Step 1: Prepare Receptors & Native Co-Crystal Ligands ===", flush=True)
    target_meta = prepare_receptors_and_native()
    print("\n=== Step 2: Prepare 6 TCM Bioactive Monomers ===", flush=True)
    tcm_meta = prepare_tcm_ligands()

    print("\n=== Step 3: Native Co-Crystal Redocking RMSD Validation (4 Small-Molecule Controls) ===", flush=True)
    redock_rows = []
    def run_redock(t, exh):
        modes, out_pq = run_vina_job(
            t["rec_pdbqt"], t["native_pdbqt"], f"redock_{t['gene']}_{t['lig']}.pdbqt",
            t["cx"], t["cy"], t["cz"], t["sx"], t["sy"], t["sz"], exhaustiveness=exh, num_modes=9, seed=42, cpus=16
        )
        with open(out_pq, "r", encoding="utf-8") as fh:
            pmol = PDBQTMolecule(fh.read())
        rdk_docked = RDKitMolCreate.from_pdbqt_mol(pmol)[0]
        docked_noH = Chem.RemoveHs(rdk_docked)
        with open(t["native_ref_sdf"], "r", encoding="utf-8") as rf:
            ref_mol = Chem.MolFromMolBlock(rf.read(), sanitize=True, removeHs=True)
        rmsds = []
        for cid in range(docked_noH.GetNumConformers()):
            m_copy = Chem.Mol(docked_noH, False, cid)
            rms = float(rdMolAlign.CalcRMS(m_copy, ref_mol))
            rmsds.append(round(rms, 3))
        top1_rmsd = rmsds[0]
        best_rmsd = min(rmsds)
        row = {
            "gene": t["gene"], "pdb": t["pdb"], "native_ligand": t["lig"],
            "exhaustiveness": exh,
            "top1_affinity_kcal": modes[0]["affinity_kcal"],
            "top1_rmsd_A": top1_rmsd,
            "best_mode_rmsd_A": best_rmsd,
            "best_rmsd_mode": int(rmsds.index(best_rmsd) + 1),
            "all_mode_rmsds": str(rmsds[:5]),
        }
        print(f"  Redock {t['gene']} ({t['pdb']}/{t['lig']}, exh={exh}): affinity={modes[0]['affinity_kcal']} kcal/mol | top1_RMSD={top1_rmsd} A | best_RMSD={best_rmsd} A (mode {rmsds.index(best_rmsd)+1})", flush=True)
        return row

    for t in [x for x in target_meta if x["gene"] != "STAT3"]:
        redock_rows.append(run_redock(t, 16))

    pd.DataFrame(redock_rows).to_csv(os.path.join(RES_DIR, "native_redock_validation.csv"), index=False)

    print("\n=== Step 4A: Dock 5 Small/Medium TCM Monomers (TORSDOF<=10) x 5 Targets (25 Complexes, exh=16) ===", flush=True)
    def run_pair(lig, t, exh=16, cpus=4):
        out_fn = f"dock_{lig['name']}__{t['gene']}_{t['pdb']}.pdbqt"
        modes, out_pq = run_vina_job(
            t["rec_pdbqt"], lig["pdbqt"], out_fn,
            t["cx"], t["cy"], t["cz"], t["sx"], t["sy"], t["sz"], exhaustiveness=exh, num_modes=9, seed=42, cpus=cpus
        )
        clean_pdb = os.path.join(REC_DIR, f"{t['gene']}_{t['pdb']}_clean.pdb")
        rec_pq = os.path.join(REC_DIR, t["rec_pdbqt"])
        top_mol, hbs, hps, near = analyze_pose_contacts(clean_pdb, rec_pq, out_pq)
        best_aff = modes[0]["affinity_kcal"]
        le = round(-best_aff / lig["n_heavy"], 3)
        drow = {
            "tcm_compound": lig["name"], "cn_name": lig["cn"], "herb": lig["herb"],
            "cid": lig["cid"], "mw": lig["mw"], "n_heavy": lig["n_heavy"], "n_rot": lig["n_rot"],
            "target_gene": t["gene"], "pdb_id": t["pdb"], "resolution_A": t["res_ang"],
            "exhaustiveness": exh,
            "best_affinity_kcal": best_aff,
            "mean_top3_kcal": round(float(np.mean([m["affinity_kcal"] for m in modes[:3]])), 2),
            "ligand_efficiency": le,
            "n_hbonds": len(hbs),
            "hbond_residues": "; ".join([f"{r}({d}A)" for r, d in hbs[:8]]),
            "n_hydrophobic_res": len(hps),
            "hydrophobic_residues": "; ".join([f"{r}({d}A)" for r, d in hps[:8]]),
            "pose_file": out_fn,
        }
        irows = []
        for rkey, d in hbs:
            irows.append({"tcm_compound": lig["name"], "target_gene": t["gene"], "pdb_id": t["pdb"], "affinity_kcal": best_aff, "contact_type": "HBond", "residue": rkey, "dist_A": d})
        for rkey, d in hps:
            irows.append({"tcm_compound": lig["name"], "target_gene": t["gene"], "pdb_id": t["pdb"], "affinity_kcal": best_aff, "contact_type": "Hydrophobic", "residue": rkey, "dist_A": d})
        return drow, irows

    dock_rows = []
    inter_rows = []
    fast_ligs = [l for l in tcm_meta if l["name"] != "Astragaloside_IV"]
    ast_lig = next(l for l in tcm_meta if l["name"] == "Astragaloside_IV")
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(run_pair, lig, t, 16, 4) for lig in fast_ligs for t in target_meta]
        for fut in as_completed(futs):
            drow, irows = fut.result()
            dock_rows.append(drow)
            inter_rows.extend(irows)
            print(f"  {drow['tcm_compound']:18s} -> {drow['target_gene']:7s} ({drow['pdb_id']}): {drow['best_affinity_kcal']:6.2f} kcal/mol | HBond={drow['n_hbonds']} | HP={drow['n_hydrophobic_res']}", flush=True)

    # Save 25-complex checkpoint immediately before heavy Astragaloside_IV
    pd.DataFrame(dock_rows).to_csv(os.path.join(RES_DIR, "tcm_vina_docking_summary.csv"), index=False)
    pd.DataFrame(inter_rows).to_csv(os.path.join(RES_DIR, "tcm_vina_interactions.csv"), index=False)

    print("\n=== Step 4B: Dock Large Macro-Glycoside Astragaloside_IV (TORSDOF=16, 55 heavy) x 5 Targets (Parallel 2x8 CPUs, exh=8) ===", flush=True)
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_pair, ast_lig, t, 8, 8) for t in target_meta]
        for fut in as_completed(futs):
            drow, irows = fut.result()
            dock_rows.append(drow)
            inter_rows.extend(irows)
            print(f"  {drow['tcm_compound']:18s} -> {drow['target_gene']:7s} ({drow['pdb_id']}): {drow['best_affinity_kcal']:6.2f} kcal/mol | HBond={drow['n_hbonds']} | HP={drow['n_hydrophobic_res']}", flush=True)

    df_dock = pd.DataFrame(dock_rows)
    df_inter = pd.DataFrame(inter_rows)
    df_dock.to_csv(os.path.join(RES_DIR, "tcm_vina_docking_summary.csv"), index=False)
    df_inter.to_csv(os.path.join(RES_DIR, "tcm_vina_interactions.csv"), index=False)
    piv = df_dock.pivot(index="tcm_compound", columns="target_gene", values="best_affinity_kcal")
    piv.to_csv(os.path.join(RES_DIR, "tcm_target_affinity_matrix.csv"))
    print("\n=== Affinity Matrix (kcal/mol) ===", flush=True)
    print(piv.to_string(), flush=True)

    print("\n=== Step 5: Native Co-Crystal Redocking Validation for Large STAT3/KQV (exh=6) ===", flush=True)
    t_stat3 = next(x for x in target_meta if x["gene"] == "STAT3")
    redock_rows.append(run_redock(t_stat3, 6))
    pd.DataFrame(redock_rows).to_csv(os.path.join(RES_DIR, "native_redock_validation.csv"), index=False)
