# IgAVN-scPagwas-scDRS

Reproducible analytical pipeline for the manuscript:

> **Genetics-Anchored Single-Cell Multi-Omics Decodes a Resident Microvascular–Glomerular Niche Divergence Between Adult IgA Vasculitis Nephritis, IgA Vasculitis, and IgA Nephropathy and Prioritizes Multi-Target Traditional Chinese Medicine Monomers**

## Overview

This repository provides the full end-to-end R (`4.6.1`) and Python (`3.12.16`) codebase and lightweight summary result tables supporting:

1. **Cross-Trait Single-Cell Polygenic Discovery (`scripts/01`–`09b`)**: Harmonizing FinnGen Release 12 GWAS (`D3_ALLERGPURPURA`, `N14_HENOCHSCHONLEIN_NEPHRITIS`, `N14_IGA_NEPHROPATHY`) onto the KPMP adult human kidney atlas (`22,876`-cell stratified discovery; `scPagwas v2.0.0`, `08b_scpagwas_fast_patch.R`).
2. **Full-Atlas Covariate-Adjusted Orthogonal Replication (`scripts/10`, `12`, `16`, `17`)**: Independent replication across all `107,344` KPMP cells (`45` donors, `57` subtypes) via `scDRS v1.0.2` across pure-GWAS `ACAT` (`nonMHC` vs. `fullGenome`) and `scPagwas` Top-1000-weighted tracks.
3. **Core Driver Enrichment & Complex-Aware Cell–Cell Communication (`scripts/11`, `13`, `14`, `15`)**: Four-database hypergeometric ORA (`KEGG`, `GO-BP`, `Reactome`, `MSigDB TFT`) and `1,000`-permutation `OmniPath/CellChatDB/CellPhoneDB` ligand–receptor modeling.
4. **Eight-Cohort External Patient Validation (`scripts/18`–`23`, `25a`)**: Glomerular vasculitis/IgAN (`GSE104948`, `GSE108109`, `GSE93798`, `GSE37460`, `GSE35488`), vasculitis PBMCs (`GSE41744`), and freshly isolated blood `CD14+` monocytes (`E-MTAB-13676`, `GSE58539`, `GSE14795`).
5. **Native-Redock-Calibrated TCM Structural Pharmacology (`scripts/21`–`21e`, `24`, `25b`)**: `Meeko v0.9.0` + `RDKit v2026.09.3` + `AutoDock Vina v1.2.7` co-crystal redocking verification (`RMSD = 0.221–1.267 A`) and docking of six bioactive TCM monomers across `IKBKB` (`4KIK`), `IRAK4` (`2OIC`), `TGFBR2` (`5QIN`), `ROCK2` (`7JOV`), and `STAT3` (`6NJS`).

## Directory Layout

- `scripts/`: Complete sequential analysis and plotting scripts (`00`–`25b`). Note: adjust the `BASE` / `base_dir` path variable at the top of scripts to point to your local working directory before execution.
- `results_summary/`: Lightweight CSV/TSV verification outputs underlying Manuscript **Tables 1–4** and **Figures 1–9**.
- `requirements.txt` & `environment_r.txt`: Pinned Python and R package versions.
- `CITATION.cff` & `LICENSE`: Open-source MIT license and citation metadata.

## Public Data Sources

- **FinnGen R12**: `D3_ALLERGPURPURA`, `N14_HENOCHSCHONLEIN_NEPHRITIS`, `N14_IGA_NEPHROPATHY` (`https://www.finngen.fi/en/access_results`)
- **KPMP Adult Kidney Atlas**: CELLxGENE UUID `32b9bdce-2481-4c85-ba1b-6ad5fcea844c` (`https://www.kpmp.org/`)
- **External Patient Cohorts**: NCBI GEO (`GSE104948`, `GSE108109`, `GSE93798`, `GSE37460`, `GSE35488`, `GSE41744`, `GSE58539`, `GSE14795`) & EMBL-EBI ArrayExpress (`E-MTAB-13676`)
- **Structures**: RCSB PDB (`4KIK`, `2OIC`, `5QIN`, `7JOV`, `6NJS`) & PubChem (`CIDs: 164676, 64982, 479503, 91520, 107985, 13943297`)
