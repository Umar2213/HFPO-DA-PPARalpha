#!/usr/bin/env python
"""
redock_corrected.py
  1. Verifies CORRECT ligand structures (prints formula/MW/F-count/heavy atoms).
  2. Re-docks corrected HFPO-DA into human_6LX4, human_AF, goat_AF (multi-seed
     ensemble -> regenerates the docking table + pose distribution).
  3. Saves the best pose for each MD system (incl. fenofibric-acid control) as PDB.

Run from anywhere with the hfpo env active:
    micromamba activate hfpo
    python redock_corrected.py
"""
import subprocess, json, csv
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from vina import Vina
from meeko import MoleculePreparation, PDBQTWriterLegacy

PROJ = Path.home() / "hfpo_da_project"
RES  = PROJ / "03_docking" / "results"
OUT  = RES / "poses"; OUT.mkdir(exist_ok=True)

# --- CORRECTED structures, anionic (carboxylate) forms, as they bind PPARa ----
LIG = {
    # GenX dimer acid: CF3-CF2-CF2-O-CF(CF3)-COO-   -> C6 F11 O3 (anion)
    "HFPO-DA":         "[O-]C(=O)C(F)(OC(F)(F)C(F)(F)C(F)(F)F)C(F)(F)F",
    "Fenofibric_acid": "[O-]C(=O)C(C)(C)Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1",
}

# receptor pdbqt + pocket box centre (from the validated Module 2/3 run)
REC = {
    "human_6LX4": (RES / "human_6LX4.pdbqt", [-7.74,  5.25, 17.66]),
    "human_AF":   (RES / "human_AF.pdbqt",   [-20.69, 4.57,  4.93]),
    "goat_AF":    (RES / "goat_AF.pdbqt",    [-13.93, 3.23, 11.48]),
}
BOX   = [24.0, 24.0, 24.0]
SEEDS = list(range(1, 13))   # 12 seeds for the ensemble

# HFPO-DA -> all 3 receptors (table + MD poses); fenofibric -> 1 (MD control pose)
DOCK_FULL = [("HFPO-DA", r) for r in REC]          # ensemble, saves table + best pose
DOCK_POSE = [("Fenofibric_acid", "human_6LX4")]    # best pose only (control)

def prep_ligand(name, smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        raise SystemExit(f"  bad SMILES for {name}")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    try:
        AllChem.MMFFOptimizeMolecule(mol)
    except Exception:
        AllChem.UFFOptimizeMolecule(mol)
    formula = rdMolDescriptors.CalcMolFormula(mol)
    nF      = sum(a.GetSymbol() == "F" for a in mol.GetAtoms())
    heavy   = mol.GetNumHeavyAtoms()
    mw      = Descriptors.MolWt(mol)
    print(f"  {name:16s} {formula:14s} MW={mw:7.2f}  F={nF:2d}  heavy={heavy}")
    prep   = MoleculePreparation()
    setups = prep.prepare(mol)
    pdbqt  = PDBQTWriterLegacy.write_string(setups[0])[0]
    p = OUT / f"{name}.pdbqt"; p.write_text(pdbqt)
    return p

def dock(lig_pdbqt, rec_pdbqt, centre, seed):
    v = Vina(sf_name="vina", seed=seed, verbosity=0)
    v.set_receptor(str(rec_pdbqt))
    v.set_ligand_from_file(str(lig_pdbqt))
    v.compute_vina_maps(center=centre, box_size=BOX)
    v.dock(exhaustiveness=16, n_poses=10)
    return v

print("=== [1] Verify corrected ligand structures ===")
print("  expect  HFPO-DA  C6F11O3 (anion)  MW~330  F=11  heavy=20")
lig_pdbqt = {n: prep_ligand(n, s) for n, s in LIG.items()}

print("\n=== [2] Ensemble docking (corrected HFPO-DA) + save best poses ===")
table, all_poses = {}, []
for lig, rec in DOCK_FULL:
    recpdbqt, centre = REC[rec]
    energies, best_v, best_e = [], None, 999
    for s in SEEDS:
        v = dock(lig_pdbqt[lig], recpdbqt, centre, s)
        es = [row[0] for row in v.energies()]
        energies += es
        if min(es) < best_e:
            best_e, best_v = min(es), v
    for e in energies:
        all_poses.append({"receptor": rec, "ligand": lig, "vina_kcal_mol": round(e, 3)})
    import statistics as st
    table[f"{lig}_{rec}"] = {"best": round(min(energies), 2),
                             "median": round(st.median(energies), 2),
                             "n_poses": len(energies)}
    pq = OUT / f"{lig}_{rec}_best.pdbqt"
    best_v.write_poses(str(pq), n_poses=1, overwrite=True)
    pdb = OUT / f"{lig}_{rec}_best.pdb"
    subprocess.run(f"obabel {pq} -O {pdb} -h", shell=True, capture_output=True)
    print(f"  {lig:16s} {rec:11s} best={min(energies):6.2f}  "
          f"median={st.median(energies):6.2f}  n={len(energies)}  -> {pdb.name}")

print("\n=== [3] Control pose (fenofibric acid) for MD ===")
for lig, rec in DOCK_POSE:
    recpdbqt, centre = REC[rec]
    v = dock(lig_pdbqt[lig], recpdbqt, centre, 42)
    e = v.energies(n_poses=1)[0][0]
    pq = OUT / f"{lig}_{rec}_best.pdbqt"
    v.write_poses(str(pq), n_poses=1, overwrite=True)
    pdb = OUT / f"{lig}_{rec}_best.pdb"
    subprocess.run(f"obabel {pq} -O {pdb} -h", shell=True, capture_output=True)
    print(f"  {lig:16s} {rec:11s} best={e:6.2f}  -> {pdb.name}")

# save corrected outputs
with open(RES / "hfpo_da_corrected_poses.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["receptor", "ligand", "vina_kcal_mol"]); w.writeheader()
    w.writerows(all_poses)
(RES / "corrected_summary.json").write_text(json.dumps(table, indent=2))
print("\nBest poses (for MD) in:", OUT)
print("Corrected HFPO-DA table -> corrected_summary.json + hfpo_da_corrected_poses.csv")
