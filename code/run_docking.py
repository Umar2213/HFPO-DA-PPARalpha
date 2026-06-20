#!/usr/bin/env python3
"""
Module 03 - Comparative ensemble docking into human (6LX4) and goat PPARalpha.

Runs ON THE SERVER (needs the vina conda env; receptors from Module 02).

Ligands (docked as physiological carboxylate ANIONS - how acids bind PPARalpha):
   HFPO-DA, fenofibric acid (active form of fenofibrate), WY-14643.
Receptors:
   human_6LX4 (experimental LBD), human_AF (AlphaFold), goat_AF (AlphaFold).
Method:
   - ligand prep: RDKit 3D + Meeko -> PDBQT
   - receptor prep: OpenBabel rigid PDBQT (-xr) at pH 7.4
   - box centre = centroid of the Module-02 pocket residues in each receptor
   - AutoDock Vina, N_SEEDS runs x N_MODES poses -> pooled ensemble
   - Vinardo rescoring (single seed) for rank robustness
   - stats: best, median, IQR, bootstrap 95% CI of the median
Outputs (../results):
   docking_poses.csv, docking_summary.csv, summary.json,
   fig_violin_<receptor>.png, fig_ecdf.png, fig_best_compare.png
"""
import os, json, subprocess, tempfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy
from vina import Vina

# ---------------- configuration ----------------
N_SEEDS   = 5         # docking replicas per ligand/receptor (raise for tighter CIs)
EXHAUST   = 16        # Vina exhaustiveness
N_MODES   = 20        # poses per run
BOX       = 24.0      # cubic box edge (A); PPARa LBP is large
CPU       = 16        # cores per Vina job

HERE = os.path.dirname(os.path.abspath(__file__))
REC  = os.path.normpath(os.path.join(HERE, "..", "..", "02_receptors", "data", "receptors"))
OUT  = os.path.normpath(os.path.join(HERE, "..", "results"))
os.makedirs(OUT, exist_ok=True)

LIGANDS = {
    "HFPO-DA":         "[O-]C(=O)C(F)(OC(F)(F)C(F)(F)F)C(F)(F)F",
    "Fenofibric_acid": "CC(C)(Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1)C(=O)[O-]",
    "WY-14643":        "Cc1cccc(Nc2cc(Cl)nc(SCC(=O)[O-])n2)c1C",
}

RECEPTORS = {
    "human_6LX4": os.path.join(REC, "6LX4_clean.pdb"),
    "human_AF":   os.path.join(REC, "AF_human.pdb"),
    "goat_AF":    os.path.join(REC, "AF_goat.pdb"),
}

# PPARa orthosteric pocket residue numbers (from Module 02, 6LX4)
POCKET_RESNUMS = [273, 276, 277, 280, 314, 318, 351, 354, 355,
                  440, 444, 447, 448, 454, 455, 456, 460, 464]


def prep_ligand(smiles):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(m, randomSeed=0xf00d) != 0:
        AllChem.EmbedMolecule(m, randomSeed=0xf00d, useRandomCoords=True)
    AllChem.MMFFOptimizeMolecule(m)
    setups = MoleculePreparation().prepare(m)
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise RuntimeError(f"ligand prep failed: {err}")
    return pdbqt


def prep_receptor(pdb_path, out_pdbqt):
    # protein-only rigid receptor pdbqt via OpenBabel
    cmd = ["obabel", pdb_path, "-O", out_pdbqt, "-xr", "-p", "7.4"]
    subprocess.run(cmd, check=True, capture_output=True)
    return out_pdbqt


def box_center(pdb_path):
    from Bio.PDB import PDBParser
    model = next(PDBParser(QUIET=True).get_structure("r", pdb_path).get_models())
    coords, hit = [], []
    for ch in model:
        for r in ch:
            if r.id[0] == " " and r.id[1] in POCKET_RESNUMS and "CA" in r:
                coords.append(r["CA"].coord); hit.append(f"{r.resname}{r.id[1]}")
    if not coords:
        raise RuntimeError(f"no pocket residues found in {pdb_path}")
    c = np.mean(coords, axis=0)
    print(f"      box centre {c.round(2).tolist()} from {len(hit)} pocket residues")
    return [float(x) for x in c]


def dock(rec_pdbqt, lig_pdbqt, center, sf="vina", seeds=N_SEEDS):
    scores = []
    for s in range(seeds):
        v = Vina(sf_name=sf, cpu=CPU, seed=s + 1, verbosity=0)
        v.set_receptor(rec_pdbqt)
        v.compute_vina_maps(center=center, box_size=[BOX, BOX, BOX])
        v.set_ligand_from_string(lig_pdbqt)
        v.dock(exhaustiveness=EXHAUST, n_poses=N_MODES)
        e = np.atleast_2d(v.energies(n_poses=N_MODES))
        scores.extend(e[:, 0].tolist())
        if sf == "vinardo":      # one seed is enough for a rank check
            break
    return np.array(scores, dtype=float)


def boot_ci(x, n=10000):
    if len(x) < 2:
        return (float("nan"), float("nan"))
    rng = np.random.default_rng(0)
    meds = [np.median(rng.choice(x, len(x), replace=True)) for _ in range(n)]
    return (round(float(np.percentile(meds, 2.5)), 3),
            round(float(np.percentile(meds, 97.5)), 3))


def main():
    print("Preparing ligands ...")
    ligs = {name: prep_ligand(smi) for name, smi in LIGANDS.items()}
    print("  ", ", ".join(ligs))

    pose_rows, summ_rows, ecdf_data = [], [], {}
    for rname, rpdb in RECEPTORS.items():
        if not os.path.exists(rpdb):
            print(f"[skip] {rname}: {rpdb} not found"); continue
        print(f"\n=== receptor {rname} ===")
        rpdbqt = os.path.join(OUT, f"{rname}.pdbqt")
        prep_receptor(rpdb, rpdbqt)
        center = box_center(rpdb)
        for lname, lpdbqt in ligs.items():
            vina_scores = dock(rpdbqt, lpdbqt, center, sf="vina")
            vinardo_best = float(np.min(dock(rpdbqt, lpdbqt, center, sf="vinardo")))
            best = float(np.min(vina_scores)); med = float(np.median(vina_scores))
            q1, q3 = np.percentile(vina_scores, [25, 75])
            lo, hi = boot_ci(vina_scores)
            ecdf_data[(rname, lname)] = vina_scores
            for sc in vina_scores:
                pose_rows.append({"receptor": rname, "ligand": lname, "vina_kcal_mol": round(sc, 3)})
            summ_rows.append({"receptor": rname, "ligand": lname,
                              "best_vina": round(best, 3), "median_vina": round(med, 3),
                              "IQR": round(float(q3 - q1), 3),
                              "median_CI_low": lo, "median_CI_high": hi,
                              "best_vinardo": round(vinardo_best, 3),
                              "n_poses": len(vina_scores)})
            print(f"   {lname:16s} best={best:6.2f}  median={med:6.2f}  "
                  f"vinardo_best={vinardo_best:6.2f}  (n={len(vina_scores)})")

        # violin per receptor
        fig, ax = plt.subplots(figsize=(6, 4.5))
        names = list(ligs)
        data = [ecdf_data[(rname, ln)] for ln in names]
        parts = ax.violinplot(data, showmedians=True)
        ax.set_xticks(range(1, len(names) + 1)); ax.set_xticklabels(names, rotation=20)
        ax.set_ylabel("Vina docking score (kcal/mol)")
        ax.set_title(f"Docking ensemble - {rname}")
        fig.savefig(os.path.join(OUT, f"fig_violin_{rname}.png"), dpi=150, bbox_inches="tight")
        plt.close(fig)

    pd.DataFrame(pose_rows).to_csv(os.path.join(OUT, "docking_poses.csv"), index=False)
    summ = pd.DataFrame(summ_rows)
    summ.to_csv(os.path.join(OUT, "docking_summary.csv"), index=False)
    with open(os.path.join(OUT, "summary.json"), "w") as fh:
        json.dump(summ_rows, fh, indent=2)

    # ECDF across all receptor/ligand combos
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    for (rn, ln), sc in ecdf_data.items():
        xs = np.sort(sc); ys = np.arange(1, len(xs) + 1) / len(xs)
        ax.plot(xs, ys, label=f"{rn}:{ln}", lw=1)
    ax.set_xlabel("Vina docking score (kcal/mol)"); ax.set_ylabel("Cumulative fraction")
    ax.set_title("Pose-score ECDFs"); ax.legend(fontsize=6, ncol=2)
    fig.savefig(os.path.join(OUT, "fig_ecdf.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)

    # best-score comparison (human vs goat)
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    piv = summ.pivot(index="ligand", columns="receptor", values="best_vina")
    piv.plot(kind="bar", ax=ax)
    ax.set_ylabel("Best Vina score (kcal/mol)"); ax.set_title("Best docking score by receptor")
    ax.axhline(0, color="k", lw=0.5)
    fig.savefig(os.path.join(OUT, "fig_best_compare.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)

    print("\n=== SUMMARY ===")
    print(summ.to_string(index=False))
    print(f"\nOutputs in {OUT}")


if __name__ == "__main__":
    main()
