#!/usr/bin/env python3
"""
Module 01 - Structural read-across of HFPO-DA against PPARa agonists and PFAS comparators.

Replaces the underpowered n=8 logistic-regression "classifier" with a defensible,
applicability-domain-aware read-across:
  - RDKit 2D physicochemical descriptors
  - Morgan (ECFP4) fingerprint Tanimoto similarity to HFPO-DA and to the PPARa-agonist class
  - PCA of standardized chemical space (visual + quantitative neighbourhood)
  - Honest applicability-domain note: PFAS occupy a distinct region from drug-like agonists

All inputs are SMILES (documented PubChem CIDs). No external data files required.
Outputs: CSV tables + publication-style figures in ../results/
"""
import os, json
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, AllChem, Draw
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams.update({"figure.dpi": 150, "font.size": 11, "savefig.bbox": "tight",
                     "axes.spines.top": False, "axes.spines.right": False})

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "results"))
os.makedirs(OUT, exist_ok=True)

# name, SMILES (neutral form), PubChem CID, class
PANEL = [
    ("HFPO-DA",     "OC(=O)C(F)(OC(F)(F)C(F)(F)F)C(F)(F)F",                         114481, "query"),
    ("PFOA",        "OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",       9554, "PFAS"),
    ("PFNA",        "OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", 67821, "PFAS"),
    ("PFHxA",       "OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",                     67542, "PFAS"),
    ("PFOS",        "OS(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", 74483, "PFAS"),
    ("Fenofibrate", "CC(C)OC(=O)C(C)(C)Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1",                 3339, "PPARa_agonist"),
    ("WY-14643",    "Cc1cccc(Nc2cc(Cl)nc(SCC(=O)O)n2)c1C",                            5694, "PPARa_agonist"),
    ("Caffeine",    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",                                     2519, "negative"),
    ("Glucose",     "OCC1OC(O)C(O)C(O)C1O",                                          5793, "negative"),
]

DESCRIPTORS = {
    "MolWt": Descriptors.MolWt,
    "MolLogP": Descriptors.MolLogP,
    "TPSA": Descriptors.TPSA,
    "HBD": Descriptors.NumHDonors,
    "HBA": Descriptors.NumHAcceptors,
    "RotB": Descriptors.NumRotatableBonds,
    "FractionCSP3": Descriptors.FractionCSP3,
    "RingCount": Descriptors.RingCount,
    "nF": lambda m: sum(a.GetSymbol() == "F" for a in m.GetAtoms()),
    "FracF": lambda m: (sum(a.GetSymbol() == "F" for a in m.GetAtoms()) / m.GetNumAtoms()),
}

def main():
    rows, mols, fps = [], {}, {}
    for name, smi, cid, cls in PANEL:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            raise ValueError(f"Bad SMILES for {name}: {smi}")
        mols[name] = m
        fps[name] = AllChem.GetMorganFingerprintAsBitVect(m, radius=2, nBits=2048)
        row = {"name": name, "PubChemCID": cid, "class": cls,
               "canonical_smiles": Chem.MolToSmiles(m)}
        for d, fn in DESCRIPTORS.items():
            row[d] = round(float(fn(m)), 4)
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "descriptors.csv"), index=False)

    names = df["name"].tolist()
    # Tanimoto similarity matrix
    n = len(names)
    sim = np.zeros((n, n))
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            sim[i, j] = DataStructs.TanimotoSimilarity(fps[a], fps[b])
    sim_df = pd.DataFrame(sim, index=names, columns=names).round(3)
    sim_df.to_csv(os.path.join(OUT, "tanimoto_similarity.csv"))

    # Read-across summary: HFPO-DA similarity to each class
    qi = names.index("HFPO-DA")
    summary = {}
    for cls in ["PFAS", "PPARa_agonist", "negative"]:
        idx = [k for k, (nm, *_ , c) in enumerate(PANEL) if c == cls]
        summary[cls] = {
            "mean_tanimoto_to_HFPO_DA": round(float(np.mean([sim[qi, k] for k in idx])), 3),
            "max_tanimoto_to_HFPO_DA": round(float(np.max([sim[qi, k] for k in idx])), 3),
        }
    with open(os.path.join(OUT, "readacross_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)

    # PCA of standardized descriptors
    feat_cols = list(DESCRIPTORS.keys())
    X = StandardScaler().fit_transform(df[feat_cols].values)
    pca = PCA(n_components=2).fit(X)
    pcs = pca.transform(X)
    df["PC1"], df["PC2"] = pcs[:, 0], pcs[:, 1]
    df.to_csv(os.path.join(OUT, "descriptors_with_pca.csv"), index=False)

    # ---- Figure 1: similarity heatmap ----
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    im = ax.imshow(sim, cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(n)); ax.set_yticks(range(n))
    ax.set_xticklabels(names, rotation=90); ax.set_yticklabels(names)
    for i in range(n):
        for j in range(n):
            ax.text(j, i, f"{sim[i,j]:.2f}", ha="center", va="center",
                    color="white" if sim[i, j] < 0.6 else "black", fontsize=7)
    fig.colorbar(im, ax=ax, label="Tanimoto (ECFP4)")
    ax.set_title("Pairwise structural similarity")
    fig.savefig(os.path.join(OUT, "fig_tanimoto_heatmap.png"))
    plt.close(fig)

    # ---- Figure 2: chemical-space PCA ----
    colors = {"query": "#d62728", "PFAS": "#1f77b4",
              "PPARa_agonist": "#2ca02c", "negative": "#7f7f7f"}
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    for cls, c in colors.items():
        sub = df[df["class"] == cls]
        ax.scatter(sub["PC1"], sub["PC2"], s=90, c=c, label=cls,
                   edgecolor="k", linewidth=0.5, zorder=3)
    for _, r in df.iterrows():
        ax.annotate(r["name"], (r["PC1"], r["PC2"]), fontsize=8,
                    xytext=(4, 4), textcoords="offset points")
    ev = pca.explained_variance_ratio_ * 100
    ax.set_xlabel(f"PC1 ({ev[0]:.0f}%)"); ax.set_ylabel(f"PC2 ({ev[1]:.0f}%)")
    ax.set_title("Chemical space (standardized 2D descriptors)")
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(os.path.join(OUT, "fig_chemspace_pca.png"))
    plt.close(fig)

    print("=== Read-across summary (HFPO-DA vs class) ===")
    print(json.dumps(summary, indent=2))
    print("\nDescriptors:")
    print(df[["name", "class", "MolWt", "MolLogP", "nF", "FracF", "TPSA"]].to_string(index=False))
    print(f"\nOutputs written to {OUT}")

if __name__ == "__main__":
    main()
