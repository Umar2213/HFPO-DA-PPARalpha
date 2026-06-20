# HFPO-DA (GenX) & Fenofibric acid binding to PPARalpha — MD + MM-GBSA

Cross-species (human / goat) molecular dynamics study of HFPO-DA binding to the
PPARalpha ligand-binding domain, with fenofibric acid as a higher-affinity control.

## Systems (3 x 3 replicates, 100 ns each)
- HFPO-DA + human PPARalpha (crystal 6LX4)
- HFPO-DA + goat PPARalpha (AlphaFold model)
- Fenofibric acid + human PPARalpha (control)

## Key results
- Replicate-averaged MM-GBSA dG: human -24.53 +/- 3.88, goat -24.77 +/- 3.73,
  fenofibric -33.41 +/- 3.67 kcal/mol.
- Conserved binding pocket; goat residue numbering = human + 2.
- PLIP confirms conserved anchors (Ser280/282, Tyr314/316 H-bonds; Phe273/275
  fluorine halogen bond; His440 salt bridge), independent of the energetics.

## Layout
- figures/      final figures
- code/         analysis, plotting (incl. pubstyle.py), and PyMOL scripts
- data/         representative structures, PLIP reports, energetics, dynamics
- tables/       summary tables
- methods/      software versions and run parameters

Full trajectories archived separately (Zenodo) due to size.
