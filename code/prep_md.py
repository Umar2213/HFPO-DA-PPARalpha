#!/usr/bin/env python
"""
prep_md.py — build solvated, ionised GROMACS systems from the saved docked poses.

Ligand topology is built robustly:
  * bond orders come from the CORRECT SMILES (RDKit template assignment),
  * 3D coordinates come from the docked pose,
  * GAFF2 params + AM1-BCC charges via acpype (net charge -1, the bound form).
Goat full-length AlphaFold model is trimmed to the LBD (resid >= 196).

    micromamba activate hfpo
    python prep_md.py
"""
import subprocess, sys, shutil, textwrap
from pathlib import Path

PROJ   = Path.home() / "hfpo_da_project"
POSES  = PROJ / "03_docking" / "results" / "poses"
RECS   = PROJ / "02_receptors" / "data" / "receptors"
MDDATA = PROJ / "04_md" / "data"; MDDATA.mkdir(parents=True, exist_ok=True)

# label -> (pose_basename, receptor_pdb, SMILES (anion), net_charge, trim_resid_min|None)
SYSTEMS = {
 "HFPO-DA_human_6LX4": (
     "HFPO-DA_human_6LX4_best", "6LX4_clean.pdb",
     "[O-]C(=O)C(F)(OC(F)(F)C(F)(F)C(F)(F)F)C(F)(F)F", -1, None),
 "HFPO-DA_goat_AF": (
     "HFPO-DA_goat_AF_best", "AF_goat.pdb",
     "[O-]C(=O)C(F)(OC(F)(F)C(F)(F)C(F)(F)F)C(F)(F)F", -1, 196),
 "Fenofibric_acid_human_6LX4": (
     "Fenofibric_acid_human_6LX4_best", "6LX4_clean.pdb",
     "[O-]C(=O)C(C)(C)Oc1ccc(C(=O)c2ccc(Cl)cc2)cc1", -1, None),
}

MDP = {
"ions.mdp": "integrator=steep\nnsteps=0\ncutoff-scheme=Verlet\ncoulombtype=PME\nrcoulomb=1.0\nrvdw=1.0\n",
"em.mdp": "integrator=steep\nemtol=1000\nemstep=0.01\nnsteps=50000\ncutoff-scheme=Verlet\ncoulombtype=PME\nrcoulomb=1.0\nrvdw=1.0\npbc=xyz\n",
"nvt.mdp": textwrap.dedent("""\
    integrator=md
    nsteps=250000
    dt=0.002
    nstxout-compressed=5000
    nstenergy=5000
    nstlog=5000
    continuation=no
    constraint_algorithm=lincs
    constraints=h-bonds
    cutoff-scheme=Verlet
    nstlist=20
    rcoulomb=1.0
    rvdw=1.0
    coulombtype=PME
    fourierspacing=0.16
    tcoupl=V-rescale
    tc-grps=Protein_LIG Water_and_ions
    tau_t=0.1 0.1
    ref_t=310 310
    pcoupl=no
    pbc=xyz
    gen_vel=yes
    gen_temp=310
    gen_seed=-1
"""),
"npt.mdp": textwrap.dedent("""\
    integrator=md
    nsteps=250000
    dt=0.002
    nstxout-compressed=5000
    nstenergy=5000
    nstlog=5000
    continuation=yes
    constraint_algorithm=lincs
    constraints=h-bonds
    cutoff-scheme=Verlet
    nstlist=20
    rcoulomb=1.0
    rvdw=1.0
    coulombtype=PME
    fourierspacing=0.16
    tcoupl=V-rescale
    tc-grps=Protein_LIG Water_and_ions
    tau_t=0.1 0.1
    ref_t=310 310
    pcoupl=C-rescale
    pcoupltype=isotropic
    tau_p=2.0
    ref_p=1.0
    compressibility=4.5e-5
    refcoord_scaling=com
    pbc=xyz
    gen_vel=no
"""),
"md.mdp": textwrap.dedent("""\
    integrator=md
    nsteps=50000000
    dt=0.002
    nstxout-compressed=5000
    nstenergy=5000
    nstlog=5000
    continuation=yes
    constraint_algorithm=lincs
    constraints=h-bonds
    cutoff-scheme=Verlet
    nstlist=20
    rcoulomb=1.0
    rvdw=1.0
    coulombtype=PME
    fourierspacing=0.16
    tcoupl=V-rescale
    tc-grps=Protein_LIG Water_and_ions
    tau_t=0.1 0.1
    ref_t=310 310
    pcoupl=C-rescale
    pcoupltype=isotropic
    tau_p=2.0
    ref_p=1.0
    pbc=xyz
    gen_vel=no
"""),
"mmpbsa.in": "&general\n startframe=1, endframe=2000, interval=10, verbose=2,\n/\n&gb\n igb=5, saltcon=0.15,\n/\n",
}

def run(cmd, cwd=None, inp=None, check=True):
    print("   $", cmd[:120])
    r = subprocess.run(cmd, shell=True, cwd=cwd, text=True, input=inp)
    if check and r.returncode:
        sys.exit(f"\n  FAILED: {cmd}\n")

def trim_receptor(src, dst, rmin):
    from Bio.PDB import PDBParser, PDBIO, Select
    class Keep(Select):
        def accept_residue(self, res): return res.id[1] >= rmin
    io = PDBIO()
    io.set_structure(PDBParser(QUIET=True).get_structure("r", str(src)))
    io.save(str(dst), Keep())

def lig_topology(pose_base, smiles, wdir, nc):
    pq = POSES / f"{pose_base}.pdbqt"
    ld = wdir / "ligprep"
    shutil.rmtree(ld, ignore_errors=True); ld.mkdir()
    mol2 = ld / "LIG.mol2"

    built = False
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        pose_pdb = ld / "pose.pdb"
        run(f"obabel {pq} -O {pose_pdb}")                # heavy-atom coords + CONECT
        pose = Chem.MolFromPDBFile(str(pose_pdb), removeHs=False, sanitize=False)
        templ = Chem.RemoveHs(Chem.MolFromSmiles(smiles))
        fixed = AllChem.AssignBondOrdersFromTemplate(templ, pose)   # correct bonds, pose coords
        fixed = Chem.AddHs(fixed, addCoords=True)
        sdf = ld / "LIG.sdf"
        w = Chem.SDWriter(str(sdf)); w.write(fixed); w.close()
        run(f"obabel {sdf} -O {mol2}")
        built = True
        print("   ligand bonds set from SMILES template (RDKit)")
    except Exception as e:
        print(f"   RDKit template path failed ({e}); falling back to obabel perception")
        run(f"obabel {pq} -O {mol2} -p 7.4")

    # GAFF2 + AM1-BCC + GROMACS files via acpype (wraps antechamber/parmchk2/tleap)
    run(f"acpype -i {mol2.name} -n {nc} -a gaff2 -b LIG", cwd=ld)
    gro = next(ld.rglob("LIG_GMX.gro")); itp = next(ld.rglob("LIG_GMX.itp"))
    shutil.copy(gro, wdir / "LIG.gro"); shutil.copy(itp, wdir / "LIG.itp")
    run(f"echo 0 | gmx genrestr -f {wdir/'LIG.gro'} -o {wdir/'posre_LIG.itp'} -fc 1000 1000 1000")

def build(label, pose_base, rec_pdb, smiles, nc, trim):
    print(f"\n{'='*55}\n {label}\n{'='*55}")
    wdir = MDDATA / label; wdir.mkdir(exist_ok=True)
    for n, t in MDP.items(): (wdir/n).write_text(t)

    rec = wdir / "receptor_in.pdb"
    if trim: trim_receptor(RECS/rec_pdb, rec, trim)
    else:    shutil.copy(RECS/rec_pdb, rec)

    if not (wdir/"LIG.itp").exists():
        lig_topology(pose_base, smiles, wdir, nc)

    run(f"python pdbfix.py {rec}")
    run(f"gmx pdb2gmx -f {rec} -o {wdir/'rec.gro'} -p {wdir/'topol.top'} "
        f"-ff amber99sb-ildn -water tip3p -ignh", cwd=wdir)

    top = (wdir/"topol.top").read_text()
    if '#include "LIG.itp"' not in top:
        top = top.replace("[ system ]",
            '#include "LIG.itp"\n\n#ifdef POSRES\n#include "posre_LIG.itp"\n#endif\n\n[ system ]')
    if "\nLIG " not in top and "\nLIG\t" not in top:
        top = top.rstrip() + "\nLIG    1\n"
    (wdir/"topol.top").write_text(top)

    rl = (wdir/"rec.gro").read_text().splitlines()
    ll = (wdir/"LIG.gro").read_text().splitlines()
    nr, nl = int(rl[1]), int(ll[1])
    (wdir/"complex.gro").write_text(
        f"complex\n{nr+nl}\n" + "\n".join(rl[2:-1] + ll[2:-1]) + "\n" + rl[-1] + "\n")

    run(f"gmx editconf -f {wdir/'complex.gro'} -o {wdir/'box.gro'} -c -d 1.2 -bt dodecahedron")
    run(f"gmx solvate -cp {wdir/'box.gro'} -cs spc216.gro -o {wdir/'solv.gro'} -p {wdir/'topol.top'}")
    run(f"python fix_topology.py {wdir}")
    run(f"gmx grompp -f {wdir/'ions.mdp'} -c {wdir/'solv.gro'} -p {wdir/'topol.top'} "
        f"-o {wdir/'ions.tpr'} -maxwarn 4")
    run(f"gmx genion -s {wdir/'ions.tpr'} -o {wdir/'ions.gro'} -p {wdir/'topol.top'} "
        f"-pname NA -nname CL -neutral -conc 0.15", inp="SOL\n")
    print(f"  OK ready: {label}/ions.gro")

def main():
    for label, (pose, rec, smi, nc, trim) in SYSTEMS.items():
        if (MDDATA/label/"ions.gro").exists():
            print(f"  skip {label} (already built)"); continue
        build(label, pose, rec, smi, nc, trim)
    print("\nAll systems prepped. Next: run_md.sh")

if __name__ == "__main__":
    main()

def fix_missing_atoms(pdb_path):
    """Rebuild missing heavy atoms (e.g. truncated Lys/Arg side chains) in place."""
    from pdbfixer import PDBFixer
    from openmm.app import PDBFile
    
    print(f"   → Fixing missing heavy atoms in {pdb_path}")
    fx = PDBFixer(filename=pdb_path)
    
    fx.findMissingResidues()
    fx.missingResidues = {}                    # don't add flanking residues
    
    fx.findNonstandardResidues()
    fx.replaceNonstandardResidues()
    
    fx.removeHeterogens(False)                 # protein only
    
    fx.findMissingAtoms()                      # missing HEAVY atoms
    fx.addMissingAtoms()                       # build them (no H)
    
    with open(pdb_path, "w") as fh:
        PDBFile.writeFile(fx.topology, fx.positions, fh, keepIds=True)
    
    print(f"   missing heavy atoms rebuilt (pdbfixer): {pdb_path}")
