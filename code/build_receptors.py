#!/usr/bin/env python3
"""
Module 02 - Receptor preparation and cross-species PPARalpha comparison.

Runs ON THE SERVER (needs internet to UniProt / AlphaFold-EBI / RCSB).

Steps:
  1. Query UniProt for PPARA in 7 species -> save sequences (also feeds Module 08).
  2. Download AlphaFold models for human (Q07869) and goat.
  3. Download experimental human PPARalpha LBD (PDB 6LX4) from RCSB.
  4. Clean receptors (strip waters/het), record the co-crystal ligand -> pocket centre + pocket residues.
  5. Superpose goat AlphaFold model onto human 6LX4 LBD -> backbone RMSD + matched identity.
  6. Pairwise global identity of each species to human PPARalpha.

Outputs (../data and ../results):
  sequences/<species>.fasta, all_ppara.fasta
  receptors/6LX4_clean.pdb, AF_human.pdb, AF_goat.pdb
  results/pocket_residues_6LX4.txt, results/comparison.json
"""
import os, sys, time, json, urllib.request
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.normpath(os.path.join(HERE, "..", "data"))
RES  = os.path.normpath(os.path.join(HERE, "..", "results"))
SEQD = os.path.join(DATA, "sequences")
RECD = os.path.join(DATA, "receptors")
for d in (DATA, RES, SEQD, RECD):
    os.makedirs(d, exist_ok=True)

UA = {"User-Agent": "Mozilla/5.0 (academic research) python-urllib"}  # UniProt blocks empty UA

# common name -> NCBI taxonomy id
ORG = {"human": 9606, "goat": 9925, "cow": 9913, "sheep": 9940,
       "pig": 9823, "mouse": 10090, "rat": 10116}

LIG_CUTOFF = 4.5   # Angstrom, for pocket-residue definition around the co-crystal ligand


def fetch(url, timeout=90, tries=3):
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last = e
            print(f"   retry {k+1}/{tries} for {url.split('/')[2]} ({e})")
            time.sleep(4)
    raise last


def uniprot_best(taxid):
    """Return best PPARA entry (prefer reviewed Swiss-Prot, then longest)."""
    base = "https://rest.uniprot.org/uniprotkb/search"
    q = (f"?query=gene:PPARA+AND+organism_id:{taxid}"
         f"&format=tsv&fields=accession,reviewed,length,sequence&size=100")
    data = fetch(base + q).decode()
    rows = [l.split("\t") for l in data.strip().splitlines()[1:] if l.strip()]
    rows = [r for r in rows if len(r) >= 4 and r[3]]
    if not rows:
        return None
    rows.sort(key=lambda r: (r[1] != "reviewed", -int(r[2])))
    acc, rev, length, seq = rows[0][0], rows[0][1], int(rows[0][2]), rows[0][3]
    return {"acc": acc, "reviewed": rev, "length": length, "seq": seq}


def get_sequences():
    print("[1] UniProt PPARalpha sequences")
    seqs = {}
    for name, taxid in ORG.items():
        try:
            e = uniprot_best(taxid)
        except Exception as ex:
            print(f"   {name}: FAILED ({ex})"); continue
        if not e:
            print(f"   {name}: no hit"); continue
        seqs[name] = e
        with open(os.path.join(SEQD, f"{name}.fasta"), "w") as fh:
            fh.write(f">{name}_PPARA|{e['acc']}|{e['reviewed']}\n{e['seq']}\n")
        print(f"   {name:6s} {e['acc']:10s} {e['reviewed']:10s} len={e['length']}")
    with open(os.path.join(SEQD, "all_ppara.fasta"), "w") as fh:
        for name, e in seqs.items():
            fh.write(f">{name}_PPARA|{e['acc']}\n{e['seq']}\n")
    return seqs


def af_lookup(acc):
    """Return (entryId, pdbUrl, cifUrl) from the AlphaFold API."""
    try:
        data = json.loads(fetch(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", tries=2).decode())
        if data:
            d = data[0]
            return d.get("entryId"), d.get("pdbUrl"), d.get("cifUrl")
    except Exception as ex:
        print(f"   API lookup failed for {acc}: {ex}")
    return None, None, None


def get_structures(seqs):
    print("[2] AlphaFold models (via API)")
    out = {}
    for name in ("human", "goat"):
        if name not in seqs:
            print(f"   {name}: no accession, skip"); continue
        acc = seqs[name]["acc"]
        entry, pdb_url, cif_url = af_lookup(acc)
        print(f"   {name}: acc={acc}  entryId={entry}")
        if pdb_url:
            print(f"        API pdbUrl host = {pdb_url.split('/')[2]}")
        # try, in order: API pdbUrl, direct v4 pdb, API cifUrl, direct v4 cif
        cands = []
        if pdb_url: cands.append((pdb_url, "pdb"))
        cands.append((f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v4.pdb", "pdb"))
        if cif_url: cands.append((cif_url, "cif"))
        cands.append((f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v4.cif", "cif"))
        for url, ext in cands:
            try:
                blob = fetch(url, tries=2)
                p = os.path.join(RECD, f"AF_{name}.{ext}")
                open(p, "wb").write(blob)
                out[name] = p
                print(f"        -> saved AF_{name}.{ext} ({len(blob)//1024} kB) from {url.split('/')[2]}")
                break
            except Exception as ex:
                print(f"        x {url.split('/')[2]} [{ext}]: {ex}")
    print("[3] Experimental human LBD (PDB 6LX4)")
    try:
        pdb = fetch("https://files.rcsb.org/download/6LX4.pdb")
        p = os.path.join(RECD, "6LX4.pdb")
        open(p, "wb").write(pdb)
        out["6LX4"] = p
        print(f"   6LX4.pdb  {len(pdb)//1024} kB")
    except Exception as ex:
        print(f"   6LX4: FAILED ({ex})")
    return out


def clean_and_pocket(structs):
    """Clean 6LX4, find co-crystal ligand -> pocket centre + residues."""
    from Bio.PDB import PDBParser, PDBIO, Select
    print("[4] Clean receptor + define pocket from 6LX4 ligand")
    info = {}
    if "6LX4" not in structs:
        print("   no 6LX4, skipping pocket"); return info
    parser = PDBParser(QUIET=True)
    s = parser.get_structure("6LX4", structs["6LX4"])
    model = next(s.get_models())
    # pick the longest protein chain as the LBD
    def is_aa(res):
        return res.id[0] == " "
    chains = sorted(model, key=lambda c: sum(is_aa(r) for r in c), reverse=True)
    lbd = chains[0]
    # candidate ligand = largest non-water hetero residue
    ligs = []
    for ch in model:
        for r in ch:
            if r.id[0].startswith("H_") and r.resname not in ("HOH", "EDO", "SO4", "GOL", "CL", "NA"):
                ligs.append(r)
    ligs.sort(key=lambda r: sum(1 for _ in r.get_atoms()), reverse=True)
    if ligs:
        print("   candidate ligands (name: heavy atoms):",
              ", ".join(f"{r.resname}:{sum(1 for _ in r.get_atoms())}" for r in ligs[:8]))
    pocket_res = []
    centre = None
    if ligs:
        lig = ligs[0]
        lat = np.array([a.coord for a in lig.get_atoms()])
        centre = lat.mean(axis=0)
        for r in lbd:
            if not is_aa(r):
                continue
            ra = np.array([a.coord for a in r.get_atoms()])
            d = np.min(np.linalg.norm(ra[:, None, :] - lat[None, :, :], axis=-1))
            if d <= LIG_CUTOFF:
                pocket_res.append((r.resname, r.id[1]))
        info["ligand"] = lig.resname
        info["pocket_centre"] = [round(float(x), 3) for x in centre]
        info["pocket_residues"] = [f"{n}{i}" for n, i in pocket_res]
        with open(os.path.join(RES, "pocket_residues_6LX4.txt"), "w") as fh:
            fh.write(f"# ligand {lig.resname}; centre {info['pocket_centre']}\n")
            fh.write("\n".join(info["pocket_residues"]) + "\n")
        print(f"   ligand={lig.resname}  centre={info['pocket_centre']}  "
              f"pocket residues={len(pocket_res)}")
    else:
        print("   no co-crystal ligand found (apo structure?)")

    class Keep(Select):
        def accept_residue(self, res):
            return res.get_parent().id == lbd.id and is_aa(res)
    io = PDBIO(); io.set_structure(s)
    io.save(os.path.join(RECD, "6LX4_clean.pdb"), Keep())
    print("   wrote 6LX4_clean.pdb (LBD protein only)")
    return info


AA3TO1 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E',
          'GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F',
          'PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}


def _chain_ca(path):
    """Return (one-letter sequence, Nx3 CA coords) of the longest protein chain."""
    from Bio.PDB import PDBParser, MMCIFParser
    parser = MMCIFParser(QUIET=True) if path.endswith(".cif") else PDBParser(QUIET=True)
    model = next(parser.get_structure("x", path).get_models())
    best, bestn = None, -1
    for ch in model:
        res = [r for r in ch if r.id[0] == " " and "CA" in r and r.resname in AA3TO1]
        if len(res) > bestn:
            best, bestn = res, len(res)
    seq = "".join(AA3TO1[r.resname] for r in best)
    ca = np.array([r["CA"].coord for r in best], dtype=float)
    return seq, ca


def _kabsch_rmsd(P, Q):
    """Optimal-superposition RMSD: rotate/translate P onto Q."""
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    Pr = (R @ Pc.T).T
    return float(np.sqrt(((Pr - Qc) ** 2).sum() / len(P)))


def superpose(structs):
    print("[5] Superpose goat AlphaFold model onto human 6LX4")
    out = {}
    if "goat" not in structs or "6LX4" not in structs:
        print("   missing goat AF or 6LX4, skip"); return out
    from Bio.Align import PairwiseAligner, substitution_matrices
    try:
        seqH, caH = _chain_ca(structs["6LX4"])
        seqG, caG = _chain_ca(structs["goat"])
        aln = PairwiseAligner()
        aln.mode = "local"   # 6LX4 is the LBD fragment; find it within full-length goat
        aln.substitution_matrix = substitution_matrices.load("BLOSUM62")
        aln.open_gap_score = -11; aln.extend_gap_score = -1
        a = aln.align(seqH, seqG)[0]
        Hi, Gi = [], []
        for (h0, h1), (g0, g1) in zip(a.aligned[0], a.aligned[1]):
            for k in range(h1 - h0):
                Hi.append(h0 + k); Gi.append(g0 + k)
        ident = sum(1 for i, j in zip(Hi, Gi) if seqH[i] == seqG[j])
        n = len(Hi)
        rmsd = _kabsch_rmsd(caG[Gi], caH[Hi])
        out = {"matched_residues": n,
               "identity_at_matched_pct": round(100 * ident / n, 1),
               "CA_RMSD_goat_vs_human": round(rmsd, 3)}
        print(f"   matched {n} CA  identity={out['identity_at_matched_pct']}%  "
              f"RMSD={rmsd:.3f} A")
    except Exception as ex:
        print(f"   superpose FAILED ({ex})")
    return out


def identities(seqs):
    print("[6] Pairwise identity to human PPARalpha")
    out = {}
    if "human" not in seqs:
        print("   no human seq, skip"); return out
    from Bio.Align import PairwiseAligner, substitution_matrices
    aln = PairwiseAligner()
    aln.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aln.open_gap_score = -11; aln.extend_gap_score = -1
    h = seqs["human"]["seq"]
    for name, e in seqs.items():
        a = aln.align(h, e["seq"])[0]
        s1, s2 = a[0], a[1]
        ident = sum(1 for x, y in zip(s1, s2) if x == y and x != "-")
        cols = sum(1 for x, y in zip(s1, s2) if x != "-" and y != "-")
        pid = round(100 * ident / cols, 1) if cols else 0.0
        out[name] = pid
        print(f"   {name:6s} {pid:5.1f}% identity to human")
    return out


def main():
    seqs = get_sequences()
    structs = get_structures(seqs)
    pocket = clean_and_pocket(structs)
    sp = superpose(structs)
    ids = identities(seqs)
    summary = {"sequences": {k: v["acc"] for k, v in seqs.items()},
               "pocket": pocket, "superposition": sp, "identity_to_human": ids}
    with open(os.path.join(RES, "comparison.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print("\n=== SUMMARY ===")
    print(json.dumps(summary, indent=2))
    print(f"\nReceptors in {RECD}\nResults in {RES}")


if __name__ == "__main__":
    main()
