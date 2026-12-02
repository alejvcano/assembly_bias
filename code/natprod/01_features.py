"""Repeated units in COCONUT natural products.
  n_sugar   rings of 5 or 6 atoms with one O and only sp3 C, with at least 2 or 3
            ring carbons carrying an exocyclic O
  n_aa      amide-linked alpha-amino-acid residues (N-C-C(=O)-N, unique alpha C)
  n_rep_rs  number of ring systems minus number of distinct ring systems
"""
import sys, pandas as pd, numpy as np
from multiprocessing import Pool
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
AA = Chem.MolFromSmarts("[NX3][CX4;!R,R][CX3](=O)[NX3]")

def sugar_rings(m):
    ri = m.GetRingInfo(); n = 0
    for ring in ri.AtomRings():
        if len(ring) not in (5, 6): continue
        atoms = [m.GetAtomWithIdx(i) for i in ring]
        o = [a for a in atoms if a.GetSymbol() == "O"]
        c = [a for a in atoms if a.GetSymbol() == "C"]
        if len(o) != 1 or len(c) != len(ring) - 1: continue
        if any(a.GetHybridization() != Chem.HybridizationType.SP3 for a in c): continue
        ox = sum(1 for a in c if any(nb.GetSymbol() == "O" and nb.GetIdx() not in ring
                                     for nb in a.GetNeighbors()))
        if ox >= (3 if len(ring) == 6 else 2): n += 1
    return n

def ring_systems(m):
    rings = [set(r) for r in m.GetRingInfo().AtomRings()]
    systems = []
    for r in rings:
        merged = [s for s in systems if s & r]
        for s in merged: systems.remove(s); r |= s
        systems.append(r)
    return [Chem.MolFragmentToSmiles(m, atomsToUse=sorted(s), canonical=True) for s in systems]

def feats(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return (np.nan,) * 5
    rs = ring_systems(m)
    n_aa = len({t[1] for t in m.GetSubstructMatches(AA)})
    return (m.GetNumBonds(), sugar_rings(m), n_aa, len(rs) - len(set(rs)), len(rs))

if __name__ == "__main__":
    df = pd.read_parquet(sys.argv[1])
    with Pool(2) as p:
        out = p.map(feats, df.smiles.tolist(), chunksize=2000)
    f = pd.DataFrame(out, columns=["bond_rdkit", "n_sugar", "n_aa", "n_rep_rs", "n_rs"])
    res = pd.concat([df[["identifier", "smiles", "Bond", "AI", "AI_exact", "is_chno", "MW"]].reset_index(drop=True), f], axis=1)
    res.to_parquet(sys.argv[2])
    print(res.describe().T.round(2)); print("bond match:", (res.bond_rdkit == res.Bond).mean())
