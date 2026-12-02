"""More repeated units in COCONUT natural products.
  n_rep_brics  number of BRICS fragments minus number of distinct fragments
  chain_ch2    largest connected group of acyclic CH2 carbons
"""
import sys, pandas as pd, numpy as np
from multiprocessing import Pool
from rdkit import Chem, RDLogger
from rdkit.Chem import BRICS
RDLogger.DisableLog("rdApp.*")
CH2 = Chem.MolFromSmarts("[CH2;!R]")

def longest_ch2(m):
    idx = {t[0] for t in m.GetSubstructMatches(CH2)}
    best, seen = 0, set()
    for s in idx:
        if s in seen: continue
        comp, stack = set(), [s]
        while stack:
            a = stack.pop()
            if a in comp: continue
            comp.add(a)
            stack += [nb.GetIdx() for nb in m.GetAtomWithIdx(a).GetNeighbors() if nb.GetIdx() in idx]
        seen |= comp; best = max(best, len(comp))
    return best

def feats(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return (np.nan, np.nan)
    try:
        frag = Chem.GetMolFrags(BRICS.BreakBRICSBonds(m), asMols=True)
        keys = []
        for f in frag:
            f = Chem.RWMol(f)
            for a in sorted([a.GetIdx() for a in f.GetAtoms() if a.GetAtomicNum() == 0], reverse=True):
                f.RemoveAtom(a)
            keys.append(Chem.MolToSmiles(f))
        rep = len(keys) - len(set(keys))
    except Exception:
        rep = np.nan
    return (rep, longest_ch2(m))

if __name__ == "__main__":
    df = pd.read_parquet(sys.argv[1])
    with Pool(2) as p:
        out = p.map(feats, df.smiles.tolist(), chunksize=2000)
    df[["n_rep_brics", "chain_ch2"]] = pd.DataFrame(out, index=df.index)
    df.to_parquet(sys.argv[1]); print(df[["n_rep_brics", "chain_ch2"]].describe().round(2))
