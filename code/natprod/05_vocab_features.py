"""Bond types and repeated units of COCONUT molecules and the PubChem sample.
  n_bond_types  distinct bond types (unordered pair of elements and bond order,
                aromatic as its own order)
  bond_type_H   entropy (bits) of the bond-type frequencies
  n_elem        distinct heavy elements
  other columns as in 01_features.py and 02_features_extra.py
Usage: 05_vocab_features.py input(.parquet|.tsv.gz) output.parquet"""
import sys, numpy as np, pandas as pd
from collections import Counter
from multiprocessing import Pool
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
sys.path.insert(0, "code/natprod")
import importlib.util
def _load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
F1 = _load("f1", "code/natprod/01_features.py"); F2 = _load("f2", "code/natprod/02_features_extra.py")

def feats(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return (np.nan,) * 9
    bt = Counter()
    for b in m.GetBonds():
        e = tuple(sorted((b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol())))
        bt[(e, str(b.GetBondType()))] += 1
    tot = sum(bt.values())
    H = -sum(v / tot * np.log2(v / tot) for v in bt.values()) if tot else 0.0
    rs = F1.ring_systems(m)
    rep_brics, ch2 = F2.feats(smi)
    return (m.GetNumBonds(), len(bt), H, len({a.GetSymbol() for a in m.GetAtoms()}),
            rep_brics, len(rs) - len(set(rs)), F1.sugar_rings(m), ch2,
            int(all(a.GetSymbol() in "CNO" for a in m.GetAtoms())))

if __name__ == "__main__":
    src, dst = sys.argv[1], sys.argv[2]
    df = pd.read_parquet(src) if src.endswith(".parquet") else pd.read_csv(src, sep="\t")
    with Pool(2) as p:
        out = p.map(feats, df.smiles.tolist(), chunksize=2000)
    cols = ["bond_rdkit", "n_bond_types", "bond_type_H", "n_elem", "n_rep_brics", "n_rep_rs", "n_sugar", "chain_ch2", "only_CNO"]
    keep = [c for c in ["row", "identifier", "smiles", "Bond", "AI", "AI_exact"] if c in df.columns]
    res = pd.concat([df[keep].reset_index(drop=True), pd.DataFrame(out, columns=cols)], axis=1)
    res.to_parquet(dst); print(dst, len(res), "bond match:", (res.bond_rdkit == res.Bond).mean())
