"""Spread of assembly indices and of the bond-type mix (entropy, Kekule form) of
1,500 real natural products and of random molecules with 40 bonds (SI text)."""
import numpy as np, pandas as pd
from collections import Counter
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
def mix(smi):
    m = Chem.MolFromSmiles(smi); Chem.Kekulize(m, clearAromaticFlags=True)
    c = Counter((tuple(sorted((b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()))), b.GetBondTypeAsDouble())
                for b in m.GetBonds())
    p = np.array(list(c.values())) / m.GetNumBonds(); return -(p * np.log2(p)).sum()
c = pd.read_parquet("output/natprod/coconut_vocab.parquet")
c = c[(c.bond_rdkit == c.Bond) & (c.AI >= 0) & c.AI_exact.astype(bool) & (c.Bond == 40)].sample(1500, random_state=1)
g = pd.read_csv("output/natprod/generative_molecules.csv"); g = g[(g.chemistry == "COCONUT") & (g.Bond == 40)]
c["H"] = [mix(s) for s in c.smiles]; g["H"] = [mix(s) for s in g.smiles]
q = pd.qcut(c.H, 4, labels=False)
num = {"sd_real": c.AI.std(), "sd_rand": g.MA.std(), "Hsd_real": c.H.std(), "Hsd_rand": g.H.std(),
       "thr_real": (c.AI >= 15).mean(), "thr_rand": (g.MA >= 15).mean(),
       "thr_lowH": (c.AI[q == 0] >= 15).mean(), "thr_highH": (c.AI[q == 3] >= 15).mean()}
pd.Series(num).to_csv("output/natprod/large_molecules_numbers.csv", header=["value"]); print(pd.Series(num).round(3))
