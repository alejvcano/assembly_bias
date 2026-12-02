"""Agreement between assembly-theory and the assembly indices of Rutter et al.
(2026) on 300 real molecules from each set."""
import pandas as pd, assembly_theory as at
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
rows = []
for nm, f in [("COCONUT", "output/natprod/coconut_vocab.parquet"), ("PubChem", "output/natprod/pubchem_vocab.parquet")]:
    d = pd.read_parquet(f)
    d = d[(d.bond_rdkit == d.Bond) & (d.AI >= 0) & d.AI_exact.astype(bool) & d.Bond.between(10, 40)].sample(300, random_state=2)
    for smi, ai in zip(d.smiles, d.AI):
        rows.append((nm, ai, at.index(Chem.MolToMolBlock(Chem.MolFromSmiles(smi)))))
r = pd.DataFrame(rows, columns=["set", "AI_rutter", "AI_ours"])
r.to_csv("output/natprod/ma_check.csv", index=False)
print((r.AI_rutter == r.AI_ours).mean(), (r.AI_ours - r.AI_rutter).abs().le(1).mean(), (r.AI_ours - r.AI_rutter).mean())
