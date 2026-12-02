"""Difference in assembly index between PubChem molecules (1-in-99 sample) and
natural products, when PubChem molecules are grouped by bonds, bond types, elements
and repeated fragments. Groups with fewer than min_n PubChem molecules are dropped."""
import pandas as pd, numpy as np
def clean(d):
    return d[(d.bond_rdkit == d.Bond) & (d.AI >= 0) & d.AI_exact.astype(bool) & (d.Bond >= 5)].copy()
p = clean(pd.read_parquet("output/natprod/pubchem_vocab.parquet"))
c = clean(pd.read_parquet("output/natprod/coconut_vocab.parquet"))
H = np.loadtxt("output/natprod/pubchem_bond_ai_hist.csv", delimiter=",", dtype=np.int64)
pcm = (H * np.arange(H.shape[1])).sum(1) / np.maximum(H.sum(1), 1)
SETS = [("Bonds", ["Bond"]), ("+ bond types", ["Bond", "n_bond_types"]),
        ("+ elements", ["Bond", "n_bond_types", "n_elem"]),
        ("+ repeated fragments", ["Bond", "n_bond_types", "n_elem", "n_rep_brics"])]
def match(cc, keys, min_n=20):
    ref = p.groupby(keys).AI.agg(["mean", "size"]); ref = ref[ref["size"] >= min_n]
    m = cc.join(ref, on=keys, how="inner"); dd = m["mean"] - m.AI
    return dd.mean(), 1.96 * dd.std() / np.sqrt(len(dd)), len(m) / len(cc)
rows = []
for lab, keys in SETS:
    for subset, cc in [("All", c), ("C, N, O only", c[c.only_CNO == 1])]:
        for min_n in (20, 100):
            m, ci, cov = match(cc, keys, min_n)
            rows.append(dict(model=lab, subset=subset, min_n=min_n, deficit=m, ci=ci, coverage=cov))
res = pd.DataFrame(rows); res.to_csv("output/natprod/matched_deficits.csv", index=False); print(res.round(3))
# mean assembly index against number of bond types at fixed sizes
v = []
for nm, d in [("PubChem", p), ("COCONUT", c)]:
    g = d[d.Bond.isin([20, 30, 40])].groupby(["Bond", "n_bond_types"]).AI.agg(["mean", "size"]).reset_index()
    g["set"] = nm; v.append(g[g["size"] >= 30])
pd.concat(v).to_csv("output/natprod/ma_by_bondtypes.csv", index=False)
# number of bond types by size, both sets
pd.concat([d.groupby("Bond").n_bond_types.mean().reset_index().assign(set=nm) for nm, d in [("PubChem", p), ("COCONUT", c)]]) \
  .to_csv("output/natprod/bondtypes_by_size.csv", index=False)
# correlation of assembly index with bond types at a fixed number of bonds
pc_r = p.groupby("Bond").apply(lambda g: g.AI.corr(g.n_bond_types) if len(g) > 100 else np.nan, include_groups=False).loc[10:45]
num = {"n_pc_sample": len(p), "pc_sample_dropped_explicitH": int((pd.read_parquet("output/natprod/pubchem_vocab.parquet").bond_rdkit !=
       pd.read_parquet("output/natprod/pubchem_vocab.parquet").Bond).sum()),
       "nbt_pc": p.n_bond_types.mean(), "nbt_np": c.n_bond_types.mean(), "nelem_pc": p.n_elem.mean(), "nelem_np": c.n_elem.mean(),
       "cno_pc": p.only_CNO.mean(), "cno_np": c.only_CNO.mean(), "r_ai_nbt_median": pc_r.median(),
       "sample_vs_full_maxdiff": float(np.abs(p.groupby("Bond").AI.mean().loc[5:47].values - pcm[5:48]).max())}
pd.Series(num).to_csv("output/natprod/matching_numbers.csv", header=["value"]); print(pd.Series(num).round(3))
