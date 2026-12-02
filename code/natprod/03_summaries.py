"""Summary tables for Figure S4 and the SI text."""
import pandas as pd, numpy as np
H = np.loadtxt("output/natprod/pubchem_bond_ai_hist.csv", delimiter=",", dtype=np.int64)
ar = np.arange(H.shape[1]); n = H.sum(1)
pcm = np.where(n > 0, (H * ar).sum(1) / np.maximum(n, 1), np.nan)
def q(row, p):
    cs = np.cumsum(row); return np.searchsorted(cs, p * cs[-1]) if cs[-1] else np.nan
pc = pd.DataFrame({"bond": np.arange(H.shape[0]), "n": n, "mean": pcm,
                   "q25": [q(r, .25) for r in H], "q50": [q(r, .5) for r in H], "q75": [q(r, .75) for r in H],
                   "at_bound": [H[b, b - 1] / n[b] if b >= 1 and n[b] else np.nan for b in range(H.shape[0])]})
pc = pc[pc.n > 0]; pc["set"] = "PubChem"
d = pd.read_parquet("output/natprod/coconut_features.parquet")
d = d[(d.AI >= 0) & d.AI_exact & (d.Bond >= 5)].copy()
d["deficit"] = pcm[d.Bond] - d.AI
d["no_repeat"] = (d.n_sugar == 0) & (d.n_aa < 2) & (d.n_rep_rs == 0) & (d.n_rep_brics == 0) & (d.chain_ch2 <= 2)
cc = d.groupby("Bond").AI.agg(n="size", mean="mean", q25=lambda x: x.quantile(.25),
                               q50="median", q75=lambda x: x.quantile(.75)).reset_index().rename(columns={"Bond": "bond"})
cc["at_bound"] = d.assign(b=d.AI == d.Bond - 1).groupby("Bond").b.mean().values
cc["set"] = "COCONUT"
pd.concat([pc, cc]).to_csv("output/natprod/ma_by_bond.csv", index=False)
rows = []
for k, lab in [("n_sugar", "Sugar rings"), ("n_rep_rs", "Repeated ring systems"), ("n_rep_brics", "Repeated BRICS fragments")]:
    g = d.groupby(d[k].clip(upper=4)).deficit.agg(["mean", "sem", "size"]).reset_index().rename(columns={k: "count"})
    g["feature"] = lab; rows.append(g)
pd.concat(rows).to_csv("output/natprod/deficit_by_units.csv", index=False)
d["size_bin"] = pd.cut(d.Bond, [4, 15, 25, 35, 47], labels=["5-15", "16-25", "26-35", "36-47"])
d.groupby(["size_bin", "no_repeat"], observed=True).deficit.agg(["mean", "sem", "size"]).reset_index() \
 .to_csv("output/natprod/deficit_by_size_repeat.csv", index=False)
s = {"n_coconut": len(d), "n_pubchem": int(n.sum()), "mean_deficit": d.deficit.mean(),
     "frac_no_repeat": d.no_repeat.mean(), "deficit_no_repeat": d[d.no_repeat].deficit.mean(),
     "deficit_repeat": d[~d.no_repeat].deficit.mean(),
     "max_bound_pubchem": int(max(b for b in range(1, H.shape[0]) if H[b, b - 1] > 0)),
     "max_bound_coconut": int(d.loc[d.AI == d.Bond - 1, "Bond"].max())}
pd.Series(s).to_csv("output/natprod/natprod_numbers.csv", header=["value"]); print(pd.Series(s).round(3))
