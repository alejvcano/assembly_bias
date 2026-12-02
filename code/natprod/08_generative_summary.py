"""Summary tables of the random molecules for Figure 4."""
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
THR = 15
g = pd.read_csv("output/natprod/generative_molecules.csv")
ok = g[g.status == "ok"].copy()
# pairs of random molecules with the same size and number of rings
w = ok.pivot_table(index=["Bond", "idx"], columns="chemistry", values="MA").dropna()
gen = ok.groupby(["Bond", "chemistry"]).agg(mean=("MA", "mean"), q25=("MA", lambda x: x.quantile(.25)),
        q50=("MA", "median"), q75=("MA", lambda x: x.quantile(.75)), frac_thr=("MA", lambda x: (x >= THR).mean()),
        n=("MA", "size"), nbt=("n_bond_types", "mean")).reset_index()
gen["source"] = "Random"
# real molecules
H = np.loadtxt("output/natprod/pubchem_bond_ai_hist.csv", delimiter=",", dtype=np.int64)
ar = np.arange(H.shape[1])
c = pd.read_parquet("output/natprod/coconut_vocab.parquet")
c = c[(c.bond_rdkit == c.Bond) & (c.AI >= 0) & c.AI_exact.astype(bool)]
rows = []
for b in range(5, 48):
    if H[b].sum(): rows.append(dict(Bond=b, chemistry="PubChem", mean=(H[b] * ar).sum() / H[b].sum(),
                                   frac_thr=H[b, THR:].sum() / H[b].sum(), n=H[b].sum()))
    cb = c[c.Bond == b].AI
    if len(cb): rows.append(dict(Bond=b, chemistry="COCONUT", mean=cb.mean(), frac_thr=(cb >= THR).mean(), n=len(cb)))
real = pd.DataFrame(rows); real["source"] = "Real"
pd.concat([gen, real]).to_csv("output/natprod/generative_summary.csv", index=False)
# gaps
gap_gen = (w["PubChem"] - w["COCONUT"]).groupby(level=0).mean()
rm = real.pivot(index="Bond", columns="chemistry", values="mean")
gap_real = (rm["PubChem"] - rm["COCONUT"]).loc[gap_gen.index]
def cross(df):  # size at which half the molecules reach the threshold
    df = df.sort_values("Bond"); x, y = df.Bond.to_numpy(), df.frac_thr.to_numpy()
    i = np.argmax(y >= 0.5); return np.nan if y[i] < 0.5 or i == 0 else x[i-1] + (0.5 - y[i-1]) * (x[i] - x[i-1]) / (y[i] - y[i-1])
num = {"gen_n_ok": len(ok), "gen_n_total": len(g), "gen_n_pairs": len(w),
       "gen_gap_mean": (w["PubChem"] - w["COCONUT"]).mean(),
       "gen_gap_p": wilcoxon(w["PubChem"], w["COCONUT"]).pvalue,
       "gen_gap_40": gap_gen.loc[40], "real_gap_40": gap_real.loc[40],
       "gen_gap_25": gap_gen.loc[25], "real_gap_25": gap_real.loc[25],
       "gen_gap_lo": gap_gen.loc[gap_gen.index >= 15].min(), "gen_gap_hi": gap_gen.loc[gap_gen.index >= 15].max(),
       "real_gap_lo": gap_real.loc[gap_real.index >= 15].min(), "real_gap_hi": gap_real.loc[gap_real.index >= 15].max(),
       "gen_cross_np": cross(gen[gen.chemistry == "COCONUT"]), "gen_cross_pc": cross(gen[gen.chemistry == "PubChem"]),
       "real_cross_np": cross(real[real.chemistry == "COCONUT"]), "real_cross_pc": cross(real[real.chemistry == "PubChem"]),
       "gen_nbt_np": ok[ok.chemistry == "COCONUT"].n_bond_types.mean(), "gen_nbt_pc": ok[ok.chemistry == "PubChem"].n_bond_types.mean()}
for b in (25, 30):
    for ch in ("COCONUT", "PubChem"):
        num[f"gen_frac_{b}_{ch}"] = gen[(gen.Bond == b) & (gen.chemistry == ch)].frac_thr.iloc[0]
pd.Series(num).to_csv("output/natprod/generative_numbers.csv", header=["value"])
print(pd.DataFrame({"gen": gap_gen, "real": gap_real}).round(2)); print(pd.Series(num).round(3))
