"""Attach Bond, assembly_index and assembly_index_exact to the sampled SMILES by row index."""
import numpy as np, csv
n = 99129693; P = "data/rutter2026/Data/Dataset/all_pubchem_60.pkl"
B = np.memmap(P, dtype=np.bool_, mode="r", offset=202, shape=(4, n))
F = np.memmap(P, dtype="<f8", mode="r", offset=396519168, shape=(6, n))
I = np.memmap(P, dtype="<i8", mode="r", offset=5154744586, shape=(3, n))
rows = [l.rstrip("\n").split("\t") for l in open("output/natprod/pubchem_smiles_sample.tsv")]
idx = np.array([int(r[0]) for r in rows])
bond = I[2, idx]; ai = F[5, idx]; ex = B[1, idx]
with open("output/natprod/pubchem_sample.tsv", "w") as o:
    w = csv.writer(o, delimiter="\t"); w.writerow(["row", "smiles", "Bond", "AI", "AI_exact"])
    for r, b, a, e in zip(rows, bond, ai, ex): w.writerow([r[0], r[1], int(b), a, bool(e)])
print(len(rows))
