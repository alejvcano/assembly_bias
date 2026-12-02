"""Tabulate PubChem molecules by bond count x molecular assembly index
(Rutter et al. 2026, Data/Dataset/all_pubchem_60.pkl, 23 GB).

The file is a pickled pandas DataFrame too large to load in memory. Its three
numeric blocks are stored as raw byte arrays, so we memory-map them at the byte
offsets found by walking the pickle opcodes (no unpickling, no code execution):
  bool  (4, n) at 202:        valid, assembly_index_exact, flag, deuterium_tritium
  float (6, n) at 396519168:  bondNoH, Bertz_no_h, Bottcher_no_h,
                              assembly_index_ea, assembly_index_bfa, assembly_index
  int64 (3, n) at 5154744586: H_Bond, bond_number, Bond
with n = 99,129,693. Column names and block placements were read from the pickle.
Output: 80 x 80 count matrix (rows = Bond, columns = assembly_index).
Run from the project root."""
import numpy as np
n = 99129693; P = "data/rutter2026/Data/Dataset/all_pubchem_60.pkl"
B = np.memmap(P, dtype=np.bool_, mode="r", offset=202, shape=(4, n))
F = np.memmap(P, dtype="<f8", mode="r", offset=396519168, shape=(6, n))
I = np.memmap(P, dtype="<i8", mode="r", offset=5154744586, shape=(3, n))
H = np.zeros((80, 80), dtype=np.int64); Hx = np.zeros((80, 80), dtype=np.int64)
for s in range(0, n, 5_000_000):
    e = min(n, s + 5_000_000)
    bond = np.asarray(I[2, s:e]); ai = np.asarray(F[5, s:e]); ex = np.asarray(B[1, s:e])
    ok = np.isfinite(ai); b = bond[ok]; a = ai[ok].astype(np.int64)
    np.add.at(H, (b, a), 1); np.add.at(Hx, (b[ex[ok]], a[ex[ok]]), 1)
np.savetxt("output/natprod/pubchem_bond_ai_hist.csv", H, fmt="%d", delimiter=",")
np.savetxt("output/natprod/pubchem_bond_ai_hist_exact.csv", Hx, fmt="%d", delimiter=",")
print(H.sum(), Hx.sum())
