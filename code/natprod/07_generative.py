"""Random molecules that differ only in which bonds can form (Figure 4).

Each chemistry is the frequency of bond types (pair of elements and bond order, in
Kekule form) among natural products or PubChem molecules. Each new bond draws its
type from the chemistry and is placed at random wherever valences allow. The two
molecules of a pair have the same size and number of rings, drawn from real
molecules of that size. Assembly indices are computed with assembly-theory.
Usage: python3 -I code/natprod/07_generative.py [molecules per size]
"""
import random, sys, time, signal
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
import assembly_theory as at
RDLogger.DisableLog("rdApp.*")

MAXV = {"C": 4, "N": 3, "O": 2, "S": 6, "P": 5, "F": 1, "Cl": 1, "Br": 1, "I": 1,
        "B": 3, "Si": 4, "Se": 2}
BT = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
SIZES = [10, 15, 20, 25, 30, 35, 40]
N_PER = 250          # random molecules per size and chemistry
SEED = 20261129

def clean(d):
    return d[(d.bond_rdkit == d.Bond) & (d.AI >= 0) & d.AI_exact.astype(bool) & (d.Bond >= 5)]

def kekule_bonds(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return None
    Chem.Kekulize(m, clearAromaticFlags=True)
    out = Counter()
    for b in m.GetBonds():
        e = tuple(sorted((b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol())))
        out[(e[0], e[1], int(b.GetBondTypeAsDouble()))] += 1
    return out, m.GetNumBonds() - m.GetNumAtoms() + 1

def vocabularies():
    sets = {"COCONUT": clean(pd.read_parquet("output/natprod/coconut_vocab.parquet")),
            "PubChem": clean(pd.read_parquet("output/natprod/pubchem_vocab.parquet"))}
    voc, rings = {}, []
    for nm, d in sets.items():
        d = d[d.Bond.between(5, 47)].sample(n=min(len(d), 150_000), random_state=1)
        c = Counter()
        for smi, nb in zip(d.smiles, d.Bond):
            r = kekule_bonds(smi)
            if r is None: continue
            c.update(r[0]); rings.append((nb, r[1]))
        c = {k: v for k, v in c.items() if k[0] in MAXV and k[1] in MAXV
             and k[2] <= min(MAXV[k[0]], MAXV[k[1]])}
        tot = sum(c.values())
        voc[nm] = {k: v / tot for k, v in c.items()}
    return voc, pd.DataFrame(rings, columns=["Bond", "rings"])

def grow(nb, nring, vocab, rng):
    """Grow a random connected molecule with nb bonds, nring of them closing rings."""
    types = list(vocab); w = np.array([vocab[t] for t in types])
    draw = lambda: types[rng.choice(len(types), p=w)]
    for _attempt in range(50):
        X, Y, k = draw()
        el = [X, Y]; free = [MAXV[X] - k, MAXV[Y] - k]; adj = {0: {1}, 1: {0}}
        bonds = [(0, 1, k)]; ok = True
        for _ in range(nb - nring - 1):                       # bonds outside rings
            for _try in range(300):
                X, Y, k = draw()
                if rng.random() < 0.5: X, Y = Y, X
                if MAXV[Y] < k: continue
                cand = [i for i in range(len(el)) if el[i] == X and free[i] >= k]
                if not cand: continue
                i = cand[rng.integers(len(cand))]
                el.append(Y); free.append(MAXV[Y] - k); free[i] -= k
                j = len(el) - 1; adj[j] = {i}; adj[i].add(j); bonds.append((i, j, k)); break
            else:
                ok = False; break
        if not ok: continue
        for _ in range(nring):                                # ring closures (5- or 6-rings)
            for _try in range(300):
                X, Y, k = draw()
                A = [i for i in range(len(el)) if el[i] == X and free[i] >= k]
                B = set(i for i in range(len(el)) if el[i] == Y and free[i] >= k)
                if not A or not B: continue
                rng.shuffle(A); done = False
                for i in A[:20]:
                    dist = {i: 0}; frontier = [i]
                    while frontier:                            # BFS up to depth 5
                        nxt = []
                        for u in frontier:
                            for v in adj[u]:
                                if v not in dist:
                                    dist[v] = dist[u] + 1
                                    if dist[v] < 5: nxt.append(v)
                        frontier = nxt
                    cj = [j for j in B if dist.get(j) in (4, 5)]
                    if cj:
                        j = cj[rng.integers(len(cj))]
                        free[i] -= k; free[j] -= k; adj[i].add(j); adj[j].add(i)
                        bonds.append((i, j, k)); done = True; break
                if done: break
            else:
                ok = False; break
        if not ok: continue
        m = Chem.RWMol()
        for e in el: m.AddAtom(Chem.Atom(e))
        for i, j, k in bonds: m.AddBond(i, j, BT[k])
        try:
            Chem.SanitizeMol(m)
        except Exception:
            continue
        return m.GetMol()
    return None

class _Timeout(Exception): pass
def _alarm(*a): raise _Timeout()

def work(args):
    chem, nb, idx, nring, vocab = args
    rng = np.random.default_rng([SEED, nb, idx, 0 if chem == "COCONUT" else 1])
    m = grow(nb, nring, vocab, rng)
    if m is None: return (chem, nb, idx, nring, None, None, None, "grow_failed")
    smi = Chem.MolToSmiles(m)
    nbt = len({(tuple(sorted((b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()))),
                b.GetBondTypeAsDouble()) for b in m.GetBonds()})
    signal.signal(signal.SIGALRM, _alarm); signal.alarm(120)
    try:
        a = at.index(Chem.MolToMolBlock(m)); status = "ok"
    except _Timeout:
        a = None; status = "timeout"
    finally:
        signal.alarm(0)
    return (chem, nb, idx, nring, smi, nbt, a, status)

if __name__ == "__main__":
    if len(sys.argv) > 1: N_PER = int(sys.argv[1])
    voc, rings = vocabularies()
    pd.DataFrame([(nm, *k, p) for nm, v in voc.items() for k, p in v.items()],
                 columns=["chemistry", "el1", "el2", "order", "freq"]).to_csv(
                     "output/natprod/generative_vocab.csv", index=False)
    rng = np.random.default_rng(SEED)
    tasks = []
    for nb in SIZES:
        pool = rings.loc[rings.Bond == nb, "rings"].clip(lower=0).to_numpy()
        for idx in range(N_PER):
            r = int(rng.choice(pool))
            for chem in ("COCONUT", "PubChem"):              # same ring count for both chemistries
                tasks.append((chem, nb, idx, r, voc[chem]))
    t0 = time.time()
    with ProcessPoolExecutor(2) as ex:
        res = list(ex.map(work, tasks, chunksize=10))
    out = pd.DataFrame(res, columns=["chemistry", "Bond", "idx", "rings", "smiles", "n_bond_types", "MA", "status"])
    out.to_csv("output/natprod/generative_molecules.csv", index=False)
    print(out.status.value_counts().to_dict(), round(time.time() - t0), "s")
    print(out.groupby(["Bond", "chemistry"]).MA.mean().unstack().round(2))
