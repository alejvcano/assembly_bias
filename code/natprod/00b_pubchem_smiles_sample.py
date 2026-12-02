"""Systematic sample of PubChem SMILES from all_pubchem_60.pkl without unpickling.

The object block of the pickled DataFrame is a numpy object array of shape (6, n)
stored in C order, so its first n elements are the 'smiles_x' column in row order.
We walk the pickle opcodes from the start of that block and keep every K-th SMILES
(row index i with i % K == 0). Resumable: state is saved after each time budget.
Only string, memo-reference and framing opcodes are expected inside the list; any
other opcode stops the run with an error. Run from the project root, repeatedly,
until it prints 'done'."""
import json, os, struct, sys, time
P = "data/rutter2026/Data/Dataset/all_pubchem_60.pkl"
N = 99129693; K = 99; START = 7533857218
STATE = "output/natprod/pubchem_sample_state.json"; OUT = "output/natprod/pubchem_smiles_sample.tsv"
budget = float(sys.argv[1]) if len(sys.argv) > 1 else 160
st = json.load(open(STATE)) if os.path.exists(STATE) else {"pos": START, "i": -1, "in_list": False, "missing": 0}
f = open(P, "rb"); f.seek(st["pos"]); out = open(OUT, "a")
CH = 1 << 26
buf = f.read(CH); base = st["pos"]; p = 0; i = st["i"]; in_list = st["in_list"]; t0 = time.time(); done = False
def need(k):
    global buf, p, base
    if p + k > len(buf):
        rest = buf[p:]; base += p; buf = rest + f.read(CH); p = 0
while True:
    need(16)
    if p >= len(buf): break
    c = buf[p]
    if not in_list:
        # advance to the first EMPTY_LIST (']') after the ndarray header; then items follow
        if c == 0x5d: in_list = True; p += 1; continue
        # generic skip for header opcodes we know
        import pickletools
        op = {o.code.encode('latin1')[0]: o for o in pickletools.opcodes}[c]
        p += 1
        if op.arg is None: continue
        if op.arg.n > 0: p += op.arg.n; continue
        if op.name in ("SHORT_BINUNICODE", "SHORT_BINBYTES", "SHORT_BINSTRING"): need(1); L = buf[p]; p += 1 + L; continue
        if op.name in ("BINUNICODE", "BINBYTES"): need(4); L = struct.unpack_from("<I", buf, p)[0]; p += 4 + L; continue
        raise SystemExit(f"unexpected header opcode {op.name} at {base+p}")
    if c == 0x94 or c == 0x28 or c == 0x65: p += 1; continue          # MEMOIZE, MARK, APPENDS
    if c == 0x95: p += 9; continue                                     # FRAME
    if c == 0x8c:                                                      # SHORT_BINUNICODE
        L = buf[p + 1]; need(2 + L); i += 1
        if i % K == 0 and i < N: out.write(f"{i}\t{buf[p+2:p+2+L].decode()}\n")
        p += 2 + L
    elif c == 0x58:                                                    # BINUNICODE
        L = struct.unpack_from("<I", buf, p + 1)[0]; need(5 + L); i += 1
        if i % K == 0 and i < N: out.write(f"{i}\t{buf[p+5:p+5+L].decode()}\n")
        p += 5 + L
    elif c == 0x68: p += 2; i += 1; st["missing"] += (i % K == 0)      # BINGET (duplicate string)
    elif c == 0x6a: p += 5; i += 1; st["missing"] += (i % K == 0)      # LONG_BINGET
    elif c == 0x4e: p += 1; i += 1; st["missing"] += (i % K == 0)      # NONE
    else: raise SystemExit(f"unexpected opcode {c:#x} at {base+p}, element {i}")
    if i >= N - 1: done = True; break
    if (i & 0xFFFF) == 0 and time.time() - t0 > budget: break
st.update(pos=base + p, i=i, in_list=in_list); json.dump(st, open(STATE, "w")); out.close()
print("done" if done else "partial", i + 1, "elements;", st["missing"], "sampled rows without a stored string")
