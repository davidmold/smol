#!/usr/bin/env python3
"""Per-instruction trace of a molecule reacting with a copy of itself (smol-react --steptrace,
--self, POINTERS 2222, mutation off), or with a given partner (--hub, the NAME-partner reaction),
and where each product symbol was read from.

    trace.py SMOL_REACT NAME SEQ [SEED [PARTNER_SEQ]]

steptrace T lines: step, opcode under I, then side/position of I, R, W, F (side 1 = the active's
own strand, 0 = the passive), and both strand lengths, before the step executes. A '=' copies the
symbol under R when R is inside its strand; the k-th such '=' since the last product is product
position k. Prints: R strand changes (step, the instruction that ran, I position), the copy
writes mapped to the product through W's positions and the cut ('%' at F), the product and whether
it equals the molecule.
"""
import os, subprocess, sys, tempfile

react, name, seq = sys.argv[1:4]; seed = sys.argv[4] if len(sys.argv) > 4 else "1"
pseq = sys.argv[5] if len(sys.argv) > 5 else None
SIDE = {"1": "act", "0": "pas"}
with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
    f.write(f"R {name} {seq}\n" + (f"R partner {pseq}\n" if pseq else "")); path = f.name
out = subprocess.run([react, path, "1001", "--hub" if pseq else "--self", "--steptrace", "--seed", seed, "--pointers", "2222"],
                     capture_output=True, text=True, check=True).stdout.splitlines()
os.unlink(path)
want = f"PAIR {name} {'partner' if pseq else name} "
T = []; prods = []; end = ""; on = False
for l in out:
    p = l.split()
    if p[0] == "PAIR":
        on = l.startswith(want)
        if on:
            pair = l
        continue
    if not on:
        continue
    if p[0] == "T":
        T.append(dict(step=int(p[1]), op=p[2], I=(p[3], int(p[4])), R=(p[5], int(p[6])), W=(p[7], int(p[8])),
                      F=(p[9], int(p[10])), len={"1": int(p[11]), "0": int(p[12])}))
    elif p[0] == "PROD":
        prods.append((len(T), p[2] if len(p) > 2 else ""))
    elif p[0] == "END":
        end = l
print(f"== {name} {seq} (len {len(seq)}) with {'partner ' + pseq if pseq else 'itself'}, seed {seed}: {len(T)} steps; "
      f"{end.split(' act=')[0]}; [{pair}]")
print("   R strand changes (before step -> after):")
for a, b in zip(T, T[1:]):
    if a["R"][0] != b["R"][0]:
        print(f"     step {a['step']:>4}: '{a['op']}' at I {SIDE[a['I'][0]]}:{a['I'][1]}  R {SIDE[a['R'][0]]}:{a['R'][1]} -> {SIDE[b['R'][0]]}:{b['R'][1]}")
for a, b in zip(T, T[1:]):
    if a["I"][0] != b["I"][0]:
        print(f"     (I changes strand at step {a['step']}: '{a['op']}' I {SIDE[a['I'][0]]}:{a['I'][1]} -> {SIDE[b['I'][0]]}:{b['I'][1]})")
# map product positions through the writes: a counted '=' writes R's symbol at W's position
# (overwriting inside the strand, appending at its end); '%' cuts F's strand from F to its end
last = 0; write = {}
for k, (at, prod) in enumerate(prods):
    seg = T[last:at]; last = at
    eqs = [t for t in seg if t["op"] == "=" and t["R"][1] < t["len"][t["R"][0]]]
    over = sum(1 for t in eqs if t["W"][1] < t["len"][t["W"][0]])
    for t in eqs:
        write[(t["W"][0], t["W"][1])] = (SIDE[t["R"][0]], t["R"][1])
    cut = [t for t in seg if t["op"] == "%"][-1]
    cs, cf = cut["F"][0], cut["F"][1]
    src = [write.get((cs, cf + j), (f"{SIDE[cs]} (not written this reaction)", cf + j)) for j in range(len(prod))]
    print(f"   product {k + 1}: {prod} (len {len(prod)}) {'= ' + name + ' (exact copy)' if prod == seq else ('= the partner (exact copy)' if prod == pseq else '!= either reactant')}; "
          f"{len(eqs)} counted '=' ({over} overwrite inside a strand, {len(eqs) - over} append; I {', '.join(sorted({SIDE[t['I'][0]] for t in eqs})) or '-'}; "
          f"W {', '.join(sorted({SIDE[t['W'][0]] for t in eqs})) or '-'}); cut on the {SIDE[cs]} strand at {cf}")
    runs = []
    for j, (s_, r) in enumerate(src):
        if runs and runs[-1][0] == s_ and r == runs[-1][3] + 1:
            runs[-1][2] = j; runs[-1][3] = r
        else:
            runs.append([s_, j, j, r, r])
    for s_, j0, j1, r1, r0 in runs:
        print(f"     product pos {j0}-{j1} ({prod[j0:j1 + 1]}) read from the {s_} strand, pos {r0}-{r1}")
    write = {key: v for key, v in write.items() if not (key[0] == cs and key[1] >= cf)}
