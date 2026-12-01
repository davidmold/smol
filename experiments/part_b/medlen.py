import glob, gzip, re, statistics as st, sys
for w in sorted(glob.glob(sys.argv[1] + "/s*")):
    out = []
    for ck in sorted(glob.glob(w + "/checkpoint_*.txt.gz"), key=lambda f: int(re.findall(r"_(\d+)\.", f)[0])):
        L = gzip.open(ck, "rt").read().split("\n"); i = next(k for k, l in enumerate(L) if l.startswith("MOLS "))
        n = int(L[i].split()[1]); lens = [len(m.split()[4].split(".")[0]) for m in L[i + 1:i + 1 + n]]
        out.append(f"{int(re.findall(r'_(\d+)\.', ck)[0]) // 1000}k: n={n} medlen={st.median(lens) if lens else 0}")
    print(w.split("/")[-1], " | ".join(out))
