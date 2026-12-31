#!/usr/bin/env python3
"""ZPA Step 11, item 2 (Susan Stepney, 31 Dec 2026): the 668 property signatures of all orig 2222 reactions (ZPA Step 9)
and the full signatures each captures, as a tab-separated file in the ZymePlan text form of the Book (A_1+A_2^1, ⊥),
schemas separated by " ; ", the two initiations of a joined class by " | ".
Columns: property_no, property_products, property_signature, full_no, full_products, families (ZPA5, products),
zpa5_signatures (count), schemas (number), full_signature.
Writes zpa11/property_signatures.tsv.gz (every schema) and zpa11/property_signatures_short.tsv (full signatures over
12 schemas cut to the first 6 and last 2).  Usage: zpa11_sigfile.py   (ends with "done")"""
import gzip, json, os

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "data", "zpa9_signatures.json")))
os.makedirs(os.path.join(HERE, "zpa11"), exist_ok=True)
head = ["property_no", "property_products", "property_signature", "full_no", "full_products", "families",
        "zpa5_signatures", "schemas", "full_signature"]


def fam(f):
    return "; ".join(f"{k} {v}" for k, v in sorted(f.items(), key=lambda x: -x[1]))


with gzip.open(os.path.join(HERE, "zpa11", "property_signatures.tsv.gz"), "wt") as full, \
        open(os.path.join(HERE, "zpa11", "property_signatures_short.tsv"), "w") as short:
    full.write("\t".join(head) + "\n")
    short.write("\t".join(head) + "\n")
    for i, p in enumerate(d["props"], 1):
        prop = " | ".join(" ; ".join(rows[:1] + rows[-1:]) for rows, _ in
                          (f for f in p["fulls"][0]["zp"]))       # first and last schema of each part
        for j, f in enumerate(p["fulls"], 1):
            parts = [rows for rows, _ in f["zp"]]
            n = sum(len(r) for r in parts)
            sig = " | ".join(" ; ".join(r) for r in parts)
            cut = " | ".join(" ; ".join(r if len(r) <= 12 else r[:6] + [f"… {len(r) - 8} more schemas …"] + r[-2:])
                             for r in parts)
            row = [str(i), str(p["n"]), prop, str(j), str(f["n"]), fam(f["fams"]), str(len(f["sigs"])), str(n)]
            full.write("\t".join(row + [sig]) + "\n")
            short.write("\t".join(row + [cut]) + "\n")
print("done")
