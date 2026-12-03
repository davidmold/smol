#!/usr/bin/env python3
"""snaps.py OUT.png STEPS RUN [RUN ...] -> grid snapshots, one row per run, one column per step.

STEPS: comma-separated (e.g. 200000,1000000,2000000). Each cell is coloured by its species' role
over the 100k steps up to the frame, by viz/build.py's rule from copies.tsv(.gz): replicator
(copies and is copied, >= 3 times each) blue, parasite (is copied, copies nobody) red, copier
only orange, other grey; empty white. Bound molecules are drawn darker. Frames from grid.snap.
"""
import sys, os, gzip, struct, zlib, collections
from PIL import Image, ImageDraw

MINEV, WIN, SCALE = 3, 100_000, 2
COL = {1: (40, 90, 220), 2: (220, 40, 40), 3: (240, 150, 20), 4: (170, 170, 170)}


def lines(run, name):
    p = f"{run}/{name}"
    if os.path.exists(p + ".gz"):
        return gzip.open(p + ".gz", "rt", errors="replace")
    return open(p, errors="replace") if os.path.exists(p) else []


def roles(run, step):
    copier, copied = collections.Counter(), collections.Counter()
    for l in lines(run, "copies.tsv"):
        a = l.split("\t")
        if len(a) < 5 or not a[0].isdigit():
            continue
        st = int(a[0])
        if st > step:
            break
        if st <= step - WIN:
            continue
        act, pas, prod, n = int(a[1]), int(a[2]), int(a[3]), int(a[4])
        if prod == pas:
            copier[act] += n; copied[pas] += n
        elif prod == act:
            copier[act] += n; copied[act] += n
    sp = set(copier) | set(copied)
    return {i: 1 if copier[i] >= MINEV and copied[i] >= MINEV else 2 if copied[i] >= MINEV else 3 if copier[i] >= MINEV else 4 for i in sp}


def frames(run, want):
    out = {}
    with open(f"{run}/grid.snap", "rb") as f:
        while len(out) < len(want):
            h = f.read(16)
            if len(h) < 16:
                break
            st, gx, gy, n = struct.unpack("<4I", h)
            z = f.read(n)
            if st in want:
                out[st] = (gx, gy, struct.unpack("<%dI" % (gx * gy), zlib.decompress(z)))
    return out


def main():
    out, steps, runs = sys.argv[1], [int(s) for s in sys.argv[2].split(",")], sys.argv[3:]
    tiles = []
    for run in runs:
        fr = frames(run, set(steps))
        row = []
        for st in steps:
            if st not in fr:
                row.append(None); continue
            gx, gy, ids = fr[st]
            ro = roles(run, st)
            img = Image.new("RGB", (gx, gy), (255, 255, 255))
            px = img.load()
            for i, v in enumerate(ids):
                if v:
                    c = COL[ro.get(v & 0x7FFFFFFF, 4)]
                    if v & 0x80000000:
                        c = tuple(int(x * 0.7) for x in c)
                    px[i % gx, i // gx] = c
            row.append(img.resize((gx * SCALE, gy * SCALE), Image.NEAREST))
        tiles.append(row)
    w = max(t.width for r in tiles for t in r if t)
    h = max(t.height for r in tiles for t in r if t)
    pad, top, left = 6, 18, 150
    sheet = Image.new("RGB", (left + len(steps) * (w + pad), top + len(runs) * (h + pad)), (255, 255, 255))
    d = ImageDraw.Draw(sheet)
    for j, st in enumerate(steps):
        d.text((left + j * (w + pad), 2), f"{st // 1000}k", fill=(0, 0, 0))
    for i, (run, row) in enumerate(zip(runs, tiles)):
        d.text((2, top + i * (h + pad) + h // 2), "/".join(run.rstrip("/").split("/")[-2:]), fill=(0, 0, 0))
        for j, t in enumerate(row):
            x, y = left + j * (w + pad), top + i * (h + pad)
            if t:
                sheet.paste(t, (x, y))
            else:
                d.text((x + 10, y + h // 2), "extinct", fill=(0, 0, 0))
    sheet.save(out)


if __name__ == "__main__":
    main()
