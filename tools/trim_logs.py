#!/usr/bin/env python3
"""Trim a run's logs back to a checkpoint step, before resuming from it (e.g. after a crash).

    trim_logs.py RUN_DIR STEP [--dry]

With GZIPLOGS each log is one gzip member per checkpoint interval, so the data written
after checkpoint STEP sits in the trailing member(s). For popdy001.dat.gz, species.tsv.gz,
copies.tsv.gz, lives.tsv.gz, vesmembers.tsv.gz (VESICLES: one member per checkpoint) and
divlog.tsv.gz (V_DIVLOG: one member per drain; a drain ends at every checkpoint) this keeps the leading members whose rows are all at or
before STEP and drops the rest (including a final member cut off by a crash), so a run
resumed from checkpoint_STEP does not log the same steps twice. The file is truncated in
place; the dropped tail is saved as *.trimmed_tail. A member that straddles STEP is reported and kept whole.

Step column: species.tsv col 2 (born), others col 1 (popdy is comma-separated). Rows within a
log are in step order, so only each member's first and last rows are read.

Plain (uncompressed) logs are trimmed by row: popdy001.dat, species.tsv, copies.tsv and lives.tsv
when GZIPLOGS is off, and always energy.tsv and energy_sp.tsv (CELL_ENERGY runs) and vesicles.tsv
(VESICLES runs): the header and
every complete row at or before STEP are kept. grid.snap is trimmed by frame (16-byte header:
step, gx, gy, length, then the zlib data): frames at or before STEP are kept, and a frame cut off
by a crash is dropped. Rows and frames dropped are saved as *.trimmed_tail, as for the gzip logs.
Old checkpoints after STEP are left alone (a resumed run overwrites them in time), and stdout is
not touched: send the resumed run's stdout to a new file.
"""
import os, re, struct, sys, zlib

def members(path):
    """Stream the file: [(start, end, first_line, last_line, complete)] per gzip member."""
    out = []
    f = open(path, "rb")
    pos = 0          # file offset of the start of `buf`
    start = 0        # file offset of the current member
    d = zlib.decompressobj(16 + zlib.MAX_WBITS)
    first, tail = None, b""
    buf = f.read(1 << 24)
    while buf:
        try:
            data = d.decompress(buf)
        except zlib.error:
            break
        if data:
            if first is None:
                first = data.split(b"\n", 1)[0]
            tail = (tail + data)[-4096:]
        if d.eof:
            end = pos + len(buf) - len(d.unused_data)
            out.append((start, end, first, tail.rstrip(b"\n").rsplit(b"\n", 1)[-1], True))
            start, pos, buf = end, end, d.unused_data
            d = zlib.decompressobj(16 + zlib.MAX_WBITS)
            first, tail = None, b""
            if not buf:
                pos = end
                buf = f.read(1 << 24)
            continue
        pos += len(buf)
        buf = f.read(1 << 24)
    if first is not None or tail:
        out.append((start, os.path.getsize(path), first or b"", tail.rstrip(b"\n").rsplit(b"\n", 1)[-1], False))
    return out

def step_of(line, col):
    if not line:
        return None
    p = re.split(r"[\t, ]+", line.decode(errors="replace").strip())
    try:
        return int(float(p[col]))
    except (IndexError, ValueError):
        return None

def main():
    run, step = sys.argv[1], int(sys.argv[2])
    dry = "--dry" in sys.argv
    for f, col in [("popdy001.dat.gz", 0), ("species.tsv.gz", 1), ("copies.tsv.gz", 0), ("lives.tsv.gz", 0),
                   ("vesmembers.tsv.gz", 0), ("divlog.tsv.gz", 0)]:
        path = os.path.join(run, f)
        if not os.path.exists(path):
            continue
        ms = members(path)
        size = os.path.getsize(path)
        keep = 0
        for i, (a0, b0, first, last, ok) in enumerate(ms):
            lo, hi = step_of(first, col), step_of(last, col)
            if ok and lo is None and hi is None:  # an empty member (nothing logged in that interval)
                keep = b0
                continue
            if ok and hi is not None and hi <= step:
                keep = b0
                continue
            if ok and lo is not None and lo <= step:
                print(f"{f}: member {i} straddles {step} (rows {lo}..{hi}); kept whole")
                keep = b0
                continue
            break
        print(f"{f}: {len(ms)} members, {size} bytes -> keep {keep} bytes")
        if not dry and keep < size:
            with open(path, "rb") as i_, open(path + ".trimmed_tail", "wb") as o:
                i_.seek(keep)
                o.write(i_.read())
            os.truncate(path, keep)

def trim_plain(run, step, dry):
    """Row-based trim of uncompressed logs (header and rows at or before STEP kept)."""
    for f, col in [("popdy001.dat", 0), ("species.tsv", 1), ("copies.tsv", 0), ("lives.tsv", 0),
                   ("energy.tsv", 0), ("energy_sp.tsv", 0), ("vesicles.tsv", 0)]:
        path = os.path.join(run, f)
        if not os.path.exists(path):
            continue
        keep = 0; pos = 0
        with open(path, "rb") as fh:
            for line in fh:
                end = pos + len(line)
                if not line.endswith(b"\n"):
                    break                          # a row cut off by a crash
                st = step_of(line, col)
                if st is not None and st > step:
                    break
                keep = end; pos = end
        size = os.path.getsize(path)
        print(f"{f}: {size} bytes -> keep {keep} bytes")
        if not dry and keep < size:
            with open(path, "rb") as i_, open(path + ".trimmed_tail", "wb") as o:
                i_.seek(keep); o.write(i_.read())
            os.truncate(path, keep)

def trim_snap(run, step, dry):
    """Frame-based trim of grid.snap."""
    path = os.path.join(run, "grid.snap")
    if not os.path.exists(path):
        return
    size = os.path.getsize(path); keep = 0; n = 0
    with open(path, "rb") as fh:
        while True:
            h = fh.read(16)
            if len(h) < 16:
                break
            st, gx, gy, ln = struct.unpack("<4I", h)
            if st > step or keep + 16 + ln > size:
                break
            fh.seek(ln, 1); keep += 16 + ln; n += 1
    print(f"grid.snap: {size} bytes -> keep {keep} bytes ({n} frames)")
    if not dry and keep < size:
        with open(path, "rb") as i_, open(path + ".trimmed_tail", "wb") as o:
            i_.seek(keep); o.write(i_.read())
        os.truncate(path, keep)

main()
_run, _step = sys.argv[1], int(sys.argv[2])
trim_plain(_run, _step, "--dry" in sys.argv)
trim_snap(_run, _step, "--dry" in sys.argv)
