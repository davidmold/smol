#!/usr/bin/env python3
"""Live dashboard for smol runs.  python3 server.py [--runs ~/smol/runs] [--port 8095] [--host 0.0.0.0]

  /                 dashboard: every condition and run, refreshed every 30 s
  /api/runs         JSON: status and population series per run (from log.txt)
  /api/analysis     JSON: condition folders with no runs at the top level (analysis trees)
  /viewer?run=C/S   the grid viewer for one run, built on demand and cached
  /live?run=C/S     live view of a running run (needs LIVEEVERY in its config)

Read-only. Standard library only.
"""
import argparse, html, json, os, re, subprocess, sys, threading, time
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
from urllib.parse import urlparse, parse_qs

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("--runs", default=os.path.expanduser("~/smol/runs"))
ap.add_argument("--port", type=int, default=8095)
ap.add_argument("--host", default="0.0.0.0")
ap.add_argument("--viz", default=os.path.join(HERE, "..", "viz", "build.py"))
ap.add_argument("--cache", default=os.path.expanduser("~/smol/viewcache"))
A = ap.parse_args()
os.makedirs(A.cache, exist_ok=True)

STEP = re.compile(r"^Step (\d+) done, number of molecules is (\d+), nbound = (\d+), (\d+) steps/s(?: \| (.*))?")
EXT = re.compile(r"^EXTINCT at step (\d+)")
SWITCHES = ("DISPLACE", "DISPLACE_RATE", "DISPLACE_K", "BINDLEN", "TWOSIDED", "COMPAT_PARTNER",
            "COMPAT_DECAY", "DECAY_INDEPENDENT", "ENCOUNTER_TURN", "DECAY", "MUTATE", "NSTEPS")
_cache = {}
_lock = threading.Lock()


def parse_run(path):
    log = os.path.join(path, "log.txt")
    if not os.path.exists(log) and os.path.exists(os.path.join(path, "nohup.out")):
        log = os.path.join(path, "nohup.out")   # the big runs were started with nohup
    if not os.path.exists(log):
        return {"status": "pending", "series": [], "step": 0, "n": 0, "bound": 0}
    st = os.stat(log)
    key = (log, st.st_mtime, st.st_size)
    with _lock:
        if _cache.get(log, (None,))[0] == key:
            return _cache[log][1]
    series, last, ext, counters = [], None, None, {}
    with open(log, errors="replace") as f:
        for line in f:
            m = STEP.match(line)
            if m:
                s, n, b, rate = map(int, m.groups()[:4])
                series.append((s, n, b))
                last = (s, n, b, rate)
                if m.group(5):
                    p = m.group(5).split()
                    counters = {p[i]: int(p[i + 1]) for i in range(0, len(p) - 1, 2)}
            else:
                e = EXT.match(line)
                if e:
                    ext = int(e.group(1))
    conf = {}
    rc = os.path.join(path, "run.conf")
    if os.path.exists(rc):
        for line in open(rc):
            p = line.split()
            if len(p) >= 2 and p[0] in SWITCHES:
                conf[p[0]] = p[1]
    if "NSTEPS" not in conf:
        ck = ckpt_nsteps(path)
        if ck: conf["NSTEPS"] = str(ck)
    nsteps = int(float(conf.get("NSTEPS", 1000000)))
    age = time.time() - st.st_mtime
    if ext is not None:
        status = "extinct"
    elif age < 120:
        status = "running"
    elif last and last[0] >= nsteps or os.path.exists(os.path.join(path, "done")):
        status = "done"
    else:
        status = "stopped"
    # downsample to <= 250 points
    k = max(1, len(series) // 250)
    ds = series[::k]
    if series and ds[-1] != series[-1]:
        ds.append(series[-1])
    r = {"status": status, "step": ext if ext is not None else (last[0] if last else 0),
         "n": last[1] if last else 0, "bound": last[2] if last else 0, "rate": last[3] if last else 0,
         "series": ds, "counters": counters, "conf": conf, "nsteps": nsteps, "age": int(age)}
    with _lock:
        _cache[log] = (key, r)
    return r


_nsteps_cache = {}
def ckpt_nsteps(path):
    """NSTEPS of a run started by resuming a checkpoint (no run.conf): read from its earliest
    checkpoint's config block."""
    import glob, gzip
    cks = glob.glob(os.path.join(path, "checkpoint_*.txt.gz"))
    if not cks:
        return None
    ck = min(cks, key=lambda f: int(re.sub(r"\D", "", os.path.basename(f)) or 0))
    if ck in _nsteps_cache:
        return _nsteps_cache[ck]
    val = None
    try:
        with gzip.open(ck, "rt") as f:
            for i, line in enumerate(f):
                if line.startswith("MOLS") or i > 400:
                    break
                p = line.split()
                if len(p) >= 2 and p[0] == "NSTEPS":
                    val = int(float(p[1])); break
    except Exception:
        pass
    _nsteps_cache[ck] = val
    return val


def is_run(p):
    """A directory is a run if it has a log, a config or a checkpoint; analysis folders (job
    lists, results, nested experiment trees) are not."""
    try:
        names = os.listdir(p)
    except OSError:
        return False
    return "log.txt" in names or "nohup.out" in names or "run.conf" in names or any(n.startswith("checkpoint_") for n in names)


def descriptions():
    p = os.path.join(A.runs, "conditions.json")
    try:
        return json.load(open(p))
    except Exception:
        return {}


ANALYSIS = []   # condition folders holding no runs at this level (analysis trees), for the footer


def all_runs():
    out = []
    desc = descriptions()
    analysis = []
    for cond in sorted(os.listdir(A.runs)):
        cdir = os.path.join(A.runs, cond)
        if not os.path.isdir(cdir) or cond.startswith(("_", ".")):
            continue
        found = 0
        key = lambda s: int(re.sub(r"\D", "", s) or 0)
        # descend into cond/sub/run only for a handful of sub-conditions (e.g. disturb/base);
        # time-shift windows (ts_*) and per-site batches (dozens of folders) are analysis trees
        nsub = sum(1 for x in os.listdir(cdir) if os.path.isdir(os.path.join(cdir, x)))
        deep = not cond.startswith("ts_") and nsub <= 12
        for seed in sorted(os.listdir(cdir), key=key):
            p = os.path.join(cdir, seed)
            if not os.path.isdir(p) or seed.startswith(("_", ".")):
                continue
            if is_run(p):
                r = parse_run(p)
                r.update(cond=cond, seed=seed, desc=desc.get(cond, ""))
                out.append(r); found += 1
            elif not deep:
                continue
            else:   # one level deeper: cond/sub/run, listed as condition "cond/sub"
                try:
                    subs = sorted(os.listdir(p), key=key)
                except OSError:
                    continue
                for s2 in subs:
                    q = os.path.join(p, s2)
                    if os.path.isdir(q) and not s2.startswith(("_", ".")) and is_run(q):
                        r = parse_run(q)
                        c2 = f"{cond}/{seed}"
                        r.update(cond=c2, seed=s2, desc=desc.get(c2, desc.get(cond, "")))
                        out.append(r); found += 1
        if not found:
            analysis.append(cond)
    ANALYSIS[:] = analysis
    return out


def build_viewer(run):
    if ".." in run.split("/"):
        return None, "bad run"
    cond, seed = run.split("/", 1)
    rdir = os.path.join(A.runs, cond, seed)
    if not (os.path.isdir(rdir) and os.path.exists(os.path.join(rdir, "grid.snap"))):
        return None, "no such run, or it has no grid.snap yet"
    out = os.path.join(A.cache, f"{cond}__{seed.replace('/', '__')}.html")
    snap = os.path.join(rdir, "grid.snap")
    fresh = os.path.exists(out) and os.path.getmtime(out) >= os.path.getmtime(snap) - 600
    if not fresh:
        r = parse_run(rdir)
        every = max(500, (r["step"] // 400) // 500 * 500)
        p = subprocess.run([sys.executable, A.viz, rdir, out + ".tmp", str(every)], capture_output=True, text=True)
        if p.returncode != 0:
            return None, p.stderr[-2000:]
        os.replace(out + ".tmp", out)
    return out, None


_species = {}   # run dir -> [offset, {id: seq}]


def species_map(rdir):
    path = os.path.join(rdir, "species.tsv")
    ent = _species.setdefault(rdir, [0, {}])
    if not os.path.exists(path):
        return ent[1]
    with open(path, "rb") as f:
        f.seek(ent[0])
        data = f.read()
    cut = data.rfind(b"\n") + 1
    for line in data[:cut].decode(errors="replace").splitlines():
        p = line.split("\t")
        if p and p[0].isdigit():
            ent[1][int(p[0])] = p[-1]
    ent[0] += cut
    return ent[1]


def live_meta(rdir):
    meta = json.load(open(os.path.join(rdir, "live.json")))
    seqs = species_map(rdir)
    pairs, copies, copied = {}, {}, {}
    path = os.path.join(rdir, "copies.tsv")
    if os.path.exists(path):
        size = os.path.getsize(path)
        with open(path, "rb") as f:
            f.seek(max(0, size - 4_000_000))
            lines = f.read().decode(errors="replace").splitlines()[1:]
        rows = []
        for line in lines:
            p = line.split("\t")
            if len(p) >= 5 and p[0].isdigit():
                rows.append((int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4])))
        if rows:
            since = rows[-1][0] - 20000
            for st, a, b, prod, n in rows:
                if st < since or prod != b:
                    continue
                pairs[(a, b)] = pairs.get((a, b), 0) + n
                copies[a] = copies.get(a, 0) + n
                copied[b] = copied.get(b, 0) + n
    top = sorted(pairs.items(), key=lambda kv: -kv[1])[:15]
    meta["pairs"] = [{"count": n, "copier": seqs.get(a, f"#{a}"), "template": seqs.get(b, f"#{b}")} for (a, b), n in top]
    for s in meta["top"]:
        s["copies"], s["copied"] = copies.get(s["id"], 0), copied.get(s["id"], 0)
    meta["series"] = [(st, n) for st, n, b in parse_run(rdir)["series"]]
    return meta


class H(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def send(self, code, body, ctype="text/html; charset=utf-8"):
        b = body.encode() if isinstance(body, str) else body
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(b)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(b)

    def do_GET(self):
        u = urlparse(self.path)
        if u.path == "/":
            self.send(200, open(os.path.join(HERE, "dashboard.html"), "rb").read())
        elif u.path == "/api/runs":
            self.send(200, json.dumps(all_runs()), "application/json")
        elif u.path == "/api/analysis":
            if not ANALYSIS:
                all_runs()
            self.send(200, json.dumps(ANALYSIS), "application/json")
        elif u.path == "/viewer":
            run = parse_qs(u.query).get("run", [""])[0]
            if ".." in run or run.count("/") not in (1, 2):
                return self.send(400, "bad run")
            path, err = build_viewer(run)
            if err:
                return self.send(404, f"<pre>{html.escape(err)}</pre>")
            self.send(200, open(path, "rb").read())
        elif u.path in ("/live", "/api/live/grid", "/api/live/meta"):
            run = parse_qs(u.query).get("run", [""])[0]
            if ".." in run or run.count("/") not in (1, 2):
                return self.send(400, "bad run")
            rdir = os.path.join(A.runs, run)
            if u.path == "/live":
                return self.send(200, open(os.path.join(HERE, "live.html"), "rb").read())
            if not os.path.exists(os.path.join(rdir, "live.json")):
                return self.send(404, "no live output (set LIVEEVERY in the run's config)")
            if u.path == "/api/live/grid":
                return self.send(200, open(os.path.join(rdir, "live.grid"), "rb").read(), "application/octet-stream")
            self.send(200, json.dumps(live_meta(rdir)), "application/json")
        else:
            self.send(404, "not found")


print(f"serving {A.runs} on http://{A.host}:{A.port}/", flush=True)
ThreadingHTTPServer((A.host, A.port), H).serve_forever()
