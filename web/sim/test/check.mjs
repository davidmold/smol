// Check the wasm world against a native `smol run`: every grid.snap frame must match the wasm
// frame at the same step. Usage: node check.mjs smol_websim.wasm RUNDIR (RUNDIR has run.conf
// and the native run's grid.snap; SNAPEVERY in run.conf sets the frame interval).
import fs from "fs"; import zlib from "zlib";
const [wasmPath, dir] = process.argv.slice(2);
const { instance } = await WebAssembly.instantiate(fs.readFileSync(wasmPath), {});
const w = instance.exports;
const readReply = q => { const n = new DataView(w.memory.buffer).getUint32(q, true);
  const s = new TextDecoder().decode(new Uint8Array(w.memory.buffer, q + 4, n)); w.ws_free(q, n + 4); return JSON.parse(s); };
const conf = new TextEncoder().encode(fs.readFileSync(dir + "/run.conf", "utf8"));
const p = w.ws_alloc(conf.length); new Uint8Array(w.memory.buffer, p, conf.length).set(conf);
const r = readReply(w.ws_new(p, conf.length)); w.ws_free(p, conf.length);
if (!r.ok) { console.log("error", r.error); process.exit(1); }
const snap = fs.readFileSync(dir + "/grid.snap"); let o = 0, frames = 0, bad = 0, step = 0;
const t0 = Date.now();
while (o < snap.length) {
  const [fs_, gx, gy, len] = [0, 4, 8, 12].map(k => snap.readUInt32LE(o + k)); o += 16;
  const raw = zlib.inflateSync(snap.subarray(o, o + len)); o += len;
  if (fs_ > step) step = w.ws_run(fs_ - step);
  const fp = w.ws_frame(); const f = new Uint32Array(w.memory.buffer, fp, gx * gy);
  const g = new Uint32Array(raw.buffer, raw.byteOffset, gx * gy);
  let same = step === fs_; for (let i = 0; same && i < g.length; i++) same = f[i] === g[i];
  frames++; if (!same) { bad++; if (bad < 4) console.log("MISMATCH at step", fs_, "wasm step", step); }
}
const secs = (Date.now() - t0) / 1000;
console.log(`${frames} frames, ${bad} mismatches, ${step} steps in ${secs.toFixed(1)} s = ${(step / secs).toFixed(0)} steps/s`);
console.log(JSON.stringify(readReply(w.ws_info(3))).slice(0, 300));
process.exit(bad ? 1 : 0);
