//! One reaction: pointer state and the opcode interpreter (spec: Execution, Copying and
//! mutation). Strings behave as fixed buffers of `maxl + 1` bytes, zero-filled, exactly as in
//! the old code, so overwrites past the end, gaps and truncation behave identically. Pointers
//! are indexes into those buffers, never addresses.

use crate::align::{label_prob, search_prob, Aligner};
use crate::rng::Rng;
use crate::symbols::{complement, is_letter, neighbours, Table, KEY, NSYM};

pub const I: usize = 0;
pub const R: usize = 1;
pub const W: usize = 2;
pub const F: usize = 3;

/// Side 1 is the executing (active) molecule's own string, side 0 its partner's.
/// Stored small (every bound molecule carries a set); read positions with `get`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Pointers {
    pub pos: [[u32; 2]; 4],
    pub side: [u8; 4],
}

impl Pointers {
    /// Spec: Binding, step 5.
    pub fn at_bind(own_start: usize, partner_start: usize) -> Self {
        Pointers { pos: [[partner_start as u32, own_start as u32]; 4], side: [1; 4] }
    }
    /// Binding with POINTERS (docs/two_to_tango.md section 2, rule 1): as `at_bind`, then each
    /// fixed pointer is put on its side (positions unchanged); with POINTERS_WEND a fixed W, and
    /// with POINTERS_FEND a fixed F, starts at the end of its strand (its length, one past the
    /// last symbol: the next write appends). Default 2222 gives exactly `at_bind`.
    pub fn at_bind_with(own_start: usize, partner_start: usize, params: &ChemParams, own_len: usize, partner_len: usize) -> Self {
        let mut p = Self::at_bind(own_start, partner_start);
        if params.pinned {
            for k in 0..4 {
                if let Some(s) = params.pin[k] {
                    p.side[k] = s;
                }
            }
            for (k, on) in [(W, params.wend), (F, params.fend)] {
                if let (true, Some(s)) = (on, params.pin[k]) {
                    p.pos[k][s as usize] = if s == 1 { own_len } else { partner_len } as u32;
                }
            }
        }
        p
    }
    #[inline]
    pub fn get(&self, p: usize) -> usize {
        self.pos[p][self.side[p] as usize] as usize
    }
    #[inline]
    fn set(&mut self, p: usize, v: usize) {
        self.pos[p][self.side[p] as usize] = v as u32;
    }
    #[inline]
    fn bump(&mut self, p: usize, by: usize) {
        self.pos[p][self.side[p] as usize] += by as u32;
    }
}

/// A molecule's string buffer: logically `maxl + 1` bytes, zero-filled. Only the part written
/// so far is stored (everything past it reads as zero), and the C strlen is kept up to date, so
/// molecules stay small and `len` costs nothing.
#[derive(Clone, Debug)]
pub struct Strand {
    buf: Vec<u8>,
    /// C strlen: the index of the first zero
    len: u32,
    /// logical buffer size, maxl + 1
    cap: u32,
    /// written or cut since the flag was last cleared (World clears it at binding, so a
    /// molecule untouched by its reaction keeps its species without a lookup)
    pub dirty: bool,
}

impl Strand {
    pub fn new(seq: &[u8], maxl: usize) -> Self {
        let n = seq.len().min(maxl);
        Self::from_raw(&seq[..n], maxl)
    }
    /// From buffer contents that may have zeros inside (a checkpoint's strand).
    pub fn from_raw(raw: &[u8], maxl: usize) -> Self {
        assert!(raw.len() <= maxl + 1, "strand longer than its buffer");
        let len = raw.iter().position(|&c| c == 0).unwrap_or(raw.len());
        Strand { buf: raw.to_vec(), len: len as u32, cap: maxl as u32 + 1, dirty: true }
    }
    #[inline]
    pub fn at(&self, i: usize) -> u8 {
        if i < self.buf.len() { self.buf[i] } else { 0 }
    }
    #[inline]
    pub fn put(&mut self, i: usize, c: u8) {
        if i >= self.cap as usize {
            return;
        }
        if i >= self.buf.len() {
            self.buf.resize(i + 1, 0);
        }
        self.buf[i] = c;
        self.dirty = true;
        if c == 0 {
            self.len = self.len.min(i as u32);
        } else if i == self.len as usize {
            // the string grew; it may also have joined symbols left beyond a gap
            self.len += 1;
            while (self.len as usize) < self.buf.len() && self.buf[self.len as usize] != 0 {
                self.len += 1;
            }
        }
    }
    /// C strlen: up to the first zero.
    #[inline]
    pub fn len(&self) -> usize {
        self.len as usize
    }
    #[inline]
    pub fn seq(&self) -> &[u8] {
        &self.buf[..self.len as usize]
    }
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
    /// The stored part of the buffer, zeros and all (the rest of the buffer is zero).
    pub fn raw(&self) -> &[u8] {
        &self.buf
    }
    /// Cut the string at `at` (< len): the tail is zeroed and returned.
    fn cut(&mut self, at: usize) -> Vec<u8> {
        let tail = self.buf[at..self.len as usize].to_vec();
        self.buf[at..self.len as usize].fill(0);
        self.len = at as u32;
        self.dirty = true;
        tail
    }
}

#[derive(Clone, Copy, Debug)]
pub struct ChemParams {
    pub maxl: usize,
    /// Probability of an indel per copied symbol, and separately of a substitution.
    pub mutate: f32,
    /// Old behaviour for validation only: a deletion also skips the next instruction.
    pub compat_deletion_skip: bool,
    /// TRANSLATE: the codon table (letter pair -> symbol). Only used with STRANDCOPY, when the
    /// write pointer's side has been toggled away from the executor's own string.
    pub codon: Option<[u8; 676]>,
    /// TRANSLATE_STOP: in translate mode, a symbol under R that is not the start of a letter
    /// pair is a stop codon: the reaction ends and the nascent strand is released.
    pub translate_stop: bool,
    /// QSEARCH: a `?` label test (label of 2+ letters) looks for its label anywhere in the
    /// strand under the read pointer (best local match), not only at the read pointer.
    pub qsearch: bool,
    /// POINTERS (docs/two_to_tango.md section 2): per pointer I R W F, the side it is fixed on
    /// (1 = own strand, 0 = partner's), or None (toggleable). `pinned`: any is fixed.
    pub pin: [Option<u8>; 4],
    pub pinned: bool,
    /// POINTERS_WEND: a fixed W starts at the end of its strand at binding
    pub wend: bool,
    /// POINTERS_FEND: a fixed F starts at the end of its strand at binding
    pub fend: bool,
}

/// POINTERS digits -> ChemParams::pin. The digits are the code's side numbers (Susan, 13 Dec
/// 2026): 0 = fixed on side 0 (the partner's strand), 1 = fixed on side 1 (the executing
/// molecule's own strand), 2 = toggleable.
pub fn pin_sides(pointers: [u8; 4]) -> [Option<u8>; 4] {
    pointers.map(|d| if d < 2 { Some(d) } else { None })
}

/// The default POINTERS: every pointer toggleable (the standard chemistry)
pub const POINTERS_DEFAULT: [u8; 4] = [2; 4];

/// Parse a POINTERS value (four digits 0-2, pointers I R W F). The old scheme (1 own, 2 partner,
/// 3 toggleable) is refused with a message when a 3 appears.
pub fn parse_pointers(v: &str) -> Result<[u8; 4], String> {
    let b = v.as_bytes();
    if b.contains(&b'3') {
        return Err(format!(
            "POINTERS {v}: the digit scheme changed (13 Dec 2026): 0 = fixed on the partner's strand (side 0), \
             1 = fixed on the own strand (side 1), 2 = toggleable; the default is 2222 (was 1 own, 2 partner, 3 toggleable)"
        ));
    }
    if b.len() != 4 || !b.iter().all(|c| (b'0'..=b'2').contains(c)) {
        return Err(format!("POINTERS is four digits 0-2 (pointers I R W F: 0 partner, 1 own, 2 toggleable), not {v}"));
    }
    Ok([b[0] - b'0', b[1] - b'0', b[2] - b'0', b[3] - b'0'])
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    Continue,
    /// The reaction ended (`}`, end of code, or a copy past the length limit).
    Ended,
    /// A cleave left the active's string empty: it is destroyed, the passive freed.
    ActiveDestroyed,
    /// A cleave left the passive's string empty.
    PassiveDestroyed,
}

/// Scratch shared by all reactions.
pub struct Ctx<'a> {
    pub tab: &'a Table,
    pub al: &'a mut Aligner,
    pub params: &'a ChemParams,
    pub label: Vec<u8>,
    pub other: Vec<u8>,
    /// STRANDCOPY: the executing molecule's nascent copy strand. `=` appends to it instead of
    /// writing at W, and `%` releases it as a product. None = the old in-place copying.
    pub nascent: Option<Vec<u8>>,
    /// Symbols cut from the *partner* by `%` in this instruction (0 if none). Set by `cleave`,
    /// cleared by the caller; normal replication cuts its own string, so this is the hook for
    /// counting partner cuts (Part B gate G0) and for LYSIS.
    pub cut_partner: usize,
}

/// After the other side of a two-sided reaction changed a string, pull this side's pointers
/// that now point past an end back to it (the old rewind_bad_ptrs rule).
pub fn clamp_ptrs(p: &mut Pointers, own_len: usize, partner_len: usize) {
    let (own_len, partner_len) = (own_len as u32, partner_len as u32);
    for k in 0..4 {
        if p.pos[k][1] > own_len {
            p.pos[k][1] = own_len;
        }
        if p.pos[k][0] > partner_len {
            p.pos[k][0] = partner_len;
        }
    }
}

fn label_len(s: &Strand, at: usize) -> usize {
    let mut n = 0;
    while is_letter(s.at(at + 1 + n)) {
        n += 1;
    }
    n
}

/// Execute one instruction of the molecule whose pointers are `p` and whose own string is
/// `own`, bound to `partner`. Cleave products are pushed to `products`.
pub fn exec_step<R: Rng + ?Sized>(
    p: &mut Pointers,
    own: &mut Strand,
    partner: &mut Strand,
    ctx: &mut Ctx,
    rng: &mut R,
    products: &mut Vec<Vec<u8>>,
) -> Outcome {
    macro_rules! s {
        ($side:expr) => {
            if $side == 1 { &*own } else { &*partner }
        };
    }
    let ip = p.get(I);
    let c = s!(p.side[I]).at(ip);
    match c {
        b'$' => {
            let len = label_len(s!(p.side[I]), ip);
            // POINTERS rule 4: a fixed F is not moved to the other side (I advances as usual)
            let held = matches!(ctx.params.pin[F], Some(s) if s != p.side[I]);
            if len == 0 {
                if !held {
                    p.side[F] = p.side[I];
                    p.set(F, ip);
                }
            } else {
                ctx.label.clear();
                let src = s!(p.side[I]);
                for k in 0..len {
                    ctx.label.push(complement(src.at(ip + 1 + k)));
                }
                let target = s!(p.side[F]).seq();
                let al = ctx.al.align(&ctx.label, target, ctx.tab);
                let prob = search_prob(&al);
                let rno = rng.next_f64() as f32;
                if rno < prob {
                    p.set(F, al.e2);
                } else if !held {
                    p.side[F] = p.side[I];
                    p.set(F, ip + len);
                }
            }
            p.bump(I, 1);
        }
        b'>' => {
            let m = s!(p.side[I]).at(ip + 1);
            let target = match m {
                b'B' => R,
                b'C' => W,
                _ => I,
            };
            let (fs, fp) = (p.side[F], p.get(F));
            // POINTERS rule 3: a fixed pointer moves to F only if F is on its side
            if !matches!(ctx.params.pin[target], Some(s) if s != fs) {
                p.side[target] = fs;
                p.set(target, fp);
            }
            p.bump(I, 1);
        }
        b'^' => {
            let m = s!(p.side[I]).at(ip + 1);
            let target = match m {
                b'A' => I,
                b'B' => R,
                b'C' => W,
                _ => F,
            };
            // POINTERS rule 2: `^` aimed at a fixed pointer does nothing
            if ctx.params.pin[target].is_none() {
                p.side[target] ^= 1;
            }
            p.bump(I, 1);
        }
        b'?' => {
            let len = label_len(s!(p.side[I]), ip);
            let rp = p.get(R);
            let at_end = s!(p.side[R]).at(rp) == 0;
            let next = ip + 1;
            let newip = match len {
                0 | 1 => {
                    if at_end { next + len + 1 } else { next + len }
                }
                _ => {
                    ctx.label.clear();
                    ctx.other.clear();
                    let src = s!(p.side[I]);
                    for k in 0..len {
                        ctx.label.push(complement(src.at(next + k)));
                    }
                    let rs = s!(p.side[R]);
                    if ctx.params.qsearch {
                        // the whole strand under the read pointer: a tag anywhere passes
                        ctx.other.extend_from_slice(rs.seq());
                    } else {
                        for k in 0..len {
                            let ch = rs.at(rp + k);
                            if ch == 0 {
                                break;
                            }
                            ctx.other.push(ch);
                        }
                    }
                    let al = ctx.al.align(&ctx.label, &ctx.other, ctx.tab);
                    let prob = label_prob(&al, len);
                    let rno = rng.next_f64() as f32;
                    if rno < prob { next + len + 1 } else { next + len }
                }
            };
            p.set(I, newip);
        }
        b'=' => return copy(p, own, partner, ctx, rng),
        b'%' => return cleave(p, own, partner, products, ctx),
        0 | b'}' => return Outcome::Ended,
        _ => p.bump(I, 1),
    }
    Outcome::Continue
}

fn copy<R: Rng + ?Sized>(p: &mut Pointers, own: &mut Strand, partner: &mut Strand, ctx: &mut Ctx, rng: &mut R) -> Outcome {
    let maxl = ctx.params.maxl;
    if ctx.nascent.is_some() {
        return copy_nascent(p, own, partner, ctx, rng);
    }
    if p.get(W) >= maxl || p.get(R) >= maxl {
        p.bump(I, 1);
        return Outcome::Ended;
    }
    let ch = if p.side[R] == 1 { own.at(p.get(R)) } else { partner.at(p.get(R)) };
    let write = |p: &Pointers, c: u8, own: &mut Strand, partner: &mut Strand| {
        let at = p.get(W);
        if p.side[W] == 1 { own.put(at, c) } else { partner.put(at, c) }
    };
    if ch != 0 {
        let m = ctx.params.mutate;
        let rno = rng.next_f64() as f32;
        if rno < m {
            let r2 = rng.next_f64() as f32;
            if r2 < 0.5 {
                // insertion: copy, then a random symbol after it
                write(p, ch, own, partner);
                p.bump(W, 1);
                let k = ((rng.next_f64() as f32) * NSYM as f32) as usize;
                write(p, KEY[k.min(NSYM - 1)], own, partner);
                p.bump(W, 1);
            } else if ctx.params.compat_deletion_skip {
                p.bump(I, 1);
            }
            p.bump(R, 1);
        } else {
            let out = if rno < m + m {
                let nb = neighbours(ch, ctx.tab);
                let r3 = rng.next_f64() as f32;
                if (2.0f32 * r3).ceil() as usize <= 1 { nb[0] } else { nb[1] }
            } else {
                ch
            };
            write(p, out, own, partner);
            p.bump(W, 1);
            p.bump(R, 1);
        }
    }
    p.bump(I, 1);
    Outcome::Continue
}

fn cleave(p: &mut Pointers, own: &mut Strand, partner: &mut Strand, products: &mut Vec<Vec<u8>>, ctx: &mut Ctx) -> Outcome {
    let nascent = &mut ctx.nascent;
    // STRANDCOPY: a cut releases the strand being built; with nothing built it cuts at F as before
    if let Some(n) = nascent.as_mut() {
        if !n.is_empty() {
            products.push(std::mem::take(n));
            p.bump(I, 1);
            return Outcome::Continue;
        }
    }
    let fs = p.side[F];
    let fpos = p.get(F);
    let site = if fs == 1 { &mut *own } else { &mut *partner };
    let len = site.len();
    if fpos < len {
        if fs == 0 {
            ctx.cut_partner = len - fpos;
        }
        products.push(site.cut(fpos));
        // old rewind_bad_ptrs: pointers past the end go to the end; an empty string's
        // pointers go to its start and everything toggles to the other string
        let plen = partner.len() as u32;
        let alen = own.len() as u32;
        if plen > 0 {
            for k in 0..4 {
                if p.pos[k][0] > plen {
                    p.pos[k][0] = plen;
                }
            }
        } else {
            // (the reaction ends here: PassiveDestroyed; POINTERS: fixed sides are kept)
            for k in 0..4 {
                p.pos[k][0] = 0;
                if ctx.params.pin[k].is_none() {
                    p.side[k] = 1;
                }
            }
        }
        if alen > 0 {
            for k in 0..4 {
                if p.pos[k][1] > alen {
                    p.pos[k][1] = alen;
                }
            }
        } else {
            for k in 0..4 {
                p.pos[k][1] = 0;
            }
            if plen > 0 {
                for k in 0..4 {
                    if ctx.params.pin[k].is_none() {
                        p.side[k] = 0;
                    }
                }
            }
        }
        if alen == 0 {
            return Outcome::ActiveDestroyed;
        }
        if plen == 0 {
            return Outcome::PassiveDestroyed;
        }
    }
    p.bump(I, 1);
    Outcome::Continue
}

/// STRANDCOPY `=`: append the symbol under R (with the same mutation draws as in-place copying)
/// to the nascent strand. Neither string in the reaction changes.
fn copy_nascent<R: Rng + ?Sized>(p: &mut Pointers, own: &mut Strand, partner: &mut Strand, ctx: &mut Ctx, rng: &mut R) -> Outcome {
    let maxl = ctx.params.maxl;
    let n = ctx.nascent.as_mut().unwrap();
    if n.len() >= maxl || p.get(R) >= maxl {
        p.bump(I, 1);
        return Outcome::Ended;
    }
    // a template has to be another molecule: with R on the executor's own string, `=` does nothing
    if p.side[R] == 1 {
        p.bump(I, 1);
        return Outcome::Continue;
    }
    let _ = own;
    let mut ch = partner.at(p.get(R));
    let mut step = 1;
    // TRANSLATE: with W toggled off the executor's own string, two letters under R are read as a
    // codon and one symbol is written; an opcode passes through unchanged
    if let (Some(table), 0) = (ctx.params.codon.as_ref(), p.side[W]) {
        let c2 = partner.at(p.get(R) + 1);
        if is_letter(ch) && is_letter(c2) {
            ch = table[(ch - b'A') as usize * 26 + (c2 - b'A') as usize];
            step = 2;
        } else if ctx.params.translate_stop && ch != 0 {
            p.bump(I, 1);
            return Outcome::Ended;
        }
    }
    let n = ctx.nascent.as_mut().unwrap();
    if ch != 0 {
        let m = ctx.params.mutate;
        let rno = rng.next_f64() as f32;
        if rno < m {
            let r2 = rng.next_f64() as f32;
            if r2 < 0.5 {
                n.push(ch);
                let k = ((rng.next_f64() as f32) * NSYM as f32) as usize;
                n.push(KEY[k.min(NSYM - 1)]);
            }
            p.bump(R, step);
        } else {
            let out = if rno < m + m {
                let nb = neighbours(ch, ctx.tab);
                let r3 = rng.next_f64() as f32;
                if (2.0f32 * r3).ceil() as usize <= 1 { nb[0] } else { nb[1] }
            } else {
                ch
            };
            n.push(out);
            p.bump(R, step);
        }
    }
    p.bump(I, 1);
    Outcome::Continue
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::{Rng, Xoshiro};

    /// The stored strand against the plain model it replaced: a zero-filled buffer of
    /// maxl + 1 bytes whose length is the position of its first zero.
    #[test]
    fn strand_matches_fixed_buffer() {
        let maxl = 40;
        let mut r = Xoshiro::new(11);
        for _ in 0..200 {
            let seq: Vec<u8> = (0..r.below(50)).map(|_| KEY[r.below(NSYM)]).collect();
            let mut s = Strand::new(&seq, maxl);
            let mut model = vec![0u8; maxl + 1];
            let n = seq.len().min(maxl);
            model[..n].copy_from_slice(&seq[..n]);
            for _ in 0..300 {
                let mlen = model.iter().position(|&c| c == 0).unwrap_or(model.len());
                if r.below(10) == 0 && mlen > 0 {
                    let at = r.below(mlen);
                    assert_eq!(s.cut(at), model[at..mlen].to_vec());
                    model[at..mlen].fill(0);
                } else {
                    // writes land mostly near the end, sometimes past it (leaving a gap) or outside
                    let at = if r.below(4) == 0 { r.below(maxl + 5) } else { (mlen + r.below(3)).saturating_sub(1) };
                    let c = KEY[r.below(NSYM)];
                    s.put(at, c);
                    if at < model.len() {
                        model[at] = c;
                    }
                }
                let mlen = model.iter().position(|&c| c == 0).unwrap_or(model.len());
                assert_eq!(s.len(), mlen);
                assert_eq!(s.seq(), &model[..mlen]);
                assert_eq!(s.is_empty(), model[0] == 0);
                for i in 0..maxl + 5 {
                    assert_eq!(s.at(i), model.get(i).copied().unwrap_or(0));
                }
            }
        }
    }
}
