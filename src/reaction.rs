//! One reaction: pointer state and the opcode interpreter (spec: Execution, Copying and
//! mutation). Strings behave as fixed buffers of `maxl + 1` bytes, zero-filled, exactly as in
//! the old code, so overwrites past the end, gaps and truncation behave identically. Pointers
//! are indexes into those buffers, never addresses.

use crate::align::{label_prob, search_prob, Aligner};
use crate::rng::Rng;
use crate::symbols::{complement, is_letter, neighbours, Lang, Table};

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
    /// EXACT_P1: a `$` search or `?` label test with P = 1 always succeeds. Off, the draw is
    /// rounded to f32 as in the C++ code, so a draw within 2^-25 of 1 becomes 1.0 and fails
    /// `rno < 1.0` (about 1 test in 33.5 million). The draw is taken either way.
    pub exact_p1: bool,
    /// POINTERS (docs/two_to_tango.md section 2): per pointer I R W F, the side it is fixed on
    /// (1 = own strand, 0 = partner's), or None (toggleable). `pinned`: any is fixed.
    pub pin: [Option<u8>; 4],
    pub pinned: bool,
    /// POINTERS_WEND: a fixed W starts at the end of its strand at binding
    pub wend: bool,
    /// POINTERS_FEND: a fixed F starts at the end of its strand at binding
    pub fend: bool,
    /// The language (docs/language_search.md); classic by default. The table in `Ctx` must be
    /// `Table::for_lang` of the same language.
    pub lang: Lang,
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

/// EXECLOG: the side bits of the instruction about to run at I, if it is a `=` that reads a
/// symbol (the symbol under R is not 0); else 0. Bit 2k is pointer k (I, R, W) on side 0 (the
/// partner, i.e. the passive), bit 2k + 1 on side 1 (the active's own strand).
pub fn exec_bits(p: &Pointers, own: &Strand, partner: &Strand) -> u8 {
    let s = |side: u8| if side == 1 { own } else { partner };
    if s(p.side[I]).at(p.get(I)) != b'=' || s(p.side[R]).at(p.get(R)) == 0 {
        return 0;
    }
    (1 << p.side[I]) | (1 << (2 + p.side[R])) | (1 << (4 + p.side[W]))
}

/// EXECLOG: a product's code from the bits gathered since the reaction's last product (or its
/// binding) and the pointers before the `%` that cut it: bits 0-5 as `exec_bits`, bit 6 the
/// side `%` cut (F's), bit 7 set.
pub fn exec_code(bits: u8, p: &Pointers) -> u8 {
    0x80 | (p.side[F] << 6) | (bits & 0x3f)
}

fn label_len(s: &Strand, at: usize) -> usize {
    let mut n = 0;
    while is_letter(s.at(at + 1 + n)) {
        n += 1;
    }
    n
}

/// Whether an event of probability `prob` happens on the draw `rno` (see ChemParams::exact_p1).
#[inline]
fn chance(rno: f32, prob: f32, exact_p1: bool) -> bool {
    rno < prob || (exact_p1 && prob >= 1.0)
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
                let prob = match ctx.params.lang.label {
                    1 => search_prob(&al),
                    k => lang_search_prob(&al, len, k),
                };
                let rno = rng.next_f64() as f32;
                if chance(rno, prob, ctx.params.exact_p1) {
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
            let target = if ctx.params.lang.args == 1 {
                match block(m) {
                    Some(R) => R,
                    Some(W) => W,
                    _ => I,
                }
            } else {
                match m {
                    b'B' => R,
                    b'C' => W,
                    _ => I,
                }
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
            let target = arg_target(m, ctx.params.lang.args);
            // POINTERS rule 2: `^` aimed at a fixed pointer does nothing
            if ctx.params.pin[target].is_none() {
                p.side[target] ^= 1;
            }
            p.bump(I, 1);
        }
        b'+' if ctx.params.lang.copy == 2 => {
            // fine copy: advance one pointer by one (not past MAXLEN); `+A` skips a symbol
            let m = s!(p.side[I]).at(ip + 1);
            let target = arg_target(m, ctx.params.lang.args);
            if p.get(target) < ctx.params.maxl {
                p.bump(target, 1);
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
                    let prob = match ctx.params.lang.label {
                        1 => label_prob(&al, len),
                        k => lang_label_prob(&al, len, k),
                    };
                    let rno = rng.next_f64() as f32;
                    if chance(rno, prob, ctx.params.exact_p1) { next + len + 1 } else { next + len }
                }
            };
            p.set(I, newip);
        }
        b'=' => {
            return match ctx.params.lang.copy {
                1 => copy(p, own, partner, ctx, rng),
                0 => copy_coarse(p, own, partner, ctx, rng),
                _ => copy_fine(p, own, partner, ctx, rng),
            }
        }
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
                write(p, random_symbol(ctx.tab, rng), own, partner);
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

/// The target of a `^X` or `+X` argument: classic A = I, B = R, C = W, else F; with L_ARGS 1 the
/// letter's block (a non-letter keeps the classic default, F).
#[inline]
fn arg_target(m: u8, args: u8) -> usize {
    if args == 1 {
        block(m).unwrap_or(F)
    } else {
        match m {
            b'A' => I,
            b'B' => R,
            b'C' => W,
            _ => F,
        }
    }
}

/// L_ARGS 1: the block of an argument letter, A-F -> I, G-M -> R, N-S -> W, T-Z -> F; None for
/// a non-letter (docs/language_search.md 1.2).
#[inline]
pub fn block(m: u8) -> Option<usize> {
    match m {
        b'A'..=b'F' => Some(I),
        b'G'..=b'M' => Some(R),
        b'N'..=b'S' => Some(W),
        b'T'..=b'Z' => Some(F),
        _ => None,
    }
}

/// An insertion's random symbol: uniform over the language's alphabet (classic: the 33 in KEY
/// order, the same draw as before).
#[inline]
fn random_symbol<R: Rng + ?Sized>(tab: &Table, rng: &mut R) -> u8 {
    let n = tab.n;
    let k = ((rng.next_f64() as f32) * n as f32) as usize;
    tab.key[k.min(n - 1)]
}

/// x^k for an integer k >= 0 by repeated multiplication in f64 (the GPU does the same, so the
/// two agree bit for bit without relying on pow).
#[inline]
pub fn ipow(x: f64, k: usize) -> f64 {
    let mut r = 1.0f64;
    for _ in 0..k {
        r *= x;
    }
    r
}

/// x = clamp(score / label length, 0, 1) (docs/language_search.md 1.3), in f32 as label_prob.
#[inline]
pub fn label_x(score: f32, len: usize) -> f64 {
    let x = score / len as f32;
    (if x > 1.0 { 1.0 } else if x > 0.0 { x } else { 0.0 }) as f64
}

/// `$` success probability under L_LABEL 0 (x^3) or 2 (x).
pub fn lang_search_prob(al: &crate::align::Align, len: usize, label: u8) -> f32 {
    let x = label_x(al.score, len);
    (if label == 0 { x * x * x } else { x }) as f32
}

/// `?` match probability under L_LABEL 0 (x^(2 len)) or 2 (x^(len / 2); for odd len,
/// x^((len - 1) / 2) * sqrt(x)).
pub fn lang_label_prob(al: &crate::align::Align, len: usize, label: u8) -> f32 {
    let x = label_x(al.score, len);
    (if label == 0 {
        ipow(x, 2 * len)
    } else if len % 2 == 0 {
        ipow(x, len / 2)
    } else {
        ipow(x, len / 2) * x.sqrt()
    }) as f32
}

/// L_COPY 0 (coarse): `=` copies R to W symbol by symbol in one instruction, each symbol with
/// classic `copy`'s mutation draws, up to the template's length as it was when the instruction
/// started (decided after L1, docs/language_search.md: a copy onto R's own strand cannot run away
/// to MAXLEN): when R reaches that length or a 0 (I advances, the reaction goes on), or W or R
/// reaches MAXLEN (the reaction ends, as classic).
fn copy_coarse<R: Rng + ?Sized>(p: &mut Pointers, own: &mut Strand, partner: &mut Strand, ctx: &mut Ctx, rng: &mut R) -> Outcome {
    let maxl = ctx.params.maxl;
    let end = if p.side[R] == 1 { own.len() } else { partner.len() };
    loop {
        if p.get(W) >= maxl || p.get(R) >= maxl {
            p.bump(I, 1);
            return Outcome::Ended;
        }
        let ch = if p.get(R) >= end { 0 } else if p.side[R] == 1 { own.at(p.get(R)) } else { partner.at(p.get(R)) };
        if ch == 0 {
            p.bump(I, 1);
            return Outcome::Continue;
        }
        copy_symbol(p, own, partner, ctx, rng, ch);
    }
}

/// One symbol of classic copying (ch != 0 under R): the mutation draws, the writes, R and W.
#[inline]
fn copy_symbol<R: Rng + ?Sized>(p: &mut Pointers, own: &mut Strand, partner: &mut Strand, ctx: &mut Ctx, rng: &mut R, ch: u8) {
    let write = |p: &Pointers, c: u8, own: &mut Strand, partner: &mut Strand| {
        let at = p.get(W);
        if p.side[W] == 1 { own.put(at, c) } else { partner.put(at, c) }
    };
    let m = ctx.params.mutate;
    let rno = rng.next_f64() as f32;
    if rno < m {
        let r2 = rng.next_f64() as f32;
        if r2 < 0.5 {
            write(p, ch, own, partner);
            p.bump(W, 1);
            write(p, random_symbol(ctx.tab, rng), own, partner);
            p.bump(W, 1);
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

/// L_COPY 2 (fine, York's granular copy): `=` writes R's symbol at W and advances neither.
/// Mutation, with classic `copy`'s draws: substitution writes a neighbour; insertion writes R's
/// symbol, advances W by one and writes a random symbol there; deletion advances R by one and
/// writes the symbol now under R, if any (docs/language_search.md 1.1; differs from York).
fn copy_fine<R: Rng + ?Sized>(p: &mut Pointers, own: &mut Strand, partner: &mut Strand, ctx: &mut Ctx, rng: &mut R) -> Outcome {
    let maxl = ctx.params.maxl;
    if p.get(W) >= maxl || p.get(R) >= maxl {
        p.bump(I, 1);
        return Outcome::Ended;
    }
    let read = |p: &Pointers, own: &Strand, partner: &Strand| if p.side[R] == 1 { own.at(p.get(R)) } else { partner.at(p.get(R)) };
    let write = |p: &Pointers, c: u8, own: &mut Strand, partner: &mut Strand| {
        let at = p.get(W);
        if p.side[W] == 1 { own.put(at, c) } else { partner.put(at, c) }
    };
    let ch = read(p, own, partner);
    if ch != 0 {
        let m = ctx.params.mutate;
        let rno = rng.next_f64() as f32;
        if rno < m {
            let r2 = rng.next_f64() as f32;
            if r2 < 0.5 {
                write(p, ch, own, partner);
                p.bump(W, 1);
                write(p, random_symbol(ctx.tab, rng), own, partner);
            } else {
                if p.get(R) < maxl {
                    p.bump(R, 1);
                }
                let c2 = read(p, own, partner);
                if c2 != 0 {
                    write(p, c2, own, partner);
                }
            }
        } else {
            let out = if rno < m + m {
                let nb = neighbours(ch, ctx.tab);
                let r3 = rng.next_f64() as f32;
                if (2.0f32 * r3).ceil() as usize <= 1 { nb[0] } else { nb[1] }
            } else {
                ch
            };
            write(p, out, own, partner);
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
                n.push(random_symbol(ctx.tab, rng));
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
    use crate::symbols::{KEY, NSYM};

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

    /// A generator that returns scripted values (each test states its draws).
    struct Script(Vec<f64>, usize);
    impl Rng for Script {
        fn next_f64(&mut self) -> f64 {
            let v = self.0[self.1];
            self.1 += 1;
            v
        }
    }

    fn lang(c: u8, a: u8, k: u8, o: u8) -> Lang {
        Lang { copy: c, args: a, label: k, order: o }
    }

    /// Run one instruction; own/partner given as strings, pointers as (side, pos) for I R W F.
    fn step1(l: Lang, maxl: usize, m: f32, own: &str, partner: &str, ptr: [(u8, u32); 4], draws: Vec<f64>) -> (Outcome, String, String, Pointers, usize) {
        let tab = Table::for_lang(&l);
        let mut al = Aligner::new();
        let params = ChemParams { maxl, mutate: m, compat_deletion_skip: false, codon: None, translate_stop: false, qsearch: false, exact_p1: false, pin: [None; 4], pinned: false, wend: false, fend: false, lang: l };
        let mut ctx = Ctx { tab: &tab, al: &mut al, params: &params, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
        let mut o = Strand::new(own.as_bytes(), maxl);
        let mut pa = Strand::new(partner.as_bytes(), maxl);
        let mut p = Pointers::default();
        for (k, (sd, pos)) in ptr.iter().enumerate() {
            p.side[k] = *sd;
            p.pos[k] = [*pos, *pos];
        }
        let mut rng = Script(draws, 0);
        let mut prods = Vec::new();
        let out = exec_step(&mut p, &mut o, &mut pa, &mut ctx, &mut rng, &mut prods);
        let used = rng.1;
        (out, String::from_utf8(o.seq().to_vec()).unwrap(), String::from_utf8(pa.seq().to_vec()).unwrap(), p, used)
    }

    #[test]
    fn coarse_copies_to_end_of_template() {
        let (o, own, _, p, n) = step1(lang(0, 0, 1, 0), 2000, 0.0, "=}", "ABC", [(1, 0), (0, 0), (1, 2), (1, 0)], vec![0.9; 3]);
        assert_eq!((o, own.as_str(), p.get(I), p.get(R), p.get(W), n), (Outcome::Continue, "=}ABC", 1, 3, 5, 3));
    }

    #[test]
    fn coarse_stops_at_maxlen() {
        let (o, own, _, p, _) = step1(lang(0, 0, 1, 0), 6, 0.0, "=}", "ABCDEF", [(1, 0), (0, 0), (1, 2), (1, 0)], vec![0.9; 9]);
        assert_eq!((o, own.as_str(), p.get(I), p.get(W)), (Outcome::Ended, "=}ABCD", 1, 6));
        // R reaching MAXLEN ends it too
        let (o, _, _, p, _) = step1(lang(0, 0, 1, 0), 6, 0.0, "=}", "ABCDEF", [(1, 0), (0, 4), (0, 0), (1, 0)], vec![0.9; 9]);
        assert_eq!((o, p.get(R)), (Outcome::Ended, 6));
    }

    #[test]
    fn coarse_same_strand() {
        // R and W at the same place on the executor's own string (the front `$=?>` of e57, e32,
        // e36): a no-op scan that leaves R and W at the end
        let (o, own, _, p, _) = step1(lang(0, 0, 1, 0), 2000, 0.0, "=ABC", "XY", [(1, 0), (1, 1), (1, 1), (1, 0)], vec![0.9; 9]);
        assert_eq!((o, own.as_str(), p.get(R), p.get(W)), (Outcome::Continue, "=ABC", 4, 4));
        // R behind W on the same string: copies up to the length the string had when `=` started
        // (it used to chase its tail to MAXLEN)
        let (o, own, _, p, _) = step1(lang(0, 0, 1, 0), 12, 0.0, "=ABC", "XY", [(1, 0), (1, 1), (1, 4), (1, 0)], vec![0.9; 20]);
        assert_eq!((o, own.as_str(), p.get(R), p.get(W)), (Outcome::Continue, "=ABCABC", 4, 7));
        // an insertion does not extend the template either
        let (o, own, _, p, _) = step1(lang(0, 0, 1, 0), 2000, 0.3, "=AB", "XY", [(1, 0), (1, 1), (1, 3), (1, 0)], vec![0.1, 0.2, 0.0, 0.9]);
        assert_eq!((o, own.as_str(), p.get(R), p.get(W)), (Outcome::Continue, "=ABAAB", 3, 6));
        // MAXLEN still ends it when the original template is long enough
        let (o, _, _, p, _) = step1(lang(0, 0, 1, 0), 6, 0.0, "=ABCD", "XY", [(1, 0), (1, 1), (1, 5), (1, 0)], vec![0.9; 20]);
        assert_eq!((o, p.get(W)), (Outcome::Ended, 6));
    }

    #[test]
    fn coarse_mutates_per_symbol() {
        // m 0.3: A substituted (0.4; r3 0.2 -> first neighbour B), B kept (0.9), C insertion
        // (0.1, 0.2, symbol draw 0.0 -> A), D deleted (0.1, 0.7)
        let draws = vec![0.4, 0.2, 0.9, 0.1, 0.2, 0.0, 0.1, 0.7];
        let (o, own, _, p, n) = step1(lang(0, 0, 1, 0), 2000, 0.3, "=}", "ABCD", [(1, 0), (0, 0), (1, 2), (1, 0)], draws);
        assert_eq!((o, own.as_str(), p.get(R), p.get(W), n), (Outcome::Continue, "=}BBCA", 4, 6, 8));
    }

    #[test]
    fn fine_copy_cases() {
        let l = lang(2, 0, 1, 0);
        let ptr = [(1, 0), (0, 0), (1, 1), (1, 0)];
        // no mutation: R's symbol at W, nothing advances
        let (o, own, _, p, _) = step1(l, 2000, 0.0, "=", "AB", ptr, vec![0.9]);
        assert_eq!((o, own.as_str(), p.get(I), p.get(R), p.get(W)), (Outcome::Continue, "=A", 1, 0, 1));
        // substitution (0.4 < 2m; r3 0.7 -> second neighbour of A, Z)
        let (_, own, _, p, _) = step1(l, 2000, 0.3, "=", "AB", ptr, vec![0.4, 0.7]);
        assert_eq!((own.as_str(), p.get(R), p.get(W)), ("=Z", 0, 1));
        // insertion: A at W, W + 1, a random symbol there (0.99 -> the 34th symbol, Z), W stays
        let (_, own, _, p, _) = step1(l, 2000, 0.3, "=", "AB", ptr, vec![0.1, 0.2, 0.99]);
        assert_eq!((own.as_str(), p.get(R), p.get(W)), ("=AZ", 0, 2));
        // the insertion alphabet has 34 symbols: 30/34 -> `+`
        let (_, own, _, _, _) = step1(l, 2000, 0.3, "=", "AB", ptr, vec![0.1, 0.2, 30.5 / 34.0]);
        assert_eq!(own.as_str(), "=A+");
        // deletion: R + 1 and the symbol now under R written at W (no gap)
        let (_, own, _, p, _) = step1(l, 2000, 0.3, "=", "AB", ptr, vec![0.1, 0.7]);
        assert_eq!((own.as_str(), p.get(R), p.get(W)), ("=B", 1, 1));
        // deletion at the template's end: nothing to write
        let (_, own, _, p, _) = step1(l, 2000, 0.3, "=", "A", ptr, vec![0.1, 0.7]);
        assert_eq!((own.as_str(), p.get(R), p.get(W)), ("=", 1, 1));
        // MAXLEN: W at MAXLEN ends the reaction
        let (o, _, _, p, _) = step1(l, 4, 0.0, "=", "AB", [(1, 0), (0, 0), (1, 4), (1, 0)], vec![0.9]);
        assert_eq!((o, p.get(I)), (Outcome::Ended, 1));
    }

    #[test]
    fn fine_loop_follows_the_spec() {
        // insertion then +C: W lands at W + 2; deletion then +B+C: (R + 2, W + 1)
        let run = |draws: Vec<f64>| {
            let l = lang(2, 0, 1, 0);
            let tab = Table::for_lang(&l);
            let mut al = Aligner::new();
            let params = ChemParams { maxl: 2000, mutate: 0.3, compat_deletion_skip: false, codon: None, translate_stop: false, qsearch: false, exact_p1: false, pin: [None; 4], pinned: false, wend: false, fend: false, lang: l };
            let mut ctx = Ctx { tab: &tab, al: &mut al, params: &params, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
            let mut o = Strand::new(b"=+B+C}", 2000);
            let mut pa = Strand::new(b"ABC", 2000);
            let mut p = Pointers::at_bind(0, 0);
            p.side[R] = 0;
            p.pos[W][1] = 6;
            let mut rng = Script(draws, 0);
            let mut prods = Vec::new();
            // `=`, `+`, `B` (a no-op letter), `+`, `C`
            for _ in 0..5 {
                exec_step(&mut p, &mut o, &mut pa, &mut ctx, &mut rng, &mut prods);
            }
            (String::from_utf8(o.seq().to_vec()).unwrap(), p.get(R), p.get(W))
        };
        assert_eq!(run(vec![0.1, 0.2, 0.0]), ("=+B+C}AA".to_string(), 1, 8));
        assert_eq!(run(vec![0.1, 0.7]), ("=+B+C}B".to_string(), 2, 7));
        assert_eq!(run(vec![0.9]), ("=+B+C}A".to_string(), 1, 7));
    }

    #[test]
    fn plus_targets() {
        for args in [0u8, 1] {
            let l = lang(2, args, 1, 0);
            let [ai, ar, aw, af] = if args == 0 { ["A", "B", "C", "D"] } else { ["B", "J", "P", "V"] };
            for side in [0u8, 1] {
                let ptr = [(1, 0), (side, 5), (side, 7), (side, 9)];
                let (_, _, _, p, _) = step1(l, 2000, 0.0, &format!("+{ar}"), "XYZ", ptr, vec![]);
                assert_eq!((p.get(I), p.side[R], p.get(R), p.get(W), p.get(F)), (1, side, 6, 7, 9));
                assert_eq!(p.pos[R][1 - side as usize], 5, "only R's position on its own side moves");
                let (_, _, _, p, _) = step1(l, 2000, 0.0, &format!("+{aw}"), "XYZ", ptr, vec![]);
                assert_eq!((p.get(R), p.get(W), p.get(F)), (5, 8, 9));
                let (_, _, _, p, _) = step1(l, 2000, 0.0, &format!("+{af}"), "XYZ", ptr, vec![]);
                assert_eq!((p.get(R), p.get(W), p.get(F)), (5, 7, 10));
                // +$: a non-letter argument is F
                let (_, _, _, p, _) = step1(l, 2000, 0.0, "+$", "XYZ", ptr, vec![]);
                assert_eq!(p.get(F), 10);
            }
            // +A (I): skips one symbol, I + 2
            let (_, _, _, p, _) = step1(l, 2000, 0.0, &format!("+{ai}"), "XYZ", [(1, 0), (0, 5), (0, 7), (0, 9)], vec![]);
            assert_eq!(p.get(I), 2);
            // on the partner's side for I
            let (_, _, _, p, _) = step1(l, 2000, 0.0, "", &format!("+{ai}"), [(0, 0), (0, 5), (0, 7), (0, 9)], vec![]);
            assert_eq!((p.side[I], p.get(I)), (0, 2));
            // MAXLEN: a pointer at MAXLEN does not move
            let (_, _, _, p, _) = step1(l, 6, 0.0, &format!("+{ar}"), "XYZ", [(1, 0), (0, 6), (0, 7), (0, 9)], vec![]);
            assert_eq!(p.get(R), 6);
        }
        // without L_COPY 2, `+` is not an instruction (and not a symbol): I just moves on
        let (_, _, _, p, _) = step1(lang(1, 0, 1, 0), 2000, 0.0, "+B", "XYZ", [(1, 0), (0, 5), (0, 7), (0, 9)], vec![]);
        assert_eq!((p.get(I), p.get(R)), (1, 5));
    }

    #[test]
    fn block_arguments() {
        let ptr = [(1, 0), (1, 0), (1, 0), (1, 0)];
        for (a, want) in [("A", I), ("B", I), ("F", I), ("G", R), ("J", R), ("M", R), ("N", W), ("P", W), ("S", W), ("T", F), ("V", F), ("Z", F), ("$", F), ("", F)] {
            let (_, _, _, p, _) = step1(lang(1, 1, 1, 0), 2000, 0.0, &format!("^{a}"), "XYZ", ptr, vec![]);
            let mut s = [1u8; 4];
            s[want] = 0;
            assert_eq!(p.side, s, "^{a}");
        }
        // classic: ^J and ^V are F
        let (_, _, _, p, _) = step1(lang(1, 0, 1, 0), 2000, 0.0, "^J", "XYZ", ptr, vec![]);
        assert_eq!(p.side, [1, 1, 1, 0]);
        // `>`: blocks I R W, and the F block (and a non-letter) mean I
        let ptr = [(1, 0), (1, 1), (1, 2), (0, 7)];
        for (a, want) in [("B", I), ("J", R), ("P", W), ("V", I), ("$", I), ("", I)] {
            let (_, _, _, p, _) = step1(lang(1, 1, 1, 0), 2000, 0.0, &format!(">{a}"), "XYZ", ptr, vec![]);
            assert_eq!((p.side[want], p.pos[want][0]), (0, if want == I { 8 } else { 7 }), ">{a}");
        }
    }

    /// EXACT_P1: P = 1 tests on a draw that rounds to 1.0f32. Off they fail (as the C++), on they
    /// succeed; the same number of draws is taken; tests with P < 1 are unchanged.
    #[test]
    fn exact_p1() {
        let top = 1.0 - 1e-9; // < 1 as f64, 1.0 as f32
        assert!(top < 1.0 && top as f32 == 1.0);
        let run = |exact: bool, own: &str, partner: &str, r: u32, draw: f64| {
            let l = lang(1, 0, 1, 0);
            let tab = Table::for_lang(&l);
            let mut al = Aligner::new();
            let params = ChemParams { maxl: 100, mutate: 0.0, compat_deletion_skip: false, codon: None, translate_stop: false, qsearch: false, exact_p1: exact, pin: [None; 4], pinned: false, wend: false, fend: false, lang: l };
            let mut ctx = Ctx { tab: &tab, al: &mut al, params: &params, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
            let (mut o, mut pa) = (Strand::new(own.as_bytes(), 100), Strand::new(partner.as_bytes(), 100));
            let mut p = Pointers::default();
            p.side = [1, 0, 0, 0];
            p.set(R, r as usize);
            let mut rng = Script(vec![draw], 0);
            exec_step(&mut p, &mut o, &mut pa, &mut ctx, &mut rng, &mut Vec::new());
            assert_eq!(rng.1, 1, "one draw either way");
            (p.get(I), p.side[F], p.get(F))
        };
        // `$BLU` searches the partner for OYH (P = 1); a failed search leaves F on its own side
        assert_eq!(run(false, "$BLU=", "AAOYHAA", 0, top).1, 1);
        assert_eq!(run(true, "$BLU=", "AAOYHAA", 0, top).1, 0);
        assert_eq!(run(false, "$BLU=", "AAOYHAA", 0, 0.5), run(true, "$BLU=", "AAOYHAA", 0, 0.5));
        // `?BLU` with OYH under R (P = 1): passing skips one more symbol
        assert_eq!(run(false, "?BLU=>", "AAOYHAA", 2, top).0, 4);
        assert_eq!(run(true, "?BLU=>", "AAOYHAA", 2, top).0, 5);
        // nothing matching under R: fails on any draw, on or off
        assert_eq!(run(true, "?BLU=>", "AAEEEAA", 2, top).0, 4);
        assert_eq!(run(true, "?BLU=>", "AAEEEAA", 2, 0.9), run(false, "?BLU=>", "AAEEEAA", 2, 0.9));
        assert!(chance(0.4, 0.5, true) && !chance(0.5, 0.5, true) && !chance(0.0, 0.0, true));
    }

    #[test]
    fn label_probabilities() {
        use crate::align::Align;
        let al = |score: f32| Align { score, s1: 0, e1: 3, s2: 0, e2: 3, matches: 3 };
        // x is clamped to 0..1 before any power: no NaN, no value above 1
        for k in [0u8, 2] {
            assert_eq!(lang_search_prob(&al(-2.0), 3, k), 0.0);
            assert_eq!(lang_search_prob(&al(5.0), 3, k), 1.0);
            assert_eq!(lang_label_prob(&al(-2.0), 3, k), 0.0);
            assert_eq!(lang_label_prob(&al(5.0), 3, k), 1.0);
        }
        let x = (1.5f32 / 3.0) as f64;
        assert_eq!(lang_search_prob(&al(1.5), 3, 0), (x * x * x) as f32);
        assert_eq!(lang_search_prob(&al(1.5), 3, 2), x as f32);
        assert_eq!(lang_label_prob(&al(1.5), 3, 0), x.powi(6) as f32);
        assert_eq!(lang_label_prob(&al(1.5), 3, 2), (x * x.sqrt()) as f32);
        assert_eq!(lang_label_prob(&al(2.0), 4, 2), ((0.5f64) * 0.5) as f32);
    }
}
