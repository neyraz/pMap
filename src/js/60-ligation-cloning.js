/* ============================================================
   RESTRICTION–LIGATION AND GOLDEN GATE CLONING
   A sequence is cut with enzymes into fragments; every fragment end is described by its overhang
   (kind 5′ or 3′ or blunt, and the single-stranded bases). Two ends join when they anneal. The assembler
   then finds every circular molecule that can be made from one fragment of each input.
   Works for ordinary enzymes (EcoRI, BamHI, blunt cutters…) and for Type IIS enzymes (BsaI, BsmBI, BbsI, SapI),
   whose cut lies outside the recognition site, so the overhang can be chosen freely in the primer.
   ============================================================ */
const GG_ENZYMES = ['BsaI', 'BsmBI', 'BbsI', 'SapI'];
const isTypeIIS = e => !!e && (e.top > e.site.length || e.bot > e.site.length || e.top < 0 || e.bot < 0);

// text of a (possibly wrapping) stretch [a, b) of a sequence; a and b may lie outside 0..n on a circular sequence
function ligText(seq, circ, a, b) {
  const n = seq.length; if (b <= a || !n) return '';
  if (!circ) return seq.slice(Math.max(0, a), Math.max(0, Math.min(b, n)));
  let out = '', p = mod(a, n), rem = b - a;
  while (rem > 0) { const take = Math.min(rem, n - p); out += seq.substr(p, take); rem -= take; p = 0; }
  return out;
}

/* Cuts a sequence with the named enzymes. Returns { frags, uncut, counts }.
   A fragment: body = the double-stranded part (top strand); Ls/Lk and Rs/Rk = the overhang at its left and right end,
   as the top-strand bases of the single-stranded stretch and its kind ('5', '3' or '0' for blunt). */
function ligDigest(seq, circular, names) {
  const n = seq.length, stub = { seq, circular, _ver: 1 }, sites = findEnzymeSites(stub), half = Math.floor(n / 2);
  const cuts = [];
  for (const nm of names) for (const s of (sites[nm] || [])) {
    const d = mod(s.bcut - s.cut + half, n) - half;               // bottom-strand cut relative to the top-strand cut
    if (!circular && s.cut <= 0) continue;
    cuts.push({ enz: nm, t: s.cut, b: s.cut + d });
  }
  cuts.sort((x, y) => x.t - y.t || x.b - y.b);
  const uq = []; for (const c of cuts) { const l = uq[uq.length - 1]; if (l && l.t === c.t && l.b === c.b) { if (!l.enz.split('/').includes(c.enz)) l.enz += '/' + c.enz; } else uq.push({ ...c }); }
  const counts = {}; names.forEach(nm => counts[nm] = (sites[nm] || []).length);
  const frags = [], warn = [];
  if (!uq.length) return { frags, uncut: true, counts, warn };
  const ends = circular ? uq : [{ enz: 'end', t: 0, b: 0 }, ...uq, { enz: 'end', t: n, b: n }];
  const m = circular ? uq.length : ends.length - 1;
  for (let i = 0; i < m; i++) {
    const L = ends[i]; let R = ends[circular ? (i + 1) % uq.length : i + 1];
    if (circular) { if (uq.length === 1) R = { ...L, t: L.t + n, b: L.b + n }; else if (R.t <= L.t) R = { ...R, t: R.t + n, b: R.b + n }; }
    const lo = Math.max(L.t, L.b), hi = Math.min(R.t, R.b);
    if (hi <= lo) { warn.push(`two cuts (${L.enz} and ${R.enz}) lie too close together to leave a fragment`); continue; }
    const kind = c => c.t < c.b ? '5' : c.t > c.b ? '3' : '0';
    frags.push({
      body: ligText(seq, circular, lo, hi), lo, hi,
      Ls: ligText(seq, circular, Math.min(L.t, L.b), Math.max(L.t, L.b)), Lk: kind(L),
      Rs: ligText(seq, circular, Math.min(R.t, R.b), Math.max(R.t, R.b)), Rk: kind(R),
      left: L.enz, right: R.enz, size: R.t - L.t, flipped: false
    });
  }
  return { frags, uncut: false, counts, warn };
}
const ligFlip = f => ({ ...f, body: revcomp(f.body), Ls: revcomp(f.Rs), Lk: f.Rk, Rs: revcomp(f.Ls), Rk: f.Lk, left: f.right, right: f.left, flipped: !f.flipped });
const ligCompat = (a, b) => a.Rk === b.Lk && a.Rs === b.Ls;        // right end of a joins left end of b
const ohText = (s, k) => k === '0' ? 'blunt' : `${s} (${k}′ overhang)`;

/* Every circular molecule that can be made from the pieces (each used once, in either orientation; piece `anchor` stays forward). */
function ligAssemble(pieces, anchor = 0, limit = 40) {
  const n = pieces.length, out = [], used = new Array(n).fill(false); used[anchor] = true;
  const order = [{ i: anchor, f: pieces[anchor].frag, flip: false }];
  const rec = () => {
    if (out.length >= limit) return;
    if (order.length === n) { if (ligCompat(order[n - 1].f, order[0].f)) out.push(order.map(o => ({ ...o }))); return; }
    const cur = order[order.length - 1].f;
    for (let j = 0; j < n; j++) {
      if (used[j]) continue;
      for (const flip of [false, true]) {
        const g = flip ? ligFlip(pieces[j].frag) : pieces[j].frag;
        if (!ligCompat(cur, g)) continue;
        used[j] = true; order.push({ i: j, f: g, flip }); rec(); order.pop(); used[j] = false;
      }
    }
  };
  rec(); return out;
}
// the molecule as a sequence: body, junction overhang, body, junction … (circular, starting at the anchor's body)
function ligProduct(order, pieces) {
  let seq = ''; const spans = [], junctions = [];
  order.forEach((o, k) => {
    const start = seq.length; seq += o.f.body; spans.push({ i: o.i, flip: o.flip, start, len: o.f.body.length, frag: o.f });
    const js = seq.length; seq += o.f.Rs; junctions.push({ start: js, len: o.f.Rs.length, seq: o.f.Rs, kind: o.f.Rk, from: o.i, to: order[(k + 1) % order.length].i });
  });
  return { seq, spans, junctions };
}
// features of the source files that lie inside each fragment body, moved onto the new molecule
function ligFeatures(prod, pieces) {
  const feats = []; prod.cut = [];                                   // prod.cut: features a cut runs through (they cannot be carried over intact)
  for (const sp of prod.spans) {
    const p = pieces[sp.i], src = p.doc, fr = p.frag; if (!src || !src.features) continue;
    const n = src.seq.length, base = p.srcStart || 0;               // fragment body starts at `fr.lo` inside the piece's own sequence
    const r = { start: mod(base + fr.lo, n), len: fr.hi - fr.lo };
    for (const f of src.features) {
      if (f.type === 'source') continue;
      const d = mod(f.start - r.start, n), inside = d + f.len <= r.len, touches = d < r.len || mod(r.start - f.start, n) < f.len;
      if (touches && !inside) prod.cut.push(f.name || f.type);
    }
    const ann = annotationsInRange(src, r);
    ann.features.forEach(f => {
      if (f.type === 'source') return;
      if (sp.flip) { f.start = r.len - f.start - f.len; f.strand = -f.strand || 0; flipSegments(f); }
      f.start += sp.start; f.id = uid(); feats.push(mkFeature(f));
    });
  }
  return feats;
}
// restriction sites of the used enzymes found in a molecule, and which of them sit on a junction
function ligSiteReport(seq, names, junctions) {
  const stub = { seq, circular: true, _ver: 1 }, s = findEnzymeSites(stub), out = { total: {}, atJunction: [], elsewhere: {} };
  for (const nm of names) {
    out.total[nm] = (s[nm] || []).length;
    for (const x of (s[nm] || [])) {
      const hit = junctions.find(j => { const a = j.start - 1, b = j.start + j.len + 1; const e1 = x.pos, e2 = x.pos + x.len; for (let sh of [0, -seq.length, seq.length]) if (e1 + sh < b && e2 + sh > a) return true; return false; });
      if (hit) out.atJunction.push({ enz: nm, at: hit.start }); else out.elsewhere[nm] = (out.elsewhere[nm] || 0) + 1;
    }
  }
  return out;
}

/* ---- overhang rules for Golden Gate ---- */
const hamming = (a, b) => { let d = 0; for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) d++; return d; };
function ggOverhangCheck(list) {           // list: [{ name, oh }]; returns [{ level: 'error' | 'warn', msg }]
  const out = [], L = list.filter(x => x.oh);
  L.forEach((x, i) => {
    if (revcomp(x.oh) === x.oh) out.push({ level: 'error', msg: `${x.name}: ${x.oh} reads the same on both strands, so the part can join itself and in either orientation.` });
    if (/^(.)\1+$/.test(x.oh)) out.push({ level: 'warn', msg: `${x.name}: ${x.oh} is one base repeated; such overhangs are prone to mispairing.` });
    for (let j = i + 1; j < L.length; j++) {
      const y = L[j];
      if (x.oh.length !== y.oh.length) { out.push({ level: 'error', msg: `${x.name} (${x.oh.length} nt) and ${y.name} (${y.oh.length} nt) differ in length.` }); continue; }
      if (x.oh === y.oh) out.push({ level: 'error', msg: `${x.name} and ${y.name} have the same overhang ${x.oh}: pieces cannot be told apart.` });
      else if (x.oh === revcomp(y.oh)) out.push({ level: 'error', msg: `${x.name} (${x.oh}) is the reverse complement of ${y.name} (${y.oh}): the two would pair with each other.` });
      else {
        const d = Math.min(hamming(x.oh, y.oh), hamming(x.oh, revcomp(y.oh)));
        if (d <= 1) out.push({ level: 'warn', msg: `${x.name} (${x.oh}) and ${y.name} (${y.oh}) differ by one base; the ligase can join them by mistake.` });
      }
    }
  });
  return out;
}
// k overhangs of the given length that pass the rules above, avoiding those already in use. A rule of thumb, not a measured fidelity.
function ggSuggestOverhangs(k, len = 4, fixed = []) {
  const all = []; const B = 'ACGT';
  const gen = (s) => { if (s.length === len) { all.push(s); return; } for (const b of B) gen(s + b); }; gen('');
  const ok = s => s !== revcomp(s) && !/(.)\1\1/.test(s) && (s.match(/[GC]/g) || []).length >= Math.floor(len / 4) && (s.match(/[GC]/g) || []).length <= len - Math.floor(len / 4) - (len > 3 ? 0 : 1) + 1;
  const pick = fixed.slice(); const out = [];
  for (const s of all.filter(ok)) {
    if (out.length >= k) break;
    if (pick.every(x => x.length !== s.length || (hamming(x, s) >= 2 && hamming(x, revcomp(s)) >= 2 && x !== revcomp(s)))) { pick.push(s); out.push(s); }
  }
  return out;
}

/* ---- primers ---- */
const ligConcrete = site => site.replace(/[^ACGT]/g, c => ({ R: 'A', Y: 'C', K: 'G', M: 'A', S: 'C', W: 'A', B: 'C', D: 'A', H: 'A', V: 'A', N: 'A' }[c] || 'A'));
// Golden Gate primers for one part: clamp + site + spacer + overhang + annealing part
function ggPrimers(partSeq, enzName, ohL, ohR, o = {}) {
  const e = ENZ_BY_NAME[enzName]; if (!e || !isTypeIIS(e)) return { err: enzName + ' is not a Type IIS enzyme' };
  const spacer = e.top - e.site.length, ohLen = e.bot - e.top;
  if (spacer < 0 || ohLen <= 0) return { err: enzName + ' cuts on the other side of its site; pMap designs primers for enzymes that cut downstream of the site' };
  if (ohL.length !== ohLen || ohR.length !== ohLen) return { err: `${enzName} leaves ${ohLen}-nt overhangs` };
  const clamp = o.clamp ?? 'ATACAT', sp = 'A'.repeat(spacer), tm = o.tm || 60;
  const af = asmAnneal(partSeq, 1, tm), ar = asmAnneal(partSeq, -1, tm);
  const fT = clamp + e.site + sp + ohL, rT = clamp + e.site + sp + revcomp(ohR);
  return { fwd: { seq: fT + af.seq, tail: fT, ann: af.seq, tm: af.tm }, rev: { seq: rT + ar.seq, tail: rT, ann: ar.seq, tm: ar.tm }, spacer, ohLen };
}
// primers that add the sites of two ordinary enzymes to an insert
function rePrimers(insSeq, enzL, enzR, o = {}) {
  const a = ENZ_BY_NAME[enzL], b = ENZ_BY_NAME[enzR || enzL]; if (!a || !b) return { err: 'choose the enzymes' };
  if (isTypeIIS(a) || isTypeIIS(b)) return { err: 'Type IIS enzymes: use the Golden Gate tab' };
  const clamp = o.clamp ?? 'ATACAT', tm = o.tm || 60;
  const af = asmAnneal(insSeq, 1, tm), ar = asmAnneal(insSeq, -1, tm);
  const fT = clamp + ligConcrete(a.site), rT = clamp + revcomp(ligConcrete(b.site));
  return { fwd: { seq: fT + af.seq, tail: fT, ann: af.seq, tm: af.tm }, rev: { seq: rT + ar.seq, tail: rT, ann: ar.seq, tm: ar.tm } };
}

/* ---- the whole job: inputs in, products and diagnostics out ----
   inputs: [{ name, seq, circular, doc, srcStart, enzymes: [names], role }]  (role 'vector' is the anchor; the first input if none) */
function ligJob(inputs, o = {}) {
  const names = [...new Set(inputs.flatMap(x => x.enzymes))];
  const digs = inputs.map(x => ligDigest(x.seq, x.circular, x.enzymes));
  const issues = [];
  inputs.forEach((x, i) => {
    const d = digs[i];
    d.warn.forEach(w => issues.push({ level: 'warn', msg: `${x.name}: ${w}` }));
    if (d.uncut) issues.push({ level: 'error', msg: `${x.name} has no site for ${x.enzymes.join(' or ')}.` });
    x.enzymes.forEach(nm => { const c = d.counts[nm]; if (c === 0 && !d.uncut) issues.push({ level: 'error', msg: `${x.name} has no ${nm} site.` }); });
  });
  if (digs.some(d => d.uncut)) return { issues, inputs, digs, products: [], diag: [], names, recut: 0 };
  const gg = o.mode === 'gg';
  // Golden Gate: a part or destination should carry exactly two sites; more means the enzyme also cuts inside it
  if (gg) inputs.forEach((x, i) => x.enzymes.forEach(nm => { const c = digs[i].counts[nm]; if (c > 2) issues.push({ level: 'warn', msg: `${x.name} has ${c} ${nm} sites. Only two are meant to be there (the flanking ones); any further site cuts the DNA in the middle.` }); }));
  // which pieces of each input may take part:
  //  - a linear molecule's two end pieces (they still carry an uncut end) are left out when there are inner pieces, as a cleaned-up digest would lose them
  //  - a vector cut into several pieces uses its largest piece, unless the caller names one (x.pick = index) or asks for all of them
  const cand = digs.map((d, i) => {
    const x = inputs[i]; let fr = d.frags.map((f, k) => ({ f, k }));
    if (typeof x.pick === 'number') return fr.filter(c => c.k === x.pick);
    if (!x.circular && fr.length >= 3) fr = fr.filter(c => c.f.left !== 'end' && c.f.right !== 'end');
    if (x.role === 'vector' && !gg && x.pick !== 'all' && fr.length > 1) fr = [fr.reduce((a, c) => c.f.size > a.f.size ? c : a)];
    return fr;
  });
  const products = []; let tried = 0;
  const pick = (i, chosen) => {
    if (tried > 4000 || products.length >= 40) return;
    if (i === inputs.length) {
      tried++;
      const pcs = chosen.map((c, j) => ({ ...inputs[j], frag: c.f, fragIdx: c.k, inputIdx: j }));
      const anchor = Math.max(0, inputs.findIndex(x => x.role === 'vector'));
      for (const ord of ligAssemble(pcs, anchor, 8)) {
        const pr = ligProduct(ord, pcs); products.push({ ...pr, order: ord, pieces: pcs });
      }
      return;
    }
    for (const c of cand[i]) pick(i + 1, [...chosen, c]);
  };
  pick(0, []);
  // checks that matter to the bench
  products.forEach(p => {
    p.sites = ligSiteReport(p.seq, names, p.junctions);
    p.stable = names.every(nm => !p.sites.total[nm]);                 // no site left: a one-pot Golden Gate reaction cannot cut it again
  });
  let recut = 0;
  if (gg) for (let i = products.length - 1; i >= 0; i--) if (!products[i].stable) { products.splice(i, 1); recut++; }
  products.forEach(p => { p.features = ligFeatures(p, p.pieces); });
  // ends that nothing in the reaction can join: tells the person what is wrong when there is no product
  const diag = [];
  if (!products.length) {
    const ends = []; digs.forEach((d, i) => d.frags.forEach((f, k) => { ends.push({ i, k, side: 'L', s: f.Ls, kd: f.Lk, f }); ends.push({ i, k, side: 'R', s: f.Rs, kd: f.Rk, f }); }));
    inputs.forEach((x, i) => digs[i].frags.forEach((f, k) => {
      if (f.body.length < 20) return;
      for (const side of ['L', 'R']) {
        const e = side === 'L' ? { s: f.Ls, kd: f.Lk } : { s: f.Rs, kd: f.Rk };
        const partner = ends.some(q => q.i !== i && ((q.side !== side && q.kd === e.kd && q.s === e.s) || (q.side === side && q.kd === e.kd && q.s === revcomp(e.s))));
        if (!partner) diag.push(`${x.name}: ${side === 'L' ? 'left' : 'right'} end of the ${f.size} bp fragment (${f.left}…${f.right}) has ${ohText(e.s, e.kd)}, and no other fragment has a matching end.`);
      }
    }));
  }
  if (!products.length) issues.push({ level: 'error', msg: recut ? `The only circles that can form still contain a ${names.join('/')} site, so the enzyme would cut them again. Check the orientation of the sites in the parts and the destination.` : 'No circular molecule can be made from one fragment of each file.' });
  return { issues, inputs, digs, products, diag, names, recut };
}
