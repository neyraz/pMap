/* ============================================================
   BIO TOOLS: restriction enzymes, digest, Tm, primer design,
   primer binding, sequence search, ORFs, feature library scan
   ============================================================ */
// Recognition sites. "^" marks top-strand cut of palindromic sites; (a/b) = Type IIS cut distances after the site.
const ENZ_DEF = `AatII GACGT^C|Acc65I G^GTACC|AccI GT^MKAC|AclI AA^CGTT|AfeI AGC^GCT|AflII C^TTAAG|AgeI A^CCGGT|AhdI GACNNN^NNGTC|AleI CACNN^NNGTG|AluI AG^CT|AlwNI CAGNNN^CTG|ApaI GGGCC^C|ApaLI G^TGCAC|AscI GG^CGCGCC|AseI AT^TAAT|AsiSI GCGAT^CGC|AvaI C^YCGRG|AvrII C^CTAGG|BaeGI GKGCM^C|BamHI G^GATCC|BanII GRGCY^C|BbsI GAAGAC(2/6)|BbvCI CC^TCAGC|BclI T^GATCA|BglI GCCNNNN^NGGC|BglII A^GATCT|BlpI GC^TNAGC|BmtI GCTAG^C|BsaAI YAC^GTR|BsaBI GATNN^NNATC|BsaI GGTCTC(1/5)|BseRI GAGGAG(10/8)|BsiWI C^GTACG|BsmBI CGTCTC(1/5)|BsmI GAATGC(1/-1)|BspEI T^CCGGA|BspHI T^CATGA|BspQI GCTCTTC(1/4)|BsrBI CCGCTC(-3/-3)|BsrGI T^GTACA|BssHII G^CGCGC|BstBI TT^CGAA|BstEII G^GTNACC|BstXI CCANNNNN^NTGG|BstZ17I GTA^TAC|Bsu36I CC^TNAGG|BtgI C^CRYGG|BtsI GCAGTG(2/0)|ClaI AT^CGAT|DpnII ^GATC|DraI TTT^AAA|DraIII CACNNN^GTG|EagI C^GGCCG|EarI CTCTTC(1/4)|EcoNI CCTNN^NNNAGG|EcoO109I RG^GNCCY|EcoRI G^AATTC|EcoRV GAT^ATC|Esp3I CGTCTC(1/5)|FseI GGCCGG^CC|FspI TGC^GCA|HaeIII GG^CC|HhaI GCG^C|HincII GTY^RAC|HindIII A^AGCTT|HpaI GTT^AAC|KasI G^GCGCC|KpnI GGTAC^C|MfeI C^AATTG|MluI A^CGCGT|MscI TGG^CCA|MseI T^TAA|MspI C^CGG|NaeI GCC^GGC|NarI GG^CGCC|NcoI C^CATGG|NdeI CA^TATG|NheI G^CTAGC|NlaIII CATG^|NotI GC^GGCCGC|NruI TCG^CGA|NsiI ATGCA^T|PacI TTAAT^TAA|PaqCI CACCTGC(4/8)|PciI A^CATGT|PflMI CCANNNN^NTGG|PmeI GTTT^AAAC|PmlI CAC^GTG|PpuMI RG^GWCCY|PshAI GACNN^NNGTC|PsiI TTA^TAA|PspOMI G^GGCCC|PstI CTGCA^G|PvuI CGAT^CG|PvuII CAG^CTG|RsaI GT^AC|RsrII CG^GWCCG|SacI GAGCT^C|SacII CCGC^GG|SalI G^TCGAC|SapI GCTCTTC(1/4)|SbfI CCTGCA^GG|ScaI AGT^ACT|SfiI GGCCNNNN^NGGCC|SfoI GGC^GCC|SgrAI CR^CCGGYG|SmaI CCC^GGG|SnaBI TAC^GTA|SpeI A^CTAGT|SphI GCATG^C|SrfI GCCC^GGGC|SspI AAT^ATT|StuI AGG^CCT|SwaI ATTT^AAAT|TaqI T^CGA|Tth111I GACN^NNGTC|XbaI T^CTAGA|XcmI CCANNNNN^NNNNTGG|XhoI C^TCGAG|XmaI C^CCGGG|XmnI GAANN^NNTTC|ZraI GAC^GTC`;
const ENZYMES = ENZ_DEF.split('|').map(s => {
  const [name, def] = s.split(' '); let site, top, bot;
  const m = def.match(/^([A-Z]+)\((-?\d+)\/(-?\d+)\)$/);
  if (m) { site = m[1]; top = site.length + +m[2]; bot = site.length + +m[3]; }
  else { const i = def.indexOf('^'); site = def.replace('^', ''); top = i; bot = site.length - i; }
  const rc = revcomp(site); const pal = rc === site;
  return { name, site, top, bot, pal, re: new RegExp(iupacPattern(site), 'g'), rre: pal ? null : new RegExp(iupacPattern(rc), 'g'), overhang: top - bot };
});
const ENZ_BY_NAME = Object.fromEntries(ENZYMES.map(e => [e.name, e]));
const MAX_ENZ_REACH = 20;

function docCache(doc) { if (!doc._cache || doc._cache.ver !== doc._ver) doc._cache = { ver: doc._ver }; return doc._cache; }

function findEnzymeSites(doc) {
  const c = docCache(doc); if (c.enz) return c.enz;
  const s = doc.seq, n = s.length; const res = {};
  const hay = doc.circular ? s + s.slice(0, Math.min(MAX_ENZ_REACH, n)) : s;
  for (const e of ENZYMES) {
    const sites = [];
    const scan = (re, strand) => {
      re.lastIndex = 0; let m;
      while ((m = re.exec(hay))) {
        const p = m.index; re.lastIndex = p + 1; if (p >= n) break;
        const L = e.site.length;
        let cut = strand === 1 ? p + e.top : p + L - e.bot;
        let bcut = strand === 1 ? p + e.bot : p + L - e.top;
        if (!doc.circular && (cut < 0 || cut > n || bcut < 0 || bcut > n)) continue;
        sites.push({ enz: e.name, pos: p, len: L, strand, cut: mod(cut, n || 1), bcut: mod(bcut, n || 1) });
      }
    };
    scan(e.re, 1); if (e.rre) scan(e.rre, -1);
    res[e.name] = sites;
  }
  c.enz = res; return res;
}
function shownEnzymes(doc, settings) {
  const sites = findEnzymeSites(doc);
  const f = settings.enzFilter || 'unique6';
  if (f === 'chosen') return (doc.enzymes || []).filter(nm => sites[nm]);
  return ENZYMES.filter(e => {
    const k = sites[e.name].length; const six = e.site.replace(/N/g, '').length >= 6;
    if (f === 'unique6') return k === 1 && six;
    if (f === 'unique') return k === 1;
    if (f === 'two') return k >= 1 && k <= 2 && six;
    if (f === 'all') return k > 0;
    return false;
  }).map(e => e.name);
}
function digest(doc, names) {
  const sites = findEnzymeSites(doc); const n = doc.seq.length;
  const cuts = [];
  names.forEach(nm => (sites[nm] || []).forEach(s => cuts.push({ pos: s.cut, enz: nm })));
  cuts.sort((a, b) => a.pos - b.pos);
  const uniq = []; cuts.forEach(c => { const last = uniq[uniq.length - 1]; if (last && last.pos === c.pos) last.enz += '/' + c.enz; else uniq.push({ ...c }); });
  const frags = [];
  if (!uniq.length) return [{ start: 0, len: n, left: doc.circular ? 'uncut (circular)' : 'end', right: doc.circular ? '' : 'end', uncut: true }];
  if (doc.circular) {
    for (let i = 0; i < uniq.length; i++) {
      const a = uniq[i], b = uniq[(i + 1) % uniq.length];
      const len = i + 1 < uniq.length ? b.pos - a.pos : n - a.pos + b.pos;
      frags.push({ start: a.pos, len: len || n, left: a.enz, right: b.enz });
    }
  } else {
    let prev = { pos: 0, enz: 'end' };
    for (const c of uniq) { if (c.pos > prev.pos) frags.push({ start: prev.pos, len: c.pos - prev.pos, left: prev.enz, right: c.enz }); prev = c; }
    if (n > prev.pos) frags.push({ start: prev.pos, len: n - prev.pos, left: prev.enz, right: 'end' });
  }
  return frags.sort((a, b) => b.len - a.len);
}
const LADDERS = {
  '1 kb Plus': [10002, 8001, 6001, 5001, 4001, 3001, 2001, 1500, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100],
  '1 kb': [10002, 8001, 6001, 5001, 4001, 3001, 2000, 1500, 1000, 517, 500],
  '100 bp': [1517, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100],
  'λ HindIII': [23130, 9416, 6557, 4361, 2322, 2027, 564, 125]
};

/* ---------- Tm, hairpins and dimers ----------
   pMap uses Primer Forge's engine (pfint.js): SantaLucia 1998 unified nearest-neighbour Tm, also for short and
   self-complementary oligos, with the salt model chosen in the Primers tab (SantaLucia 1998 + von Ahsen Mg²⁺, Owczarzy
   2004/2008 or Schildkraut-Lifson) and DMSO/formamide corrections, and hairpin/dimer ΔG at 37 °C from a fold that allows
   bulges and internal loops. Results match Primer3 for ordinary primers. The simple versions (…Basic) are only used if
   Primer Forge could not start. */
const NN = { AA: [-7.9, -22.2], TT: [-7.9, -22.2], AT: [-7.2, -20.4], TA: [-7.2, -21.3], CA: [-8.5, -22.7], TG: [-8.5, -22.7], GT: [-8.4, -22.4], AC: [-8.4, -22.4], CT: [-7.8, -21.0], AG: [-7.8, -21.0], GA: [-8.2, -22.2], TC: [-8.2, -22.2], CG: [-10.6, -27.2], GC: [-9.8, -24.4], GG: [-8.0, -19.9], CC: [-8.0, -19.9] };
const TM_DEFAULTS = { na: 50, mg: 0, dntp: 0, oligo: 500, salt: 'SL98', dmso: 0, fmd: 0 }; // dntp: all four together (mM)
function tmCond(o) {
  const P = { ...TM_DEFAULTS, ...o }, pos = (v, d) => { v = +v; return isFinite(v) && v >= 0 ? v : d; };
  return { mono: pos(P.na, 50), mg: pos(P.mg, 0), dntp: pos(P.dntp, 0), oligo: Math.max(0.001, pos(P.oligo, 500)), salt: P.salt || 'SL98', dmso: pos(P.dmso, 0), fmd: pos(P.fmd, 0) };
}
function tmNN(seq, o = {}) {
  const s = String(seq || '').toUpperCase().replace(/[^ACGT]/g, ''); if (s.length < 2) return 0;
  const E = pfEngine(); if (!E) return tmBasic(s, o);
  const c = tmCond(o); return E.calcTm(s, c.mono / 1000, c.oligo, c.mg / 1000, c.dntp / 1000, c);
}
const FOLD_CACHE = new Map();
function foldGet(key, make) { let r = FOLD_CACHE.get(key); if (!r) { if (FOLD_CACHE.size > 4000) FOLD_CACHE.clear(); r = make(); FOLD_CACHE.set(key, r); } return r; }
const foldKey = (k, a, b, c) => `${k}|${a}|${b}|${c.mono},${c.mg},${c.dntp}`;
// most stable hairpin: { dG (kcal/mol, 0 = none), stem (bp), is3 (the 3′ end is in the stem) }
function hairpin(seq, o) {
  const s = String(seq || '').toUpperCase(), E = pfEngine(); if (!E) return hairpinBasic(s);
  const c = tmCond(o || state.settings.tm);
  return foldGet(foldKey('h', s, '', c), () => { const b = E.hairpinFold(s, c, { maxLoop: 12, maxList: 0 }).best; return { dG: b && b.dG < 0 ? b.dG : 0, stem: b ? b.pairs.length : 0, is3: E.hpIs3(b, s.length) }; });
}
// most stable dimer of a with b (both 5′→3′): { dG, dG3 (most stable one that pairs a 3′ end), len (bp), three (the most stable one pairs a 3′ end) }
function bestDuplex(a, b, o) {
  a = String(a || '').toUpperCase(); b = String(b || '').toUpperCase(); const E = pfEngine(); if (!E) return bestDuplexBasic(a, b);
  const c = tmCond(o || state.settings.tm);
  return foldGet(foldKey('d', a, b, c), () => {
    const x = E.dimerFold(a, b, c, { maxLoop: 8, maxList: 0 }), xr = a === b ? x : E.dimerFold(b, a, c, { maxLoop: 8, maxList: 0 });
    const dG = x.best && x.best.dG < 0 ? x.best.dG : 0, dG3 = Math.min(0, x.end3 ? x.end3.dG : 0, xr.end3 ? xr.end3.dG : 0);
    return { dG, dG3, len: x.best ? x.best.pairs.length : 0, three: dG3 < 0 && dG3 <= dG + 0.01 };
  });
}
// Primer Forge's limits (PREMIER Biosoft guidelines): a hairpin is a problem below −3 kcal/mol (−2 if it holds the 3′ end), a dimer below −6 (−5 at a 3′ end)
const hairpinRisk = h => h.dG < (h.is3 ? -2 : -3), dimerRisk = d => d.dG < -6 || d.dG3 < -5;
function primerStats(seq, o) {
  const s = seq.toUpperCase(); const gc = gcPct(s); const tm = tmNN(s, o);
  const end5 = s.slice(-5); const clamp = (end5.match(/[GC]/g) || []).length;
  const runs = (s.match(/(A{5,}|C{5,}|G{5,}|T{5,})/g) || []).length;
  const repeats = /(AT|TA|GC|CG|AC|CA|AG|GA|TC|CT|GT|TG){4,}/.test(s);
  const hp = hairpin(s, o), sd = bestDuplex(s, s, o);
  const warn = [];
  if (gc < 35 || gc > 65) warn.push(`GC ${gc.toFixed(0)}%`);
  if (clamp === 0) warn.push('no GC clamp'); if (clamp > 3) warn.push('3′ end GC-rich');
  if (runs) warn.push('base runs'); if (repeats) warn.push('dinucleotide repeats');
  if (hairpinRisk(hp)) warn.push(`hairpin ${hp.dG.toFixed(1)}`);
  if (dimerRisk(sd)) warn.push(`self-dimer ${sd.dG.toFixed(1)}`);
  const E = PF.api; let mw = 0;
  if (E && /^[ACGT]+$/.test(s)) mw = E.oligoMW(s); else { for (const c of s) mw += { A: 313.21, C: 289.18, G: 329.21, T: 304.2 }[c] || 308; mw -= 61.96; }
  return { len: s.length, gc, tm, clamp, hairpin: hp, selfDimer: sd, warn, mw };
}
/* fallbacks */
function tmBasic(s, o) {
  const P = { ...TM_DEFAULTS, ...o }; const N = s.length;
  if (N < 14) { let at = 0, gc = 0; for (const c of s) (c === 'G' || c === 'C') ? gc++ : at++; return 2 * at + 4 * gc; }
  let dH = 0, dS = 0;
  for (let i = 0; i < N - 1; i++) { const v = NN[s.substr(i, 2)]; if (v) { dH += v[0]; dS += v[1]; } }
  for (const c of [s[0], s[N - 1]]) { if (c === 'G' || c === 'C') { dH += 0.1; dS += -2.8; } else { dH += 2.3; dS += 4.1; } }
  const naEq = (P.na + 120 * Math.sqrt(Math.max(P.mg - P.dntp, 0))) / 1000;
  dS += 0.368 * (N - 1) * Math.log(naEq);
  return (dH * 1000) / (dS + 1.987 * Math.log(P.oligo * 1e-9 / 4)) - 273.15 - 0.75 * (P.dmso || 0);
}
function dGnn(pair) { const v = NN[pair]; return v ? v[0] - 310.15 * v[1] / 1000 : 0; }
const isComp = (a, b) => COMP[a] === b && a !== 'N';
function bestDuplexBasic(a, b) {
  const B = b.split('').reverse().join(''); let best = { dG: 0, dG3: 0, len: 0, three: false };
  for (let off = -(B.length - 1); off < a.length; off++) {
    let run = 0, dG = 0;
    for (let i = Math.max(0, off); i < Math.min(a.length, off + B.length); i++) {
      const j = i - off;
      if (isComp(a[i], B[j])) {
        if (run > 0) dG += dGnn(a[i - 1] + a[i]); run++;
        const three = i >= a.length - 2 || j <= 1;
        if (run >= 3 && dG < best.dG) best = { ...best, dG, len: run, three };
        if (run >= 3 && three && dG < best.dG3) best.dG3 = dG;
      } else { run = 0; dG = 0; }
    }
  }
  return best;
}
const LOOP_DG = { 3: 3.5, 4: 3.5, 5: 3.3, 6: 4.0, 7: 4.2, 8: 4.3, 9: 4.5 };
function hairpinBasic(s) {
  let best = { dG: 0, stem: 0, is3: false }; const N = s.length;
  for (let i = 0; i < N; i++) for (let j = N - 1; j > i + 6; j--) {
    let k = 0, dG = 0;
    while (i + k < j - k - 3 && isComp(s[i + k], s[j - k])) { if (k > 0) dG += dGnn(s[i + k - 1] + s[i + k]); k++; }
    if (k >= 3) { const loop = (j - k) - (i + k) + 1; const tot = dG + (LOOP_DG[loop] || 4.5 + 0.1 * (loop - 9)); if (tot < best.dG) best = { dG: tot, stem: k, is3: j >= N - 2 }; }
  }
  return best;
}

/* ---------- primer binding sites ---------- */
function primerSites(doc, pseq, minAnneal) {
  minAnneal = minAnneal || state.settings.minAnneal || 15;
  const c = docCache(doc); c.psites = c.psites || {}; const key = pseq + '|' + minAnneal;
  if (c.psites[key]) return c.psites[key];
  const s = doc.seq, n = s.length, P = pseq.toUpperCase(), L = P.length; const out = [];
  if (L < minAnneal || !n) return (c.psites[key] = out);
  const hay = doc.circular ? s + s.slice(0, Math.min(L, n)) : s;
  const core = P.slice(L - minAnneal); // 3' end
  // forward sites: find the 3' core, then extend towards the primer's 5' end (across the origin of a circular sequence)
  let i = hay.indexOf(core);
  while (i !== -1 && i < n) {
    let k = minAnneal;
    if (doc.circular) while (k < L && k < n && s[mod(i + minAnneal - k - 1, n)] === P[L - k - 1]) k++;
    else while (k < L && i + minAnneal - k - 1 >= 0 && s[i + minAnneal - k - 1] === P[L - k - 1]) k++;
    out.push({ start: mod(i + minAnneal - k, n), len: k, strand: 1, full: k === L });
    i = hay.indexOf(core, i + 1);
  }
  const rc = revcomp(P); const rcore = rc.slice(0, minAnneal);
  i = hay.indexOf(rcore);
  while (i !== -1) {
    if (i >= n) break;
    let k = minAnneal; while (k < L && i + k < hay.length && hay[i + k] === rc[k]) k++;
    out.push({ start: i, len: k, strand: -1, full: k === L });
    i = hay.indexOf(rcore, i + 1);
  }
  const seen = new Set();
  return (c.psites[key] = out.filter(x => { const kk = x.start + ':' + x.strand; if (seen.has(kk)) return false; seen.add(kk); return true; }));
}
function primerSitesAll(doc) { const out = []; for (const p of doc.primers) for (const site of primerSites(doc, p.seq)) out.push({ p, site }); return out; }

function simulatePCR(doc, pf, pr) {
  const n = doc.seq.length;
  const fs = primerSites(doc, pf.seq).filter(s => s.strand === 1), rs = primerSites(doc, pr.seq).filter(s => s.strand === -1);
  const fs2 = primerSites(doc, pr.seq).filter(s => s.strand === 1), rs2 = primerSites(doc, pf.seq).filter(s => s.strand === -1);
  let A = fs, B = rs, P1 = pf, P2 = pr;
  if (!(A.length && B.length) && fs2.length && rs2.length) { A = fs2; B = rs2; P1 = pr; P2 = pf; }
  if (!A.length || !B.length) return null;
  let best = null;
  for (const a of A) for (const b of B) {
    let span = b.start + b.len - a.start; if (span <= 0) { if (!doc.circular) continue; span += n; }
    if (!best || span < best.span) best = { a, b, span };
  }
  if (!best) return null;
  const tailF = P1.seq.slice(0, P1.seq.length - best.a.len), tailR = P2.seq.slice(0, P2.seq.length - best.b.len);
  const inner = subseq(doc, best.a.start, best.span);
  const product = tailF.toUpperCase() + inner + revcomp(tailR.toUpperCase());
  const region = { start: best.a.start, len: best.span };
  return { product, region, offset: tailF.length, p1: P1, p2: P2 };
}

/* ---------- search ---------- */
function searchDNA(doc, query, mism = 0, indels = false, maxHits = 2000) {
  const q = cleanSeq(query); const out = []; if (!q || !doc.seq) return out;
  const n = doc.seq.length, m = q.length;
  const hay = doc.circular ? doc.seq + doc.seq.slice(0, Math.min(m + mism, n)) : doc.seq;
  const run = (Q, strand) => {
    if (!indels) {
      const plain = !/[^ACGT]/.test(Q);
      if (mism === 0 && plain) { let i = hay.indexOf(Q); while (i !== -1 && i < n && out.length < maxHits) { out.push({ start: i, len: m, strand, mm: 0 }); i = hay.indexOf(Q, i + 1); } return; }
      for (let i = 0; i < n && i + m <= hay.length; i++) {
        let mm = 0; for (let j = 0; j < m; j++) { if (!baseMatch(Q[j], hay[i + j])) { if (++mm > mism) break; } }
        if (mm <= mism) { out.push({ start: i, len: m, strand, mm }); if (out.length >= maxHits) return; }
      }
    } else { // Sellers semi-global edit distance
      let col = new Int32Array(m + 1); for (let j = 0; j <= m; j++) col[j] = j;
      let lastEnd = -10;
      for (let i = 0; i < hay.length; i++) {
        let prevDiag = col[0]; col[0] = 0; const t = hay[i];
        for (let j = 1; j <= m; j++) { const tmp = col[j]; const cost = baseMatch(Q[j - 1], t) ? 0 : 1; col[j] = Math.min(prevDiag + cost, col[j] + 1, col[j - 1] + 1); prevDiag = tmp; }
        if (col[m] <= mism) {
          const end = i + 1; const st = Math.max(0, end - m);
          if (end - lastEnd > 1 || !out.length) { if (st < n) out.push({ start: st, len: Math.min(m, end - st), strand, mm: col[m], end }); }
          else { const last = out[out.length - 1]; if (last && col[m] < last.mm) { last.mm = col[m]; last.start = st; last.len = Math.min(m, end - st); } }
          lastEnd = end; if (out.length >= maxHits) return;
        }
      }
    }
  };
  run(q, 1); const rc = revcomp(q); if (rc !== q) run(rc, -1);
  return out;
}
function searchProtein(doc, query, maxHits = 500) {
  const q = query.toUpperCase().replace(/[^A-Z*]/g, ''); const out = []; if (!q) return out;
  const n = doc.seq.length; const s = doc.circular ? doc.seq + doc.seq.slice(0, q.length * 3 + 2) : doc.seq;
  const re = new RegExp(q.replace(/X/g, '.').replace(/\*/g, '\\*'), 'g'); const rs = revcomp(s);
  for (let fr = 0; fr < 3; fr++) {
    const p = translate(s.slice(fr)); let m; re.lastIndex = 0;
    while ((m = re.exec(p))) { const st = fr + m.index * 3; if (st < n) out.push({ start: st, len: q.length * 3, strand: 1, mm: 0, frame: '+' + (st % 3 + 1) }); re.lastIndex = m.index + 1; if (out.length > maxHits) return out; }
    const pr = translate(rs.slice(fr)); re.lastIndex = 0;
    // reverse frames are counted from the 3′ end of the sequence itself (not of the copy extended across the origin)
    while ((m = re.exec(pr))) { const endRc = fr + m.index * 3 + q.length * 3; const st = s.length - endRc; if (st >= 0 && st < n) out.push({ start: st, len: q.length * 3, strand: -1, mm: 0, frame: '−' + (mod(n - st - q.length * 3, 3) + 1) }); re.lastIndex = m.index + 1; if (out.length > maxHits) return out; }
  }
  return out;
}

/* ---------- ORFs ---------- */
function findORFs(doc, minAA) {
  const c = docCache(doc); if (c.orfs && c.orfsMin === minAA) return c.orfs;
  const s = doc.seq, n = s.length, out = [];
  const scan = (str, strand) => {
    const N = str.length;
    for (let fr = 0; fr < 3; fr++) {
      let start = -1;
      for (let i = fr; i + 2 < N; i += 3) {
        const aa = codonAA(str.substr(i, 3));
        if (start < 0 && aa === 'M') start = i;
        else if (start >= 0 && aa === '*') {
          const len = i + 3 - start;
          if (len / 3 - 1 >= minAA) {
            if (strand === 1) out.push({ start: start % n, len, strand: 1 }); else out.push({ start: mod(N - (start + len), n), len, strand: -1 });
          }
          start = -1;
        }
      }
    }
  };
  if (n) { const str = doc.circular ? s + s.slice(0, Math.min(n, 6000)) : s; scan(str, 1); scan(revcomp(str), -1); }
  // one ORF per stop codon, the longest: on a circular sequence the same stop is also reached from an internal ATG after the origin
  out.sort((a, b) => b.len - a.len);
  const seen = new Set(); const uniq = out.filter(o => { const k = (o.strand === 1 ? mod(o.start + o.len, n) : o.start) + ':' + o.strand; if (seen.has(k) || o.len > n) return false; seen.add(k); return true; });
  c.orfs = uniq; c.orfsMin = minAA; return uniq;
}

/* ---------- feature library ---------- */
function scanLibrary(doc, lib, maxMismatchPct) {
  const out = []; const n = doc.seq.length; if (!n) return out;
  for (const e of lib) {
    const q = cleanSeq(e.seq); if (q.length < 8 || q.length > n) continue;
    const mm = Math.floor(q.length * (maxMismatchPct / 100));
    let hits;
    if (mm === 0 || q.length > 3000) hits = findExact(doc, q, 50);
    else { // seeded search: exact 12-mer seeds, then verify
      hits = []; const seeds = [0, Math.floor(q.length / 2) - 6, q.length - 12].filter(x => x >= 0);
      const hay = doc.circular ? doc.seq + doc.seq.slice(0, q.length) : doc.seq; const seen = new Set();
      for (const strand of [1, -1]) {
        const Q = strand === 1 ? q : revcomp(q);
        for (const sOff of seeds) {
          const seed = Q.substr(sOff, 12); let i = hay.indexOf(seed);
          while (i !== -1) {
            const st = i - sOff; if (st >= 0 && st < n && st + q.length <= hay.length && !seen.has(st + ':' + strand)) {
              seen.add(st + ':' + strand); let bad = 0;
              for (let j = 0; j < q.length && bad <= mm; j++) if (hay[st + j] !== Q[j]) bad++;
              if (bad <= mm) hits.push({ start: st, len: q.length, strand, mm: bad });
            }
            i = hay.indexOf(seed, i + 1);
          }
        }
      }
    }
    for (const h of hits) out.push({ entry: e, ...h });
  }
  return out;
}
