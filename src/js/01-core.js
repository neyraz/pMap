/* ============================================================
   CORE: helpers, sequence utilities, document model, editing
   ============================================================ */
const $ = (s, r = document) => r.querySelector(s);
const $$ = (s, r = document) => [...r.querySelectorAll(s)];
const uid = () => Math.random().toString(36).slice(2, 10);
const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
const fmt = n => Number(n).toLocaleString('en-US');
const clone = o => JSON.parse(JSON.stringify(o));
const stripHtml = s => String(s || '').replace(/<br\s*\/?>/gi, '\n').replace(/<[^>]+>/g, '').replace(/&nbsp;/g, ' ').replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&quot;/g, '"').replace(/&(#39|apos);/g, "'")
  .replace(/&#(\d+);/g, (m, d) => String.fromCodePoint(+d)).replace(/&#x([0-9a-f]+);/gi, (m, h) => String.fromCodePoint(parseInt(h, 16))).replace(/&amp;/g, '&').trim();
const mod = (a, n) => ((a % n) + n) % n;

const COMP = {};
(function () {
  const p = { A: 'T', T: 'A', G: 'C', C: 'G', U: 'A', R: 'Y', Y: 'R', K: 'M', M: 'K', S: 'S', W: 'W', B: 'V', V: 'B', D: 'H', H: 'D', N: 'N' };
  for (const k in p) { COMP[k] = p[k]; COMP[k.toLowerCase()] = p[k].toLowerCase(); }
})();
function revcomp(s) { let o = ''; for (let i = s.length - 1; i >= 0; i--) o += COMP[s[i]] || 'N'; return o; }
function complement(s) { let o = ''; for (let i = 0; i < s.length; i++) o += COMP[s[i]] || 'N'; return o; }

const AA_STD = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
const BIDX = { T: 0, U: 0, C: 1, A: 2, G: 3 };
const AA3 = { A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly', H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'Stp', X: 'Xaa' };
const AA_MASS = { A: 71.0788, R: 156.1875, N: 114.1038, D: 115.0886, C: 103.1388, E: 129.1155, Q: 128.1307, G: 57.0519, H: 137.1411, I: 113.1594, L: 113.1594, K: 128.1741, M: 131.1926, F: 147.1766, P: 97.1167, S: 87.0782, T: 101.1051, W: 186.2132, Y: 163.1760, V: 99.1326 };
function codonAA(c) {
  const a = BIDX[c[0]], b = BIDX[c[1]], d = BIDX[c[2]];
  if (a === undefined || b === undefined || d === undefined) return 'X';
  return AA_STD[a * 16 + b * 4 + d];
}
function translate(s) { s = s.toUpperCase(); let o = ''; for (let i = 0; i + 2 < s.length; i += 3) o += codonAA(s.substr(i, 3)); return o; }
const IUPAC_RE = { A: 'A', C: 'C', G: 'G', T: 'T', U: 'T', R: '[AG]', Y: '[CT]', S: '[GC]', W: '[AT]', K: '[GT]', M: '[AC]', B: '[CGT]', D: '[AGT]', H: '[ACT]', V: '[ACG]', N: '[ACGTN]' };
const IUPAC_SET = { A: 'A', C: 'C', G: 'G', T: 'T', U: 'T', R: 'AG', Y: 'CT', S: 'GC', W: 'AT', K: 'GT', M: 'AC', B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG', N: 'ACGT' };
function iupacPattern(s) { return s.toUpperCase().split('').map(c => IUPAC_RE[c] || c.replace(/[^A-Z]/g, '')).join(''); }
function baseMatch(q, t) { // q may be IUPAC, t is a plain base
  if (q === t) return true; const set = IUPAC_SET[q]; return !!set && set.includes(t);
}
function gcPct(s) { if (!s.length) return 0; let g = 0; for (const c of s.toUpperCase()) if (c === 'G' || c === 'C' || c === 'S') g++; return 100 * g / s.length; }
function cleanSeq(s) { return String(s || '').toUpperCase().replace(/[^ACGTURYKMSWBVDHN]/g, '').replace(/U/g, 'T'); }
function dsMW(s) { // approximate double-stranded DNA MW (g/mol)
  const n = s.length; if (!n) return 0; let a = 0, c = 0, g = 0, t = 0;
  for (const x of s) { if (x === 'A') a++; else if (x === 'C') c++; else if (x === 'G') g++; else if (x === 'T') t++; }
  const ss1 = a * 313.21 + t * 304.2 + c * 289.18 + g * 329.21 - 61.96;
  const ss2 = t * 313.21 + a * 304.2 + g * 289.18 + c * 329.21 - 61.96;
  return ss1 + ss2;
}

/* ---------- feature types & palette ---------- */
const FEATURE_TYPES = ['CDS', 'gene', 'promoter', 'terminator', 'rep_origin', 'RBS', 'protein_bind', 'misc_feature', 'primer_bind', 'regulatory', 'enhancer', 'polyA_signal', 'sig_peptide', 'mat_peptide', 'misc_RNA', 'ncRNA', 'rRNA', 'tRNA', 'mRNA', 'LTR', 'repeat_region', 'mobile_element', 'misc_binding', 'misc_recomb', 'oriT', 'exon', 'intron', '5\'UTR', '3\'UTR', 'stem_loop', 'protein tag', 'source'];
const SOFT_COLORS = ['#8fb5de', '#9fcf9a', '#e3a4a6', '#efcf95', '#c4b5e3', '#94d0cb', '#efbfd8', '#c3cbd6', '#b9d48a', '#f0b38a', '#a7c4e8', '#d7a9c9', '#7fb9b3', '#e8d27c', '#9fa9dd', '#d9d9d9'];
const TYPE_COLOR = { CDS: '#8fb5de', gene: '#a7c4e8', promoter: '#9fcf9a', terminator: '#e3a4a6', rep_origin: '#efcf95', RBS: '#efbfd8', protein_bind: '#94d0cb', misc_feature: '#c4b5e3', primer_bind: '#7fb9b3', regulatory: '#b9d48a', polyA_signal: '#f0b38a', sig_peptide: '#d7a9c9', 'protein tag': '#e8d27c', oriT: '#efcf95', LTR: '#9fa9dd', repeat_region: '#c3cbd6' };
/* feature colour schemes: one colour per feature group */
const COLOR_KEYS = [['CDS', 'Coding sequence (CDS)'], ['gene', 'Gene'], ['promoter', 'Promoter'], ['terminator', 'Terminator'], ['rep_origin', 'Origin of replication'], ['RBS', 'Ribosome binding site'], ['protein_bind', 'Protein binding / operator'], ['primer_bind', 'Primer binding site'], ['regulatory', 'Regulatory element'], ['protein tag', 'Protein tag'], ['sig_peptide', 'Signal / mature peptide'], ['oriT', 'oriT'], ['misc_RNA', 'RNA genes'], ['repeat_region', 'Repeat region'], ['mobile_element', 'Mobile element / LTR'], ['misc_feature', 'Misc. feature'], ['other', 'All other types']];
const SCHEMES = {
  soft: { name: 'Soft (pMap default)', c: { CDS: '#8fb5de', gene: '#a7c4e8', promoter: '#9fcf9a', terminator: '#e3a4a6', rep_origin: '#efcf95', RBS: '#efbfd8', protein_bind: '#94d0cb', primer_bind: '#7fb9b3', regulatory: '#b9d48a', 'protein tag': '#e8d27c', sig_peptide: '#d7a9c9', oriT: '#efcf95', misc_RNA: '#f0b38a', repeat_region: '#c3cbd6', mobile_element: '#9fa9dd', misc_feature: '#c4b5e3', other: '#c3cbd6' } },
  bright: { name: 'Bright', c: { CDS: '#f2b632', gene: '#f6d365', promoter: '#3fa34d', terminator: '#d64545', rep_origin: '#f4e04d', RBS: '#e070c0', protein_bind: '#2a9db5', primer_bind: '#1f8a5b', regulatory: '#8bc34a', 'protein tag': '#ff8c42', sig_peptide: '#a45fd1', oriT: '#ffd23f', misc_RNA: '#ff6f59', repeat_region: '#9e9e9e', mobile_element: '#5c6bc0', misc_feature: '#8f9cf5', other: '#b0bec5' } },
  pastel: { name: 'Pastel', c: { CDS: '#b9d3ee', gene: '#cfe0f3', promoter: '#c6e5c3', terminator: '#f1c9ca', rep_origin: '#f6e2bd', RBS: '#f5d8e7', protein_bind: '#bfe4e1', primer_bind: '#b5dad5', regulatory: '#d8e8b8', 'protein tag': '#f2e6b0', sig_peptide: '#e8cfe1', oriT: '#f6e2bd', misc_RNA: '#f7d3b8', repeat_region: '#dde2e8', mobile_element: '#c9cfee', misc_feature: '#dcd3f0', other: '#dde2e8' } },
  vivid: { name: 'Vivid (clear on screen)', c: { CDS: '#2f7fd4', gene: '#4aa3e8', promoter: '#2faa5a', terminator: '#d9484f', rep_origin: '#e8b52b', RBS: '#d957a8', protein_bind: '#19a3a3', primer_bind: '#0e9674', regulatory: '#7fbf3f', 'protein tag': '#e8902b', sig_peptide: '#a062d6', oriT: '#e8b52b', misc_RNA: '#e2683f', repeat_region: '#8d99a8', mobile_element: '#5c6bc0', misc_feature: '#8a7fd6', other: '#8d99a8' } },
  okabe: { name: 'Colour-blind safe (Okabe–Ito)', c: { CDS: '#0072b2', gene: '#56b4e9', promoter: '#009e73', terminator: '#d55e00', rep_origin: '#f0e442', RBS: '#cc79a7', protein_bind: '#e69f00', primer_bind: '#66c5ab', regulatory: '#7fcfb5', 'protein tag': '#f3c37a', sig_peptide: '#e3b3cf', oriT: '#f6ee96', misc_RNA: '#ea9e66', repeat_region: '#bbbbbb', mobile_element: '#999999', misc_feature: '#a6c8e0', other: '#cccccc' } },
  gray: { name: 'Grayscale (for print)', c: { CDS: '#7d7d7d', gene: '#9c9c9c', promoter: '#c4c4c4', terminator: '#4f4f4f', rep_origin: '#dedede', RBS: '#b0b0b0', protein_bind: '#a8a8a8', primer_bind: '#8e8e8e', regulatory: '#bdbdbd', 'protein tag': '#d2d2d2', sig_peptide: '#b8b8b8', oriT: '#dedede', misc_RNA: '#a0a0a0', repeat_region: '#e6e6e6', mobile_element: '#909090', misc_feature: '#cfcfcf', other: '#d9d9d9' } }
};
function schemeKey(type) {
  const t = String(type || '');
  if (SCHEMES.soft.c[t] && t !== 'other') return t;
  if (/^(origin|oriV|rep_origin)$/i.test(t)) return 'rep_origin';
  if (/^(enhancer|regulatory|attenuator|riboswitch)$/i.test(t)) return 'regulatory';
  if (/tag/i.test(t)) return 'protein tag';
  if (/peptide/i.test(t)) return 'sig_peptide';
  if (/RNA$/i.test(t)) return 'misc_RNA';
  if (/^(LTR|mobile_element|transposon|insertion_seq)$/i.test(t)) return 'mobile_element';
  if (/^(repeat_region|repeat_unit|stem_loop)$/i.test(t)) return 'repeat_region';
  if (/^(misc_binding|misc_recomb)$/i.test(t)) return 'protein_bind';
  return 'other';
}
function schemeColors() {
  const S = typeof state !== 'undefined' ? state.settings : null; const id = S?.colorScheme || 'soft';
  return id === 'custom' ? { ...SCHEMES.soft.c, ...(S.customColors || {}) } : (SCHEMES[id] || SCHEMES.soft).c;
}
const defaultColor = type => schemeColors()[schemeKey(type)] || schemeColors().other;
/* Colour strength: pale colours saved in a file look washed out on screen, so the saturation is lifted (and very
   light colours darkened a little) by the amount set in Settings → Colour strength. 1.0 leaves every colour alone. */
const _boost = new Map();
function boostColor(col, k) {
  if (!(k > 1)) return col; const key = col + '|' + k; const hit = _boost.get(key); if (hit) return hit;
  const c = toHex(col); if (!c) return col;
  const r = parseInt(c.slice(1, 3), 16) / 255, g = parseInt(c.slice(3, 5), 16) / 255, b = parseInt(c.slice(5, 7), 16) / 255;
  const mx = Math.max(r, g, b), mn = Math.min(r, g, b), d = mx - mn; let h = 0, l = (mx + mn) / 2, sa = 0;
  if (d) { sa = l > 0.5 ? d / (2 - mx - mn) : d / (mx + mn); h = (mx === r ? (g - b) / d + (g < b ? 6 : 0) : mx === g ? (b - r) / d + 2 : (r - g) / d + 4) / 6; }
  sa = clamp(sa * k, 0, 1); if (l > 0.60) l = 0.60 + (l - 0.60) / (1 + (k - 1) * 2.2); // keep pale colours from staying washed out
  const q = l < 0.5 ? l * (1 + sa) : l + sa - l * sa, pp = 2 * l - q;
  const hue = t => { t = mod(t, 1); return t < 1 / 6 ? pp + (q - pp) * 6 * t : t < 0.5 ? q : t < 2 / 3 ? pp + (q - pp) * (2 / 3 - t) * 6 : pp; };
  const out = d ? '#' + [hue(h + 1 / 3), hue(h), hue(h - 1 / 3)].map(x => Math.round(clamp(x, 0, 1) * 255).toString(16).padStart(2, '0')).join('') : c;
  _boost.set(key, out); if (_boost.size > 4000) _boost.clear(); return out;
}
// colour a feature is drawn with: its own colour, or its type's colour when "colour by type" is on
const featColor = f => { const S = typeof state !== 'undefined' ? state.settings : null; const base = S && S.colorMode === 'type' ? defaultColor(f.type) : (f.color || defaultColor(f.type)); return S ? boostColor(base, S.satBoost) : base; };
function luminance(hex) {
  const c = toHex(hex); if (!c) return 0.8;
  const r = parseInt(c.slice(1, 3), 16) / 255, g = parseInt(c.slice(3, 5), 16) / 255, b = parseInt(c.slice(5, 7), 16) / 255;
  return 0.2126 * r + 0.7152 * g + 0.0722 * b;
}
const _cnv = document.createElement('canvas').getContext('2d');
function toHex(col) {
  if (!col) return null; if (/^#[0-9a-f]{6}$/i.test(col)) return col.toLowerCase();
  if (/^#[0-9a-f]{3}$/i.test(col)) return '#' + col.slice(1).split('').map(x => x + x).join('').toLowerCase();
  try { _cnv.fillStyle = '#000'; _cnv.fillStyle = col; const v = _cnv.fillStyle; return /^#/.test(v) ? v : null; } catch (e) { return null; }
}
const textOn = bg => luminance(bg) > 0.52 ? '#1e2834' : '#ffffff';

/* ---------- document model ---------- */
function newDoc(o = {}) {
  return Object.assign({
    id: uid(), name: 'Untitled', seq: '', circular: false,
    features: [], primers: [], comments: [], colorRanges: [],
    notes: { description: '', fields: {} },
    enzymes: null, // custom enzyme names shown, null = default filter
    view: {}, created: new Date().toISOString(),
    _undo: [], _redo: [], _ver: 1, dirty: false
  }, o);
}
function mkFeature(o) {
  const f = Object.assign({ id: uid(), name: 'feature', type: 'misc_feature', start: 0, len: 1, strand: 1, color: null, notes: '', quals: {}, visible: true, translate: false }, o);
  if (!f.color) f.color = defaultColor(f.type);
  if (o.translate === undefined) f.translate = f.type === 'CDS';
  return f;
}
function mkPrimer(o) { return Object.assign({ id: uid(), name: 'primer', seq: '', color: null, notes: '', date: new Date().toISOString() }, o); }

function subseq(doc, start, len) {
  const s = doc.seq, n = s.length; if (len <= 0) return '';
  start = mod(start, n);
  if (start + len <= n) return s.substr(start, len);
  let o = s.slice(start); let rem = len - (n - start);
  while (rem > 0) { o += s.slice(0, Math.min(rem, n)); rem -= n; }
  return o;
}
function featSeq(doc, f) { const s = subseq(doc, f.start, f.len); return f.strand === -1 ? revcomp(s) : s; }
// reading frame of a coding feature: /codon_start 2 or 3 skips bases at its 5′ end
const cdsPhase = f => { const c = +((f.quals || {}).codon_start); return c === 2 || c === 3 ? c - 1 : 0; };
// Segments of a feature (from SnapGene files) are stored relative to the feature start: {off, len, name, color, gap}.
// They are written back only while they still tile the feature exactly (an edit inside the feature makes it one segment).
function segmentsOK(f, n) {
  const S = f.segments; if (!Array.isArray(S) || S.length < 2 || f.len > n) return false; let end = 0;
  for (const s of S) { if (typeof s.off !== 'number' || !(s.len > 0) || s.off !== end) return false; end = s.off + s.len; }
  return end === f.len;
}
function flipSegments(f) { if (Array.isArray(f.segments)) f.segments = f.segments.map(s => ({ ...s, off: f.len - s.off - s.len })).reverse(); }
function rangeEnd(r) { return r.start + r.len; } // exclusive, may exceed n when wrapping
function inRange(pos, r, n) { // pos is a base index
  const d = mod(pos - r.start, n); return d < r.len;
}
function rangeParts(r, n) { // split into non-wrapping [s,e) parts
  if (r.start + r.len <= n) return [[r.start, r.start + r.len]];
  return [[r.start, n], [0, r.start + r.len - n]];
}
const fmtRange = (r, n) => `${fmt(r.start + 1)}..${fmt(mod(r.start + r.len - 1, n) + 1)}`;

/* remapping of ranges when the sequence changes */
function remapInsert(r, p, k, n) { // r:{start,len}; insert k bases before index p (0..n)
  const s = r.start, e = s + r.len;
  if (e <= n) { // not wrapping
    if (s >= p) return { start: s + k, len: r.len }; // insertion before the range
    if (e > p) return { start: s, len: r.len + k };  // insertion inside
    return { start: s, len: r.len };                 // insertion after
  }
  // wrapping
  const e2 = e - n;
  if (p === 0 || p === n) return { start: p === 0 ? s + k : s, len: r.len + k };
  if (p > s) return { start: s, len: r.len + k };
  if (p < e2) return { start: s + k, len: r.len + k };
  return { start: s >= p ? s + k : s, len: r.len };
}
function remapDelete(r, a, b, n) { // delete [a,b) linear; return null if removed
  const d = b - a, n2 = n - d;
  const m = x => x <= a ? x : x >= b ? x - d : a;
  const s = r.start, e = s + r.len;
  if (e <= n) {
    const ns = m(s), ne = m(e); if (ne - ns <= 0) return null; return { start: ns, len: ne - ns };
  }
  const e2 = e - n; let ns = m(s); const lenA = n2 - ns, lenB = m(e2); const len = lenA + lenB;
  if (len <= 0) return null; if (ns >= n2) ns = 0; return { start: ns, len };
}
function remapPoint(pos, op) {
  if (op.t === 'ins') return pos >= op.p ? pos + op.k : pos;
  if (pos < op.a) return pos; if (pos >= op.b) return pos - (op.b - op.a); return op.a;
}

/* undo / redo using snapshots (strings are shared, cheap) */
// traces are large: the snapshot keeps references to the same trace objects instead of copies
function snapshot(doc) { return { seq: doc.seq, circular: doc.circular, name: doc.name, features: clone(doc.features), primers: clone(doc.primers), comments: clone(doc.comments), colorRanges: clone(doc.colorRanges), notes: clone(doc.notes), traces: (doc.traces || []).slice() }; }
function restoreSnap(doc, s) { const { seq, traces, ...rest } = s; Object.assign(doc, clone(rest)); doc.seq = seq; doc.traces = (traces || []).slice(); }
function pushUndo(doc, label) {
  doc._mod = (doc._mod || 0) + 1;
  doc._undo.push({ label, t: Date.now(), s: snapshot(doc) }); if (doc._undo.length > 150) doc._undo.shift();
  doc._redo = []; doc.dirty = true;
}
function bump(doc) { doc._ver++; doc._cache = null; }
function undo(doc) { const u = doc._undo.pop(); if (!u) return null; doc._redo.push({ label: u.label, t: u.t, s: snapshot(doc) }); restoreSnap(doc, u.s); bump(doc); return u.label; }
function redo(doc) { const u = doc._redo.pop(); if (!u) return null; doc._undo.push({ label: u.label, t: u.t, s: snapshot(doc) }); restoreSnap(doc, u.s); bump(doc); return u.label; }

/* sequence edits (callers push undo first) */
function applyInsert(doc, p, str, ann) {
  str = cleanSeq(str); if (!str) return 0; const n = doc.seq.length, k = str.length;
  doc.seq = doc.seq.slice(0, p) + str + doc.seq.slice(p);
  const op = { t: 'ins', p, k };
  doc.features = doc.features.map(f => Object.assign(f, remapInsert(f, p, k, n)));
  doc.colorRanges = doc.colorRanges.map(c => Object.assign(c, remapInsert(c, p, k, n)));
  doc.comments.forEach(c => c.pos = remapPoint(c.pos, op));
  if (ann) { // annotations carried with pasted sequence, coordinates relative to str
    (ann.features || []).forEach(f => doc.features.push(mkFeature({ ...clone(f), id: uid(), start: f.start + p })));
    (ann.colorRanges || []).forEach(c => doc.colorRanges.push({ ...c, start: c.start + p }));
    (ann.primers || []).forEach(pr => { if (!doc.primers.some(x => x.seq === pr.seq)) doc.primers.push(mkPrimer({ ...clone(pr), id: uid() })); });
  }
  bump(doc); return k;
}
function applyDeleteLinear(doc, a, b) {
  if (b <= a) return; const n = doc.seq.length; const op = { t: 'del', a, b };
  doc.seq = doc.seq.slice(0, a) + doc.seq.slice(b);
  doc.features = doc.features.map(f => { const r = remapDelete(f, a, b, n); return r ? Object.assign(f, r) : null; }).filter(Boolean);
  doc.colorRanges = doc.colorRanges.map(c => { const r = remapDelete(c, a, b, n); return r ? Object.assign(c, r) : null; }).filter(Boolean);
  doc.comments.forEach(c => c.pos = remapPoint(c.pos, op));
  bump(doc);
}
function applyDelete(doc, r) { // r {start,len} may wrap; returns new caret position
  const n = doc.seq.length;
  if (r.start + r.len <= n) { applyDeleteLinear(doc, r.start, r.start + r.len); return r.start; }
  const e2 = r.start + r.len - n; applyDeleteLinear(doc, 0, e2); applyDeleteLinear(doc, r.start - e2, doc.seq.length);
  return 0;
}
function setOrigin(doc, p) { // rotate circular sequence so p becomes position 0
  const n = doc.seq.length; if (!p) return;
  doc.seq = doc.seq.slice(p) + doc.seq.slice(0, p);
  const sh = r => { r.start = mod(r.start - p, n); };
  doc.features.forEach(sh); doc.colorRanges.forEach(sh); doc.comments.forEach(c => c.pos = mod(c.pos - p, n));
  bump(doc);
}
function reverseComplementAll(doc) {
  const n = doc.seq.length; doc.seq = revcomp(doc.seq);
  const fl = r => { r.start = mod(n - (r.start + r.len), n); };
  doc.features.forEach(f => { fl(f); f.strand = -f.strand || 0; flipSegments(f); });
  doc.colorRanges.forEach(fl); doc.comments.forEach(c => c.pos = n - 1 - c.pos);
  bump(doc);
}
function annotationsInRange(doc, r) { // features fully inside r, relative to r.start
  const n = doc.seq.length; const out = { features: [], colorRanges: [] };
  for (const f of doc.features) { const d = mod(f.start - r.start, n); if (d + f.len <= r.len) out.features.push({ ...clone(f), start: d }); }
  for (const c of doc.colorRanges) { const d = mod(c.start - r.start, n); if (d + c.len <= r.len) out.colorRanges.push({ ...clone(c), start: d }); }
  return out;
}

/* sequence-based lookup of a sub-sequence (both strands), used to transfer annotations */
function findExact(doc, q, maxHits = 1000) {
  q = q.toUpperCase(); const hits = []; if (!q || !doc.seq.length) return hits;
  const n = doc.seq.length;
  const hay = doc.circular ? doc.seq + doc.seq.slice(0, Math.min(q.length - 1, n)) : doc.seq;
  const scan = (needle, strand) => {
    let i = hay.indexOf(needle);
    while (i !== -1 && i < n && hits.length < maxHits) { hits.push({ start: i, len: q.length, strand }); i = hay.indexOf(needle, i + 1); }
  };
  scan(q, 1); const rc = revcomp(q); if (rc !== q) scan(rc, -1);
  return hits;
}
