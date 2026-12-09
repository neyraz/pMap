/* ============================================================
   SANGER TRACES: .ab1 reader, quality trimming, alignment to the
   open sequence, trace viewer and the Traces side panel
   ============================================================ */
const BASE_COL = { A: '#2e9d4f', C: '#2f6fd6', G: '#27313c', T: diffRed() };
const BASE_COL_CB = { A: '#009e73', C: '#0072b2', G: '#1e2834', T: '#d55e00' }; // Okabe–Ito: safe for red–green colour blindness
function baseCol(b) { if (b === 'G' && THEME.dark) return '#d3dae3'; return (state.settings.cbSafe ? BASE_COL_CB : BASE_COL)[b] || (THEME.faint || '#9aa5b4'); }
const qvCol = q => q >= 30 ? '#5b9bd5' : q >= 20 ? '#e0b44c' : '#d98282'; // quality bar colours: good, fair, poor
const TRD = new Map(); // decoded trace data, by trace id
const ALN = new Map(); // alignment cache, by trace id

/* ---------- reading .ab1 (ABIF) ---------- */
function isABIF(u8) { return u8.length > 128 && u8[0] === 65 && u8[1] === 66 && u8[2] === 73 && u8[3] === 70; }
function b64FromBytes(u8) { let s = ''; for (let i = 0; i < u8.length; i += 0x8000) s += String.fromCharCode.apply(null, u8.subarray(i, i + 0x8000)); return btoa(s); }
function bytesFromB64(b) { const s = atob(b || ''); const u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); return u; }
function parseAB1(buf, fileName) {
  const dv = new DataView(buf), u8 = new Uint8Array(buf);
  if (!isABIF(u8)) throw new Error('This is not an ABI sequencing trace (.ab1) file.');
  const nEnt = dv.getInt32(18), dirOff = dv.getInt32(26); const tags = {};
  for (let k = 0; k < nEnt; k++) {
    const o = dirOff + k * 28; if (o + 28 > u8.length) break;
    const name = String.fromCharCode(u8[o], u8[o + 1], u8[o + 2], u8[o + 3]), num = dv.getInt32(o + 4);
    const et = dv.getInt16(o + 8), ne = dv.getInt32(o + 12), sz = dv.getInt32(o + 16);
    const off = sz <= 4 ? o + 20 : dv.getInt32(o + 20);
    if (off < 0 || off + sz > u8.length) continue;
    tags[name + num] = { et, ne, sz, off };
  }
  const bytes = k => tags[k] ? u8.subarray(tags[k].off, tags[k].off + tags[k].sz) : null;
  const str = k => { const b = bytes(k); if (!b) return ''; return dec.decode(tags[k].et === 18 ? b.subarray(1, 1 + b[0]) : b).replace(/\0+$/, '').trim(); };
  const shorts = (k, unsigned) => { const t = tags[k]; if (!t || t.et !== 4) return null; const a = unsigned ? new Uint16Array(t.ne) : new Int16Array(t.ne); for (let i = 0; i < t.ne; i++) a[i] = unsigned ? dv.getUint16(t.off + 2 * i) : dv.getInt16(t.off + 2 * i); return a; };
  let seq = (str('PBAS2') || str('PBAS1')).toUpperCase().replace(/[^ACGTRYKMSWBDHVN]/g, 'N');
  if (!seq) throw new Error('No base calls were found in this trace file.');
  let ploc = shorts('PLOC2', true) || shorts('PLOC1', true);
  const qb = bytes('PCON2') || bytes('PCON1');
  const order = (str('FWO_1') || 'GATC').toUpperCase().slice(0, 4);
  const ch = {}; let npts = 0;
  for (let i = 0; i < 4; i++) { const d = shorts('DATA' + (9 + i)) || shorts('DATA' + (1 + i)); if (d && order[i]) { ch[order[i]] = d; npts = Math.max(npts, d.length); } }
  if (!ploc || !npts || !ch.A || !ch.C || !ch.G || !ch.T) throw new Error('This .ab1 file has base calls but no trace data.');
  const L = Math.min(seq.length, ploc.length); seq = seq.slice(0, L); ploc = ploc.slice(0, L);
  const qual = new Uint8Array(L); if (qb) for (let i = 0; i < L && i < qb.length; i++) qual[i] = qb[i];
  const rd = tags.RUND1 ? `${dv.getInt16(tags.RUND1.off)}-${String(u8[tags.RUND1.off + 2]).padStart(2, '0')}-${String(u8[tags.RUND1.off + 3]).padStart(2, '0')}` : '';
  const base = fileName.replace(/\.[^.]+$/, '');
  const ch64 = {}; for (const b of 'ACGT') { const a = new Int16Array(npts); a.set(ch[b].subarray(0, npts)); ch64[b] = b64FromBytes(new Uint8Array(a.buffer)); }
  return { id: uid(), name: base, file: fileName, sample: str('SMPL1'), seq, q: b64FromBytes(qual), p: b64FromBytes(new Uint8Array(ploc.buffer)), ch: ch64, npts, hasQ: !!qb, machine: [str('MCHN1'), str('HCFG3')].filter(Boolean).join(' · '), date: rd, visible: true, added: new Date().toISOString() };
}
const TRIM_Q = { blue: 30, yellow: 20, red: 0 }; // quality cutoff for the bases that are aligned
function traceTrim(t, qual) {
  const L = t.seq.length;
  if (t.range && t.range[1] - t.range[0] >= 10) return [clamp(t.range[0], 0, L), clamp(t.range[1], 0, L)];
  const q = TRIM_Q[state.settings.trimQ || 'yellow'] ?? 20;
  if (t.hasQ === false || !q) return [0, L];
  return mottTrim(qual, Math.pow(10, -q / 10));
}
function trData(t) {
  let D = TRD.get(t.id);
  if (D) { const k = (t.range ? t.range.join('-') : '') + '|' + (state.settings.trimQ || 'yellow'); if (D.tk !== k) { D.tk = k; D.trim = traceTrim(t, D.qual); } return D; }
  const qual = bytesFromB64(t.q), pb = bytesFromB64(t.p); const ploc = new Uint16Array(pb.buffer, 0, pb.length >> 1);
  const ch = {}; for (const b of 'ACGT') { const u = bytesFromB64(t.ch[b]); ch[b] = new Int16Array(u.buffer, 0, u.length >> 1); }
  const trim = t.hasQ === false ? [0, t.seq.length] : mottTrim(qual);
  // robust peak height for scaling: 95th percentile of called peaks inside the trimmed read
  const pk = []; for (let i = trim[0]; i < trim[1]; i++) { const c = ch[t.seq[i]]; if (c) pk.push(c[ploc[i]] || 0); }
  pk.sort((a, b) => a - b); const scale = Math.max(60, (pk[Math.floor(pk.length * 0.95)] || 300) * 1.1);
  let qs = 0, q20 = 0; for (let i = 0; i < qual.length; i++) { qs += qual[i]; if (qual[i] >= 20) q20++; }
  D = { qual, ploc, ch, trim, scale, meanQ: qual.length ? qs / qual.length : 0, q20 }; TRD.set(t.id, D); return trData(t);
}
// Mott's algorithm (as used by phred): keep the longest stretch where the error probability stays below the cut-off
function mottTrim(qual, cutoff = 0.05) {
  let best = 0, bs = 0, be = 0, cur = 0, cs = 0;
  for (let i = 0; i < qual.length; i++) {
    cur += cutoff - Math.pow(10, -qual[i] / 10);
    if (cur <= 0) { cur = 0; cs = i + 1; } else if (cur > best) { best = cur; bs = cs; be = i + 1; }
  }
  return be > bs ? [bs, be] : [0, 0];
}

/* ---------- alignment of a read to a document (both strands, banded local alignment) ---------- */
function kmerIndex(doc, K, ext) {
  const c = docCache(doc); if (c.kmer && c.kmer.ext === ext) return c.kmer;
  const R = doc.seq + (doc.circular ? doc.seq.slice(0, ext) : ''); const idx = new Map();
  for (let i = 0; i + K <= R.length; i++) { const k = R.substr(i, K); const a = idx.get(k); if (a) { if (a.length < 12) a.push(i); } else idx.set(k, [i]); }
  return (c.kmer = { ext, R, idx });
}
function alignTrace(doc, t) {
  const key = doc.id + ':' + doc._ver + ':' + doc.seq.length + ':' + (doc.circular ? 1 : 0) + ':' + trData(t).tk;
  const c = ALN.get(t.id); if (c && c.key === key) return c.res;
  let res; try { res = computeAlignment(doc, t); } catch (e) { console.error(e); res = { fail: 'Alignment failed: ' + e.message }; }
  ALN.set(t.id, { key, res }); return res;
}
function computeAlignment(doc, t) {
  const n = doc.seq.length, D = trData(t); if (!n) return { fail: 'The sequence is empty.' };
  const [ts, te] = D.trim; if (te - ts < 25) return { fail: 'The read is too short or too low in quality to align.' };
  const read = t.seq.slice(ts, te), K = 11, ext = doc.circular ? Math.min(n, 3000) : 0;
  const { R, idx } = kmerIndex(doc, K, ext);
  let best = null;
  for (const strand of [1, -1]) {
    const Q = strand === 1 ? read : revcomp(read); const votes = new Map(), ds = [];
    for (let i = 0; i + K <= Q.length; i++) {
      const km = Q.substr(i, K); const hits = idx.get(km); if (!hits || hits.length > 6) continue;
      for (const p of hits) { const d = p - i; ds.push(d); const b = Math.floor(d / 24); votes.set(b, (votes.get(b) || 0) + 1); }
    }
    for (const [b, v] of votes) { const s = v + (votes.get(b - 1) || 0) + (votes.get(b + 1) || 0); if (!best || s > best.s) best = { s, b, strand, Q, ds }; }
  }
  if (!best || best.s < 4) return { fail: `No match in ${doc.name}` };
  const near = best.ds.filter(d => Math.abs(Math.floor(d / 24) - best.b) <= 1).sort((a, b) => a - b);
  const d0 = near[near.length >> 1];
  const Q = best.Q, m = Q.length, B = Math.max(40, Math.round(m * 0.05)), W = 2 * B + 1, RL = R.length;
  const MA = 2, MM = -3, GAP = -5, NEG = -1e9;
  let prev = new Float64Array(W).fill(NEG), cur = new Float64Array(W); const dir = new Uint8Array((m + 1) * W);
  // row 0: local alignment may start anywhere
  for (let w = 0; w < W; w++) { const j = w + d0 - B; prev[w] = j >= 0 && j <= RL ? 0 : NEG; }
  let bi = 0, bw = 0, bs = 0;
  for (let i = 1; i <= m; i++) {
    const qc = Q[i - 1];
    for (let w = 0; w < W; w++) {
      const j = i + w + d0 - B; if (j < 0 || j > RL) { cur[w] = NEG; continue; }
      let h = 0, dd = 0;
      if (j >= 1 && prev[w] > NEG) { const rc = R[j - 1]; const s = qc === rc ? MA : (qc === 'N' || !'ACGT'.includes(qc)) ? (baseMatch(qc, rc) ? 1 : -1) : MM; const v = prev[w] + s; if (v > h) { h = v; dd = 1; } }
      if (w + 1 < W && prev[w + 1] > NEG) { const v = prev[w + 1] + GAP; if (v > h) { h = v; dd = 2; } } // read base not in reference (insertion)
      if (w > 0 && cur[w - 1] > NEG && j >= 1) { const v = cur[w - 1] + GAP; if (v > h) { h = v; dd = 3; } } // reference base missing in read (deletion)
      cur[w] = h; dir[i * W + w] = dd; if (h > bs) { bs = h; bi = i; bw = w; }
    }
    const tmp = prev; prev = cur; cur = tmp;
  }
  if (bs < 50) return { fail: `No good match in ${doc.name}` };
  // trace back
  const cols = []; let i = bi, w = bw;
  while (i > 0) {
    const dd = dir[i * W + w]; if (!dd) break; const j = i + w + d0 - B;
    if (dd === 1) { cols.push([j - 1, i - 1]); i--; }
    else if (dd === 2) { cols.push([-1, i - 1, j]); i--; w++; }
    else { cols.push([j - 1, -1]); w--; }
  }
  cols.reverse(); if (!cols.length) return { fail: `No match in ${doc.name}` };
  const firstRef = cols.find(c => c[0] >= 0)[0]; const lastRef = [...cols].reverse().find(c => c[0] >= 0)[0];
  const len = Math.min(n, lastRef - firstRef + 1); const start = mod(firstRef, n);
  const orig = qi => best.strand === 1 ? ts + qi : te - 1 - qi; // oriented read index -> index in the .ab1 read
  const rb = b => best.strand === 1 ? t.seq[b] : (COMP[t.seq[b]] || 'N');
  const refRead = new Int32Array(len).fill(-1); const ins = new Map(); const diffs = []; let match = 0, total = 0;
  for (const c of cols) {
    if (c[0] >= 0) {
      const off = c[0] - firstRef; if (off >= len) continue; const pos = mod(c[0], n), refB = doc.seq[pos];
      if (c[1] >= 0) {
        const b = orig(c[1]); refRead[off] = b; total++; const rbB = rb(b);
        if (rbB === refB) match++;
        else diffs.push({ kind: 'ACGT'.includes(rbB) ? 'sub' : 'amb', off, pos, refB, readB: rbB, b, q: D.qual[b] });
      } else { total++; const nb = neighbourQ(D.qual, cols, c, orig); diffs.push({ kind: 'del', off, pos, refB, readB: '-', b: -1, q: nb }); }
    } else {
      const off = c[2] - firstRef; const b = orig(c[1]); total++;
      if (!ins.has(off)) ins.set(off, []); ins.get(off).push(b);
      diffs.push({ kind: 'ins', off, pos: mod(c[2], n), refB: '-', readB: rb(b), b, q: D.qual[b] });
    }
  }
  diffs.forEach(d => d.sure = d.kind !== 'amb' && d.q >= 20);
  const readIdx = cols.filter(c => c[1] >= 0).map(c => orig(c[1]));
  return { strand: best.strand, start, len, refRead, ins, diffs, identity: total ? match / total : 0, score: bs, readFrom: Math.min(...readIdx), readTo: Math.max(...readIdx), sure: diffs.filter(d => d.sure).length };
}
function neighbourQ(qual, cols, c, orig) { const k = cols.indexOf(c); let q = 99; for (const dk of [-1, 1]) { const o = cols[k + dk]; if (o && o[1] >= 0) q = Math.min(q, qual[orig(o[1])]); } return q === 99 ? 0 : q; }
const traceSpan = a => ({ start: a.start, len: a.len });
function traceCover(t, a) { const D = trData(t); return a && !a.fail ? (a.readTo - a.readFrom + 1) / Math.max(1, D.trim[1] - D.trim[0]) : 0; }
function visibleTraces(doc) { return state.settings.show.traces === false ? [] : (doc.traces || []).filter(t => t.visible !== false).map(t => ({ t, a: alignTrace(doc, t) })).filter(x => x.a && !x.a.fail); }

/* ---------- coverage and consensus of all visible reads ----------
   Coverage counts bases with QV >= 20 per strand. The consensus is a quality-weighted vote of every
   read at every position (and at every gap between positions, for insertions). */
const COV = { NONE: 0, LOW: 1, ONE: 2, BOTH: 3 };
function traceSig(doc) { return (doc.traces || []).map(t => t.id + (t.visible === false ? 0 : 1) + (t.range ? t.range.join('-') : '')).join(',') + '|' + (state.settings.trimQ || 'yellow') + '|' + (state.settings.show.traces === false ? 0 : 1) + '|' + doc.features.length + ':' + (doc._mod || 0); }
function traceSummary(doc) {
  const c = docCache(doc), sig = traceSig(doc); if (c.tsum && c.tsum.sig === sig) return c.tsum;
  const n = doc.seq.length, reads = visibleTraces(doc);
  const fwd = new Uint8Array(n), rev = new Uint8Array(n), any = new Uint8Array(n), votes = new Map(), insAt = new Set();
  for (const { t, a } of reads) {
    const D = trData(t), flip = a.strand === -1;
    const baseOf = b => flip ? (COMP[t.seq[b]] || 'N') : t.seq[b];
    for (let o = 0; o < a.len; o++) {
      const pos = (a.start + o) % n, b = a.refRead[o]; let base, q;
      if (b >= 0) { base = baseOf(b); q = D.qual[b]; } else { base = '-'; q = gapQ(a, D, o); }
      if (any[pos] < 255) any[pos]++;
      if (q >= 20) { const arr = a.strand === 1 ? fwd : rev; if (arr[pos] < 255) arr[pos]++; }
      let v = votes.get(pos); if (!v) votes.set(pos, v = { w: {}, list: [] });
      const wt = 'ACGT-'.includes(base) ? Math.max(1, q) : Math.min(5, Math.max(1, q)); // ambiguous calls count little
      v.w[base] = (v.w[base] || 0) + wt; v.list.push({ t, base, q, strand: a.strand, b });
    }
    for (const off of a.ins.keys()) insAt.add((a.start + off) % n);
  }
  // insertions: every read that spans the gap votes, with its inserted bases or with "nothing inserted"
  const insVotes = new Map();
  for (const pos of insAt) {
    const v = { w: new Map(), list: [] };
    for (const { t, a } of reads) {
      const o = mod(pos - a.start, n); if (o < 1 || o >= a.len) continue;
      const D = trData(t), flip = a.strand === -1, ib = a.ins.get(o);
      const str = ib ? ib.map(b => flip ? (COMP[t.seq[b]] || 'N') : t.seq[b]).join('') : '';
      const q = ib ? Math.min(...ib.map(b => D.qual[b])) : Math.min(a.refRead[o - 1] >= 0 ? D.qual[a.refRead[o - 1]] : gapQ(a, D, o - 1), a.refRead[o] >= 0 ? D.qual[a.refRead[o]] : gapQ(a, D, o));
      v.w.set(str, (v.w.get(str) || 0) + Math.max(1, q)); v.list.push({ t, base: str, q, strand: a.strand, b: ib ? ib[0] : (a.refRead[o] >= 0 ? a.refRead[o] : -1) });
    }
    if (v.list.length) insVotes.set(pos, v);
  }
  const call = (entries, refKey) => { // best-weighted call; ties go to the reference
    let best = null, bw = -1, sw = 0;
    for (const [k, w] of entries) { if (w > bw) { sw = Math.max(sw, bw); bw = w; best = k; } else if (w > sw) sw = w; }
    const wr = entries.find(e => e[0] === refKey); if (wr && wr[1] >= bw && best !== refKey) { sw = bw; best = refKey; bw = wr[1]; }
    return { best, q: Math.max(0, Math.min(99, Math.round(bw - Math.max(0, sw)))) };
  };
  const cons = new Map(), consIns = new Map(), diffs = [];
  const finish = (d, v) => {
    const agreeing = v.list.filter(x => x.base === d.readB), others = v.list.filter(x => x.base !== d.readB);
    d.agree = agreeing.length; d.total = v.list.length; d.disagree = others.filter(x => x.q >= 20).length;
    d.strands = new Set(agreeing.filter(x => x.q >= 20).map(x => x.strand)).size;
    d.status = d.disagree ? 'conflict' : d.q >= 20 ? 'confirmed' : 'weak'; d.sure = d.status === 'confirmed';
    d.reads = agreeing.sort((x, y) => y.q - x.q).concat(others); return d;
  };
  for (const [pos, v] of votes) {
    const ref = doc.seq[pos], { best, q } = call(Object.entries(v.w), ref);
    cons.set(pos, { base: best, q, n: v.list.length, list: v.list });
    if (best !== ref) diffs.push(finish({ kind: best === '-' ? 'del' : 'ACGT'.includes(best) ? 'sub' : 'amb', pos, refB: ref, readB: best, q }, v));
    else { // the consensus keeps the reference, but a good-quality read says otherwise: flag it so it can be checked
      const odd = v.list.filter(x => x.base !== ref && x.q >= 20 && 'ACGT-'.includes(x.base));
      if (odd.length) { const d = finish({ kind: 'conflict', pos, refB: ref, readB: [...new Set(odd.map(x => x.base === '-' ? 'gap' : x.base))].join('/'), q }, { list: v.list.map(x => ({ ...x, base: x.base === '-' ? 'gap' : x.base })) }); d.status = 'conflict'; d.sure = false; d.reads = odd.concat(v.list.filter(x => x.base === ref)); diffs.push(d); }
    }
  }
  for (const [pos, v] of insVotes) {
    const { best, q } = call([...v.w.entries()], '');
    if (best) { consIns.set(pos, { bases: best, q }); diffs.push(finish({ kind: 'ins', pos, refB: '-', readB: best, q }, v)); }
  }
  diffs.sort((x, y) => x.pos - y.pos || (x.kind === 'ins' ? -1 : 1));
  // coverage classes and runs
  const cls = new Uint8Array(n); const cnt = [0, 0, 0, 0];
  for (let i = 0; i < n; i++) { const k = fwd[i] && rev[i] ? COV.BOTH : (fwd[i] || rev[i]) ? COV.ONE : any[i] ? COV.LOW : COV.NONE; cls[i] = k; cnt[k]++; }
  const segs = []; for (let i = 0; i < n;) { let j = i; while (j < n && cls[j] === cls[i]) j++; segs.push({ start: i, len: j - i, cls: cls[i] }); i = j; }
  // feature verdicts
  const feats = doc.features.filter(f => f.type !== 'source').map(f => {
    const k = [0, 0, 0, 0]; for (const [p, q] of rangeParts(f, n)) for (let i = p; i < q; i++) k[cls[i]]++;
    const L = f.len || 1, cov = (k[COV.ONE] + k[COV.BOTH]) / L;
    const status = k[COV.BOTH] === L ? 'both' : cov >= 0.999 ? 'one' : cov > 0 ? 'partial' : (k[COV.LOW] ? 'low' : 'none');
    const fd = diffs.filter(d => inRange(d.pos, f, n));
    return { f, status, cov, both: k[COV.BOTH] / L, diffs: fd };
  }).sort((x, y) => x.f.start - y.f.start);
  const diffAt = new Map(), insDiffAt = new Map(); diffs.forEach(d => (d.kind === 'ins' ? insDiffAt : diffAt).set(d.pos, d));
  return (c.tsum = { sig, n, reads, fwd, rev, any, cls, segs, cnt, cons, consIns, diffs, diffAt, insDiffAt, feats, sure: diffs.filter(d => d.sure).length });
}
function gapQ(a, D, o) { let l = o - 1, r = o + 1; while (l >= 0 && a.refRead[l] < 0) l--; while (r < a.len && a.refRead[r] < 0) r++; const ql = l >= 0 ? D.qual[a.refRead[l]] : 99, qr = r < a.len ? D.qual[a.refRead[r]] : 99; const q = Math.min(ql, qr); return q === 99 ? 0 : q; }
const covColor = k => k === COV.BOTH ? (THEME.good || '#4f9472') : k === COV.ONE ? (THEME.warn || '#b98326') : k === COV.LOW ? (THEME.bad || '#c06262') : (THEME.line2 || '#c9d2dd');
const covName = k => ['not covered', 'covered only by low-quality bases', 'covered on one strand', 'covered on both strands'][k];
function covHover(doc, pos) {
  const S = traceSummary(doc); if (!S.reads.length || pos == null || pos >= S.n) return '';
  const c = S.cons.get(pos); const lines = [`Position ${fmt(pos + 1)}: ${covName(S.cls[pos])}`];
  if (c) { c.list.forEach(x => lines.push(`${x.t.name} ${x.strand === 1 ? '→' : '←'}  ${x.base === '-' ? 'gap' : x.base} · QV ${x.q}`)); lines.push(`Consensus ${c.base === '-' ? 'gap' : c.base}${c.base !== doc.seq[pos] ? ` (reference ${doc.seq[pos]})` : ''}`); }
  return lines.join('\n');
}

/* ---------- accepting read bases into the reference ---------- */
function applyDiffsRaw(doc, list) {
  // right to left, so earlier positions are not shifted; at the same position, change the base before inserting in front of it
  const order = list.slice().sort((x, y) => y.pos - x.pos || (x.kind === 'ins' ? 1 : -1) - (y.kind === 'ins' ? 1 : -1));
  for (const d of order) {
    const n = doc.seq.length;
    if (d.kind === 'sub') { if (doc.seq[d.pos] === d.refB) { doc.seq = doc.seq.slice(0, d.pos) + d.readB + doc.seq.slice(d.pos + 1); bump(doc); } }
    else if (d.kind === 'ins') applyInsert(doc, d.pos === 0 && doc.circular ? n : d.pos, d.readB);
    else if (d.kind === 'del') { if (doc.seq[d.pos] === d.refB) applyDelete(doc, { start: d.pos, len: 1 }); }
  }
}
function consensusFasta(doc) { // consensus over every covered stretch, including inserted bases
  const S = traceSummary(doc), n = S.n; let runs = [];
  for (let i = 0; i < n;) { if (S.cls[i] === COV.NONE) { i++; continue; } let j = i; while (j < n && S.cls[j] !== COV.NONE) j++; runs.push([i, j]); i = j; }
  const pos = runs.map(([a, b]) => { const p = []; for (let i = a; i < b; i++) p.push(i); return p; });
  if (doc.circular && pos.length > 1 && runs[0][0] === 0 && runs[runs.length - 1][1] === n) { const last = pos.pop(); pos[0] = last.concat(pos[0]); }
  return pos.map(p => { let sq = ''; p.forEach((i, k) => { const ins = S.consIns.get(i); if (ins && k > 0) sq += ins.bases; const c = S.cons.get(i); if (c && c.base !== '-') sq += c.base; }); return toFasta(`${doc.name}_consensus_${p[0] + 1}-${p[p.length - 1] + 1}`, sq, `${S.reads.length} read(s)`); }).join('');
}
function consensusDoc(doc) { const S = traceSummary(doc); const d = deserializeDoc(serializeDoc(doc)); d.traces = []; d.name = doc.name + ' (consensus)'; applyDiffsRaw(d, S.diffs.filter(x => x.sure)); d.dirty = true; return d; }
// d: { kind: 'sub' | 'ins' | 'del', pos, refB, readB } with the read base(s) on the top strand
function acceptDiffs(doc, list, label) {
  if (isLocked()) return lockedMsg();
  list = list.filter(d => d.kind === 'sub' || d.kind === 'ins' || d.kind === 'del'); if (!list.length) return;
  pushUndo(doc, label || (list.length === 1 ? 'Accept read base' : `Accept ${list.length} read bases`));
  applyDiffsRaw(doc, list);
  afterEdit(list.length === 1 ? `Accepted the read: ${diffText(list[0])} at position ${fmt(list[0].pos + 1)}` : `Accepted ${list.length} read differences`);
}

/* ---------- opening trace files ---------- */
function docFromTrace(t) {
  const D = trData(t); const [s, e] = D.trim[1] > D.trim[0] ? D.trim : [0, t.seq.length];
  const d = newDoc({ name: t.name, seq: t.seq.slice(s, e), circular: false });
  d.notes.description = `Sanger read ${t.file}${t.sample ? ' (sample ' + t.sample + ')' : ''}, bases ${s + 1}–${e} after quality trimming`;
  d.traces = [t]; return d;
}
function attachTraces(list, newDocs) {
  let target = (newDocs && newDocs.length ? newDocs[newDocs.length - 1] : null) || activeDoc();
  const msgs = []; let focusDoc = null, last = null; const undone = new Set();
  for (const t of list) {
    if (!target) { const d = docFromTrace(t); addDocs([d], true); target = focusDoc = d; last = t; msgs.push(`Opened ${t.name} as a new sequence (no file was open to align it to)`); continue; }
    let doc = target, a = alignTrace(doc, t);
    // a partial match (e.g. a shared lac or ori region) loses to another open file that matches most of the read
    if (a.fail || traceCover(t, a) < 0.6) { let best = a.fail ? null : { d: doc, s: a.score }; for (const d of state.docs) { if (d === doc) continue; const x = alignTrace(d, t); if (!x.fail && (!best || x.score > best.s * 1.3)) best = { d, s: x.score }; } if (best && best.d !== doc) { doc = best.d; a = alignTrace(doc, t); } }
    if (!undone.has(doc)) { pushUndo(doc, `Add trace ${t.name}`); undone.add(doc); }
    (doc.traces = doc.traces || []).push(t); last = t; focusDoc = focusDoc || doc;
    msgs.push(a.fail ? `${t.name}: no match in ${doc.name}. It is listed under Traces, where you can open it as its own sequence.` : `${t.name} aligned to ${doc.name} (${a.strand === 1 ? 'forward' : 'reverse'}), ${fmt(a.len)} bp, ${a.sure ? a.sure + ' difference' + (a.sure > 1 ? 's' : '') : 'no differences'}`);
  }
  if (focusDoc && focusDoc.id !== state.activeId) setActive(focusDoc.id);
  if (last) state.focus.traces = last.id;
  state.settings.show.traces = true; if (!state.settings.panel) { state.settings.panel = true; saveSettings(); }
  syncShowMenu(); switchTab('traces'); SV.key = ''; renderAll(); scheduleAutosave();
  msgs.forEach((m, i) => setTimeout(() => toast(m, /no match/.test(m)), i * 300));
}
function removeTrace(doc, t) {
  const label = `Remove trace ${t.name}`; pushUndo(doc, label);
  doc.traces = (doc.traces || []).filter(x => x !== t); SV.key = ''; renderAll(); scheduleAutosave();
  toast(`Removed ${t.name}`, false, { label: 'Undo', fn: () => { const top = doc._undo[doc._undo.length - 1]; if (!top || top.label !== label) return toast('Other changes were made since; use Undo in the toolbar.', true); if (activeDoc() !== doc) setActive(doc.id); doUndo(); } });
}

/* ---------- codon effect of a difference inside a CDS ---------- */
function diffEffect(doc, d) {
  const n = doc.seq.length; const out = [];
  for (const f of featuresAt(doc, d.pos)) {
    if (f.type !== 'CDS' && !f.translate) { out.push(esc(f.name)); continue; }
    if (d.kind === 'ins' || d.kind === 'del') { out.push(`${esc(f.name)}: frameshift`); continue; }
    if (d.kind !== 'sub') { out.push(esc(f.name)); continue; }
    const cp = cdsPhase(f); const dd = (f.strand === -1 ? mod(f.start + f.len - 1 - d.pos, n) : mod(d.pos - f.start, n)) - cp; const k = Math.floor(dd / 3), ph = dd % 3;
    if (dd < 0 || cp + k * 3 + 3 > f.len) { out.push(esc(f.name)); continue; }
    let c = subseq(doc, f.strand === -1 ? f.start + f.len - cp - 3 * k - 3 : f.start + cp + 3 * k, 3); if (f.strand === -1) c = revcomp(c);
    const nb = f.strand === -1 ? COMP[d.readB] : d.readB; const c2 = c.slice(0, ph) + nb + c.slice(ph + 1);
    const a1 = codonAA(c), a2 = codonAA(c2);
    out.push(`${esc(f.name)}: ${a1 === a2 ? `silent (${a1}${k + 1})` : `<b>${a1}${k + 1}${a2 === '*' ? '*' : a2}</b>${a2 === '*' ? ' (stop)' : ''}`}`);
  }
  return out.join(' · ');
}
const diffText = d => d.kind === 'ins' ? `+${d.readB}` : d.kind === 'del' ? `−${d.refB}` : d.kind === 'conflict' ? `${d.refB} or ${d.readB}` : `${d.refB} → ${d.readB}`;
const diffKind = d => ({ sub: 'Substitution', ins: 'Insertion', del: 'Deletion', amb: 'Ambiguous call', conflict: 'Reads disagree' })[d.kind];

/* ---------- quality sparkline ---------- */
function qualSpark(t, a, W = 260, H = 26) {
  const D = trData(t); const L = t.seq.length; const nb = Math.min(W / 2, L); const bw = W / nb; let s = `<svg class="qspark" viewBox="0 0 ${W} ${H}" width="100%" height="${H}" preserveAspectRatio="none" aria-label="Base quality along the read">`;
  for (let k = 0; k < nb; k++) { const i0 = Math.floor(k * L / nb), i1 = Math.max(i0 + 1, Math.floor((k + 1) * L / nb)); let q = 0; for (let i = i0; i < i1; i++) q += D.qual[i]; q /= (i1 - i0); const h = Math.max(1, Math.min(1, q / 60) * (H - 2)); s += `<rect x="${(k * bw).toFixed(2)}" y="${(H - h).toFixed(2)}" width="${Math.max(0.6, bw - 0.4).toFixed(2)}" height="${h.toFixed(2)}" fill="${qvCol(q)}"/>`; }
  const [ts, te] = D.trim; s += `<rect class="qout" x="0" y="0" width="${(ts / L * W).toFixed(1)}" height="${H}" fill="currentColor" opacity=".16"/><rect class="qout" x="${(te / L * W).toFixed(1)}" y="0" width="${((L - te) / L * W).toFixed(1)}" height="${H}" fill="currentColor" opacity=".16"/>`;
  s += `<rect class="qsel" x="${(ts / L * W).toFixed(1)}" y="0.5" width="${((te - ts) / L * W).toFixed(1)}" height="${H - 1}" fill="none" stroke="var(--accent)" stroke-width="1.2" vector-effect="non-scaling-stroke" ${t.range ? '' : 'stroke-dasharray="3 2" opacity=".7"'}/>`;
  if (a && !a.fail) a.diffs.filter(d => d.sure && d.b >= 0).forEach(d => { s += `<rect x="${(d.b / L * W - 0.75).toFixed(1)}" y="0" width="1.5" height="${H}" fill="#d64545"/>`; });
  return s + '</svg>';
}

/* ---------- side panel ---------- */
function panelTraces(el, doc) {
  const T = doc.traces || []; const n = doc.seq.length;
  el.innerHTML = `
  <div class="sec"><div class="row between"><h3>Sequencing traces (${T.length})</h3><button class="btn sm primary" id="trAdd">+ Add .ab1…</button></div>
  ${T.length ? `<div class="row" style="margin:-2px 0 8px"><button class="btn sm" id="trVar" title="Every difference between the reads and ${esc(doc.name)}, with its effect on the protein">Mutations and differences…</button></div>` : emptyHTML('<svg viewBox="0 0 28 24" width="20" height="18"><path d="M2 19c2 0 2.5-12 4.5-12S8.5 19 10.5 19s2-8 4-8 2 8 4 8 2.5-14 4.5-14S25 19 26 19" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"/></svg>', 'No sequencing traces', `Open Sanger files (.ab1) to check this construct. Each read is aligned to <b>${esc(doc.name)}</b> on both strands; differences and base quality appear on the map, in the sequence and in the trace viewer. You can also drop .ab1 files anywhere in this window.`, [['ab1', 'Add .ab1 files…', 1]])}
  ${traceSummaryHTML(doc)}
  <div class="list trlist">${T.map(t => {
    const a = alignTrace(doc, t), D = trData(t), on = state.focus.traces === t.id;
    const status = a.fail ? `<span class="chip">${esc(a.fail)}</span>` : a.sure ? `<span class="chip bad">${a.sure} difference${a.sure > 1 ? 's' : ''}</span>` : `<span class="chip good">No differences</span>`;
    const low = a.fail ? 0 : a.diffs.length - a.sure;
    return `<div class="item tr ${on ? 'on' : ''} ${t.visible === false ? 'hiddenf' : ''}" data-trace="${t.id}">
      <div class="trtop"><span class="nm" title="${esc(t.file)}">${esc(t.name)}</span>${a.fail ? '' : `<span class="trdir" title="${a.strand === 1 ? 'Forward read' : 'Reverse read'}">${a.strand === 1 ? '→' : '←'}</span>`}<span class="grow"></span>
        <button class="eye" data-treye="${t.id}" title="${t.visible === false ? 'Show' : 'Hide'} on map and sequence">${t.visible === false ? '○' : '●'}</button><button class="eye trx" data-trx="${t.id}" title="Remove this trace" aria-label="Remove ${esc(t.name)}">×</button></div>
      <div class="sub">${a.fail ? `${fmt(t.seq.length)} bases read` : `Aligned ${fmtRange(a, n)} · ${fmt(a.len)} bp · ${(a.identity * 100).toFixed(1)}% identity`}</div>
      ${!a.fail && traceCover(t, a) < 0.6 ? `<div class="small trwarn">Only ${Math.round(traceCover(t, a) * 100)}% of the good-quality read matches this sequence. The read may belong to a different construct.</div>` : ''}
      <div class="qwrap" data-qs="${t.id}" title="Drag along the bar to choose which part of the read is aligned">${qualSpark(t, a)}</div>
      <div class="small trrange">Aligned part of the read: bases ${fmt(D.trim[0] + 1)}–${fmt(D.trim[1])} · ${t.range ? `your selection <button class="linkbtn" data-trauto="${t.id}">Use automatic</button>` : `automatic (${({ blue: 'blue', yellow: 'blue + yellow', red: 'whole read' })[state.settings.trimQ || 'yellow']}) · drag on the bar to choose`}</div>
      <div class="trchips">${status}<span class="chip" title="Bases with quality value 20 or higher (1 error in 100 or better)">QV20+ ${fmt(D.q20)} b</span><span class="chip" title="Mean Phred quality value">mean QV ${D.meanQ.toFixed(0)}</span>${low ? `<span class="chip" title="Differences at bases with quality below 20, or ambiguous calls">${low} low-quality</span>` : ''}</div>
      <div class="row tracts"><button class="btn sm" data-trview="${t.id}">View trace</button>${a.fail ? '' : `<button class="btn sm ghost" data-trsel="${t.id}">Select region</button>`}<button class="btn sm ghost" data-trmore="${t.id}">More ▾</button></div>
      ${on && !a.fail ? diffTable(doc, t, a) : ''}
    </div>`; }).join('')}</div></div>
  ${T.length ? `<div class="sec small">QV is the Phred quality value of a base call: QV 20 means about 1 error in 100 bases, QV 30 about 1 in 1,000. Low-quality read ends (shaded in the bar) are trimmed before aligning. Differences at bases below QV 20 are listed separately as low quality.</div>` : ''}`;
  $('#trAdd', el).onclick = () => openFilePicker('.ab1,.abi', handleFiles); const tv = $('#trVar', el); if (tv) tv.onclick = () => variantsDialog(doc);
  el.querySelectorAll('.item.tr').forEach(it => { it.onmouseenter = () => setMapHL('read|' + it.dataset.trace); it.onmouseleave = () => setMapHL(null); });
  el.querySelectorAll('.item.tr').forEach(it => it.addEventListener('click', e => { if (e.target.closest('button,tr')) return; state.focus.traces = state.focus.traces === it.dataset.trace ? null : it.dataset.trace; renderSide(); }));
  const T_ = id => T.find(t => t.id === id);
  el.querySelectorAll('[data-trx]').forEach(b => b.onclick = () => removeTrace(doc, T_(b.dataset.trx)));
  el.querySelectorAll('[data-trauto]').forEach(b => b.onclick = () => { const t = T_(b.dataset.trauto); delete t.range; SV.key = ''; renderAll(); scheduleAutosave(); });
  el.querySelectorAll('[data-qs]').forEach(w => {
    const t = T_(w.dataset.qs), L = t.seq.length, svg = w.querySelector('svg'), sel = svg.querySelector('.qsel'); let d0 = null;
    const at = e => { const r = svg.getBoundingClientRect(); return clamp(Math.round((e.clientX - r.left) / r.width * L), 0, L); };
    const show = (a, b) => { const W = 260; sel.setAttribute('x', (Math.min(a, b) / L * W).toFixed(1)); sel.setAttribute('width', (Math.abs(b - a) / L * W).toFixed(1)); sel.removeAttribute('stroke-dasharray'); sel.setAttribute('opacity', 1); };
    w.onpointerdown = e => { e.preventDefault(); w.setPointerCapture(e.pointerId); d0 = at(e); show(d0, d0); };
    w.onpointermove = e => { if (d0 != null) { show(d0, at(e)); w.title = `Bases ${fmt(Math.min(d0, at(e)) + 1)}–${fmt(Math.max(d0, at(e)))}`; } };
    w.onpointerup = e => { if (d0 == null) return; const a = Math.min(d0, at(e)), b = Math.max(d0, at(e)); d0 = null; if (b - a < 20) { renderSide(); return; } t.range = [a, b]; SV.key = ''; renderAll(); scheduleAutosave(); const x = alignTrace(doc, t); toast(x.fail ? `${t.name}: bases ${fmt(a + 1)}–${fmt(b)} do not match ${doc.name}` : `${t.name}: aligned bases ${fmt(a + 1)}–${fmt(b)}, ${x.sure ? x.sure + ' difference(s)' : 'no differences'}`, !!x.fail); };
  });
  el.querySelectorAll('[data-treye]').forEach(b => b.onclick = () => { const t = T_(b.dataset.treye); t.visible = t.visible === false; SV.key = ''; renderAll(); scheduleAutosave(); });
  el.querySelectorAll('[data-trview]').forEach(b => b.onclick = () => openTraceViewer(doc, T_(b.dataset.trview)));
  el.querySelectorAll('[data-trsel]').forEach(b => b.onclick = () => { const a = alignTrace(doc, T_(b.dataset.trsel)); setSel(doc, traceSpan(a), 'panel'); });
  el.querySelectorAll('[data-trmore]').forEach(b => b.onclick = e => {
    const t = T_(b.dataset.trmore); const m = $('#ctxmenu'); m.innerHTML = ''; e.stopPropagation();
    const items = [['Open read as a new sequence', () => addDocs([docFromTrace({ ...clone(t), id: uid() })])], ['Save read as FASTA (trimmed)', () => saveRead(t, 'fasta')], ['Save read as FASTQ (with quality values)', () => saveRead(t, 'fastq')], '-', ['Remove trace', () => removeTrace(doc, t)]];
    items.forEach(x => { if (x === '-') { m.appendChild(document.createElement('hr')); return; } const bb = document.createElement('button'); bb.textContent = x[0]; bb.onclick = () => { m.hidden = true; x[1](); }; m.appendChild(bb); });
    m.hidden = false; const r = b.getBoundingClientRect(); m.style.left = Math.min(r.left, innerWidth - m.offsetWidth - 6) + 'px'; m.style.top = Math.min(r.bottom + 4, innerHeight - m.offsetHeight - 6) + 'px';
  });
  el.querySelectorAll('tr[data-doff]').forEach(r => {
    const t = T_(r.dataset.tid); const a = alignTrace(doc, t); const d = a.diffs[+r.dataset.di];
    r.onclick = e => { if (e.target.closest('button')) return; setSel(doc, { start: d.pos, len: d.kind === 'ins' ? 0 : 1 }, 'panel'); };
    r.ondblclick = e => { if (e.target.closest('button')) return; openTraceViewer(doc, t, +r.dataset.di); };
    const ab = r.querySelector('[data-racc]'); if (ab) ab.onclick = () => acceptDiffs(doc, [d]);
  });
  bindTraceSummary(el, doc);
}
function traceSummaryHTML(doc) {
  const S = traceSummary(doc); if (!S.reads.length) return '';
  const n = S.n, W = 300, pc = k => (100 * S.cnt[k] / n);
  // whole-sequence bar: coverage on top, features below, red ticks at consensus differences
  let bar = `<svg class="covbar" viewBox="0 0 ${W} 30" width="100%" height="30" preserveAspectRatio="none">`;
  S.segs.forEach(g => { bar += `<rect x="${(g.start / n * W).toFixed(2)}" y="2" width="${Math.max(0.4, g.len / n * W).toFixed(2)}" height="9" fill="${covColor(g.cls)}" ${g.cls === COV.NONE ? 'opacity=".55"' : ''}/>`; });
  doc.features.filter(f => f.type !== 'source' && f.visible !== false).forEach((f, i) => rangeParts(f, n).forEach(([a, b]) => { bar += `<rect x="${(a / n * W).toFixed(2)}" y="${15 + (i % 2) * 6}" width="${Math.max(0.6, (b - a) / n * W).toFixed(2)}" height="4.5" fill="${featColor(f)}" rx="1"/>`; }));
  S.diffs.filter(d => d.sure).forEach(d => { bar += `<rect x="${(d.pos / n * W - 0.6).toFixed(2)}" y="0" width="1.2" height="13" fill="#d64545"/>`; });
  bar += '</svg>';
  const fc = st => ({ both: '<span class="chip good">Both strands</span>', one: '<span class="chip warn">One strand</span>', low: '<span class="chip bad">Low quality only</span>', none: '<span class="chip">Not covered</span>' })[st];
  const covered = S.feats.filter(x => x.status !== 'none'), uncovered = S.feats.length - covered.length;
  const showAll = state.covAllFeats; const rows = showAll ? S.feats : covered;
  const conf = S.diffs.filter(d => d.sure), conflicts = S.diffs.filter(d => d.status === 'conflict').length;
  return `<div class="card trsum">
    <div class="row between"><b>Coverage of ${esc(doc.name)}</b><span class="small">${S.reads.length} read${S.reads.length > 1 ? 's' : ''}</span></div>
    ${bar}
    <div class="covlegend"><span><i style="background:${covColor(COV.BOTH)}"></i>Both strands ${pc(COV.BOTH).toFixed(0)}%</span><span><i style="background:${covColor(COV.ONE)}"></i>One strand ${pc(COV.ONE).toFixed(0)}%</span>${S.cnt[COV.LOW] ? `<span><i style="background:${covColor(COV.LOW)}"></i>Low quality ${pc(COV.LOW).toFixed(0)}%</span>` : ''}<span><i style="background:${covColor(COV.NONE)}"></i>Not covered ${pc(COV.NONE).toFixed(0)}%</span></div>
    ${S.feats.length ? `<table class="tbl covfeat"><tr><th>Feature</th><th>Coverage</th><th>Consensus</th></tr>${rows.map(x => { const nd = x.diffs.filter(d => d.sure).length, nc = x.diffs.filter(d => d.status === 'conflict').length; return `<tr data-covf="${x.f.id}" class="${x.status === 'none' ? 'dim' : ''}" title="${esc(x.f.name)}: ${x.status === 'both' ? 'confirmed on both strands' : x.status === 'one' ? 'covered by reads on one strand only' : x.status === 'partial' ? Math.round(x.cov * 100) + '% covered by good-quality bases' : x.status === 'low' ? 'only low-quality bases' : 'no reads'}${x.status !== 'none' ? (nd ? `, ${nd} difference(s)` : ', no differences') : ''}"><td><span class="swatch" style="background:${featColor(x.f)}"></span> ${esc(x.f.name)}</td><td>${x.status === 'partial' ? `<span class="chip warn">${Math.round(x.cov * 100)}% covered</span>` : fc(x.status)}</td><td>${x.status === 'none' ? '<span class="small">—</span>' : nd ? `<span class="chip bad">${nd} difference${nd > 1 ? 's' : ''}</span>` : nc ? `<span class="chip warn">${nc} conflict${nc > 1 ? 's' : ''}</span>` : '<span class="chip good">No differences</span>'}</td></tr>`; }).join('')}</table>
    ${uncovered ? `<button class="linkbtn small" id="covAll">${showAll ? 'Hide' : 'Show'} ${uncovered} feature${uncovered > 1 ? 's' : ''} without reads</button>` : ''}` : ''}
    <div class="row between" style="margin-top:10px"><b>Consensus of all reads</b><span class="small">${conf.length ? `${conf.length} confirmed difference${conf.length > 1 ? 's' : ''}` : 'no confirmed differences'}${conflicts ? ` · ${conflicts} where reads disagree` : ''}</span></div>
    ${S.diffs.length ? `<table class="tbl trdiffs consdiffs"><tr><th>Position</th><th>Change</th><th title="Reads that agree / reads covering the position">Reads</th><th>QV</th><th>Where</th><th></th></tr>${S.diffs.slice(0, 300).map((d, i) => `<tr data-cdi="${i}" class="${d.sure ? '' : 'lowq'}" title="${diffKind(d)} · ${d.status === 'confirmed' ? `supported by ${d.agree} of ${d.total} read(s)${d.strands > 1 ? ' on both strands' : ''}` : d.status === 'conflict' ? (d.kind === 'conflict' ? 'the consensus keeps the reference, but a good-quality read disagrees: check the trace' : 'the reads disagree here: check the traces') : 'low quality'} · double-click to open the best trace here"><td>${fmt(d.pos + 1)}</td><td class="mono">${diffText(d)}</td><td>${d.kind === 'conflict' ? `${d.total - d.agree}/${d.total} ref` : `${d.agree}/${d.total}`}${d.strands > 1 && d.kind !== 'conflict' ? ' ⇄' : ''}${d.status === 'conflict' ? ' <span class="chip warn">disagree</span>' : ''}</td><td>${d.q}</td><td>${diffEffect(doc, d) || '<span class="small">—</span>'}</td><td>${d.kind === 'amb' || d.kind === 'conflict' ? '' : `<button class="btn xs" data-cacc="${i}" title="Change the reference to match the reads">Accept</button>`}</td></tr>`).join('')}</table>` : `<div class="small trnone">All reads agree with the reference wherever they cover it.</div>`}
    <div class="row tracts" style="margin-top:8px">${conf.length ? `<button class="btn sm primary" id="consAll" title="Change the reference at every confirmed difference (one Undo step)">Accept all confirmed (${conf.length})</button>` : ''}<button class="btn sm ghost" id="consFa">Save consensus FASTA</button><button class="btn sm ghost" id="consDoc" title="A copy of ${esc(doc.name)} with the confirmed differences applied">Open as new sequence</button></div>
  </div>`;
}
function bindTraceSummary(el, doc) {
  const S = traceSummary(doc); if (!S.reads.length) return;
  const ca = $('#covAll', el); if (ca) ca.onclick = () => { state.covAllFeats = !state.covAllFeats; renderSide(); };
  el.querySelectorAll('[data-covf]').forEach(r => { const f = doc.features.find(x => x.id === r.dataset.covf); r.onclick = () => f && setSel(doc, { start: f.start, len: f.len }, 'panel'); r.onmouseenter = () => setMapHL('feature|' + r.dataset.covf); r.onmouseleave = () => setMapHL(null); });
  el.querySelectorAll('tr[data-cdi]').forEach(r => { const d = S.diffs[+r.dataset.cdi]; r.onclick = e => { if (e.target.closest('button')) return; setSel(doc, { start: d.pos, len: d.kind === 'ins' ? 0 : 1 }, 'panel'); }; r.ondblclick = e => { if (e.target.closest('button')) return; const best = d.reads[0]; if (best) openTraceViewer(doc, best.t, null, d.pos); }; });
  el.querySelectorAll('[data-cacc]').forEach(b => b.onclick = () => acceptDiffs(doc, [S.diffs[+b.dataset.cacc]]));
  const all = $('#consAll', el); if (all) all.onclick = () => acceptDiffs(doc, S.diffs.filter(d => d.sure), 'Accept all confirmed differences');
  $('#consFa', el).onclick = () => download(safeName(doc.name) + '_consensus.fasta', consensusFasta(doc));
  $('#consDoc', el).onclick = () => addDocs([consensusDoc(doc)]);
  const bar = $('.covbar', el); if (bar) { bar.style.cursor = 'pointer'; bar.onclick = e => { const r = bar.getBoundingClientRect(); setSel(doc, { start: clamp(Math.floor((e.clientX - r.left) / r.width * S.n), 0, S.n - 1), len: 0 }, 'panel'); }; }
}
function diffTable(doc, t, a) {
  if (!a.diffs.length) return `<div class="small trnone">The read matches the reference over the whole aligned region.</div>`;
  const rows = a.diffs.map((d, i) => ({ d, i })).sort((x, y) => (y.d.sure - x.d.sure) || (x.d.off - y.d.off)).slice(0, 200);
  return `<table class="tbl trdiffs"><tr><th>Position</th><th>Change</th><th>QV</th><th>Where</th><th></th></tr>${rows.map(({ d, i }) => `<tr data-doff="${d.off}" data-di="${i}" data-tid="${t.id}" class="${d.sure ? '' : 'lowq'}" title="${diffKind(d)}${d.sure ? '' : ' (low quality)'} · double-click to open the trace here"><td>${fmt(d.pos + 1)}</td><td class="mono">${diffText(d)}</td><td>${d.q}</td><td>${diffEffect(doc, d) || '<span class="small">—</span>'}</td><td>${d.kind === 'amb' ? '' : `<button class="btn xs" data-racc="${i}" title="Change the reference to match this read">Accept</button>`}</td></tr>`).join('')}</table>${a.diffs.length > 200 ? `<div class="small">Showing 200 of ${a.diffs.length}.</div>` : ''}`;
}
function saveRead(t, kind) {
  const D = trData(t); const [s, e] = D.trim[1] > D.trim[0] ? D.trim : [0, t.seq.length]; const sq = t.seq.slice(s, e);
  if (kind === 'fasta') download(safeName(t.name) + '.fasta', toFasta(t.name, sq, `trimmed ${s + 1}-${e} of ${t.seq.length}`));
  else { let q = ''; for (let i = s; i < e; i++) q += String.fromCharCode(33 + Math.min(93, D.qual[i])); download(safeName(t.name) + '.fastq', `@${t.name.replace(/\s+/g, '_')} trimmed ${s + 1}-${e}\n${sq}\n+\n${q}\n`); }
}

/* ---------- trace viewer ---------- */
function openTraceViewer(doc, t, diffIndex, atPos) {
  const D = trData(t); const a = alignTrace(doc, t); const ok = a && !a.fail; const flip = ok && a.strand === -1; const L = t.seq.length, np = t.npts, n = doc.seq.length;
  // per read base: reference position (or -1), plus reference bases missing from the read
  const refOf = new Int32Array(L).fill(-1); const dels = [];
  if (ok) { for (let o = 0; o < a.len; o++) { const b = a.refRead[o]; if (b >= 0) refOf[b] = mod(a.start + o, n); else dels.push(o); } }
  const diffs = ok ? a.diffs.map((d, i) => ({ ...d, i })).sort((x, y) => x.off - y.off) : [];
  const st = { zx: 2.2, vs: 1, showQ: true, showRef: ok, cur: -1, sa: null, sb: null };
  const ord = ok ? diffs : [];
  openModal({
    title: `Trace · ${esc(t.name)}`, wide: true, cls: 'tvmodal', body: `
    <div class="tvbar">
      <span class="small">${esc(t.file)}${t.sample ? ' · sample ' + esc(t.sample) : ''}${t.machine ? ' · ' + esc(t.machine) : ''}${t.date ? ' · ' + esc(t.date) : ''} · ${fmt(L)} bases${ok ? ` · ${a.strand === 1 ? 'forward' : 'reverse'} read, shown ${flip ? 'reverse-complemented ' : ''}along ${esc(doc.name)}` : ''}</span>
    </div>
    <div class="tvbar">
      <label class="tvctl">Zoom <input type="range" id="tvZoom" min="0.5" max="7" step="0.1" value="${st.zx}"></label>
      <label class="tvctl">Peak height <input type="range" id="tvVs" min="0.3" max="4" step="0.05" value="1"></label>
      <label class="tvctl"><input type="checkbox" id="tvQ" checked> Quality values</label>
      ${ok ? `<label class="tvctl"><input type="checkbox" id="tvRef" checked> Reference</label>` : ''}
      <span class="grow"></span>
      <button class="btn sm" id="tvCopy" disabled title="Copy the selected bases (Ctrl+C)">Copy</button><button class="btn sm" id="tvUse" disabled title="Align only the selected part of the read">Align selection only</button>
      ${ok ? `<button class="btn sm" id="tvPrev" ${ord.length ? '' : 'disabled'}>◀ Previous difference</button><button class="btn sm" id="tvNext" ${ord.length ? '' : 'disabled'}>Next difference ▶</button>` : ''}
    </div>
    <div class="tvwrap" id="tvWrap" tabindex="0" aria-label="Chromatogram"><div class="tvinner" id="tvInner"><canvas id="tvCanvas"></canvas></div></div>
    <div class="tvinfo" id="tvInfo">${ok ? (ord.length ? `${ord.filter(d => d.sure).length} confident and ${ord.filter(d => !d.sure).length} low-quality difference(s). Use the buttons or ← → to step through them. Click a base for details, or drag across bases to select them.` : 'No differences to the reference. Click a base for details, or drag across bases to select them.') : esc(a?.fail || 'Not aligned') + '. Click a base for details, or drag across bases to select them.'}</div>
    <div class="tvlegend small"><span><i style="background:${BASE_COL.A}"></i>A</span><span><i style="background:${BASE_COL.C}"></i>C</span><span><i style="background:${THEME.dark ? '#d3dae3' : BASE_COL.G}"></i>G</span><span><i style="background:${BASE_COL.T}"></i>T</span><span class="sep"></span><span>Quality bars:</span><span><i style="background:${qvCol(40)}"></i>QV ≥ 30</span><span><i style="background:${qvCol(25)}"></i>20–29</span><span><i style="background:${qvCol(5)}"></i>&lt; 20</span><span><i class="hatch"></i>trimmed ends</span></div>`,
    onOpen: m => {
      const wrap = $('#tvWrap', m), inner = $('#tvInner', m), cv = $('#tvCanvas', m); const H = 330;
      const disp = p => flip ? (np - 1 - p) : p;                         // trace point -> display index
      const bx = b => disp(D.ploc[b]) * st.zx;                           // read base -> x in the full strip
      const shown = b => flip ? (COMP[t.seq[b]] || 'N') : t.seq[b];      // base as shown (complemented for reverse reads)
      const chan = L_ => flip ? COMP[L_] : L_;                           // channel drawn for a displayed letter
      const order = []; for (let b = 0; b < L; b++) order.push(b); if (flip) order.reverse(); // read bases left to right
      const size = () => { inner.style.width = Math.ceil(np * st.zx + 60) + 'px'; inner.style.height = H + 'px'; };
      const draw = () => {
        readTheme(); const W = wrap.clientWidth, dpr = devicePixelRatio || 1, sl = wrap.scrollLeft;
        if (cv.width !== Math.round(W * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); cv.style.width = W + 'px'; cv.style.height = H + 'px'; }
        const c = cv.getContext('2d'); c.setTransform(dpr, 0, 0, dpr, 0, 0); c.fillStyle = THEME.bg; c.fillRect(0, 0, W, H);
        const GUT = 40; const X = x => x - sl + GUT + 4; const yRul = 14, yRef = 34, yRead = 56, yQn = 74, top = 84, bot = H - 22, ch = bot - top;
        const pxBase = L > 1 ? Math.abs(bx(1) - bx(0)) || 12 * st.zx : 12;
        // trimmed ends
        const [ts, te] = D.trim; const tx0 = ts > 0 ? bx(ts) - pxBase / 2 : null, tx1 = te < L ? bx(te - 1) + pxBase / 2 : null;
        c.fillStyle = THEME.dark ? 'rgba(255,255,255,0.06)' : 'rgba(30,40,52,0.06)';
        if (tx0 != null) { if (flip) c.fillRect(X(tx0), 0, W, H); else c.fillRect(0, 0, X(tx0), H); }
        if (tx1 != null) { if (flip) c.fillRect(0, 0, X(tx1), H); else c.fillRect(X(tx1), 0, W, H); }
        // selected bases
        if (st.sa != null) { const lo = Math.min(st.sa, st.sb), hi = Math.max(st.sa, st.sb); const xa = X(bx(lo)), xb = X(bx(hi)); c.fillStyle = THEME.sel; c.fillRect(Math.min(xa, xb) - pxBase / 2, 0, Math.abs(xb - xa) + pxBase, H); }
        // difference columns
        ord.forEach((d, k) => { if (d.b < 0) return; const x = X(bx(d.b)); if (x < -20 || x > W + 20) return; c.fillStyle = k === st.cur ? 'rgba(214,69,69,0.22)' : d.sure ? 'rgba(214,69,69,0.10)' : 'rgba(224,180,76,0.13)'; c.fillRect(x - pxBase / 2, 0, pxBase, H); });
        // visible read bases
        const vis = order.filter(b => { const x = X(bx(b)); return x > -30 && x < W + 30; });
        // quality bars
        if (st.showQ) vis.forEach(b => { const q = D.qual[b]; const h = Math.min(1, q / 60) * ch * 0.92; c.fillStyle = qvCol(q); c.globalAlpha = 0.17; c.fillRect(X(bx(b)) - Math.max(1.5, pxBase * 0.36), bot - h, Math.max(3, pxBase * 0.72), h); c.globalAlpha = 1; });
        // chromatogram
        const p0 = Math.max(0, Math.floor((sl - 40) / st.zx)), p1 = Math.min(np - 1, Math.ceil((sl + W) / st.zx));
        for (const Lt of 'ACGT') {
          const data = D.ch[chan(Lt)]; c.strokeStyle = baseCol(Lt); c.lineWidth = 1.25; c.beginPath();
          for (let k = p0; k <= p1; k++) { const p = flip ? np - 1 - k : k; const v = Math.max(0, data[p] || 0); const y = bot - Math.min(1.1, v * st.vs / D.scale) * ch; const x = X(k * st.zx); k === p0 ? c.moveTo(x, y) : c.lineTo(x, y); }
          c.stroke();
        }
        c.strokeStyle = THEME.line; c.beginPath(); c.moveTo(0, bot + 0.5); c.lineTo(W, bot + 0.5); c.stroke();
        // base calls, quality numbers, reference
        const fs = clamp(pxBase * 0.85, 8, 15); c.textAlign = 'center'; c.textBaseline = 'middle';
        vis.forEach(b => {
          const x = X(bx(b)), q = D.qual[b], B = shown(b); const r = refOf[b]; const refB = r >= 0 ? doc.seq[r] : null; const isIns = ok && r < 0 && b >= a.readFrom && b <= a.readTo;
          const mism = ok && refB != null && refB !== B;
          if (mism || isIns) { c.fillStyle = diffRed(); c.beginPath(); c.roundRect ? c.roundRect(x - fs * 0.55, yRead - fs * 0.62, fs * 1.1, fs * 1.24, 3) : c.rect(x - fs * 0.55, yRead - fs * 0.62, fs * 1.1, fs * 1.24); c.fill(); }
          c.font = `600 ${fs}px ${THEME.mono}`; c.fillStyle = mism || isIns ? '#fff' : baseCol(B); c.globalAlpha = q < 20 && !(mism || isIns) ? 0.5 : 1; c.fillText(B, x, yRead + 0.5); c.globalAlpha = 1;
          if (st.showQ && pxBase >= 15) { c.font = `${Math.min(10, fs * 0.75)}px ${THEME.font}`; c.fillStyle = THEME.muted; c.fillText(q, x, yQn); }
          if (st.showRef && ok) { c.font = `${fs}px ${THEME.mono}`; if (refB != null) { c.fillStyle = mism ? diffRed() : THEME.muted; c.fillText(refB, x, yRef); } else if (isIns) { c.fillStyle = diffRed(); c.fillText('–', x, yRef); } }
        });
        // reference bases missing from the read (deletions): drawn between neighbouring read bases
        if (st.showRef && ok) dels.forEach(o => {
          let lb = -1, rb2 = -1; for (let k = o - 1; k >= 0 && lb < 0; k--) lb = a.refRead[k]; for (let k = o + 1; k < a.len && rb2 < 0; k++) rb2 = a.refRead[k];
          if (lb < 0 || rb2 < 0) return; const x = X((bx(lb) + bx(rb2)) / 2); if (x < -20 || x > W + 20) return;
          c.font = `${fs}px ${THEME.mono}`; c.fillStyle = diffRed(); c.fillText(doc.seq[mod(a.start + o, n)], x, yRef); c.fillText('–', x, yRead);
        });
        // rulers: reference positions on top, read positions at the bottom
        c.font = `${Math.max(9, Math.min(11, fs * 0.8))}px ${THEME.font}`; c.fillStyle = THEME.faint;
        const every = pxBase >= 18 ? 5 : pxBase >= 9 ? 10 : 20;
        vis.forEach(b => { const x = X(bx(b)); if ((b + 1) % every === 0) c.fillText(fmt(b + 1), x, H - 9); const r = refOf[b]; if (ok && r >= 0 && (r + 1) % every === 0) { c.fillStyle = THEME.muted; c.fillText(fmt(r + 1), x, yRul); c.fillStyle = THEME.faint; } });
        c.fillStyle = THEME.bg; c.fillRect(0, 0, GUT, bot); c.strokeStyle = THEME.line; c.beginPath(); c.moveTo(GUT + 0.5, 0); c.lineTo(GUT + 0.5, bot); c.stroke();
        c.textAlign = 'left'; c.fillStyle = THEME.faint; c.font = `${10.5}px ${THEME.font}`;
        if (ok && st.showRef) c.fillText('ref', 6, yRef); c.fillText('read', 6, yRead); if (st.showQ && pxBase >= 15) c.fillText('QV', 6, yQn); if (ok) c.fillText('pos', 6, yRul);
      };
      const info = $('#tvInfo', m);
      const bindAccept = d => { const b = $('#tvAcc', m); if (b) b.onclick = () => { closeModal(null); acceptDiffs(doc, [d]); openTraceViewer(doc, t, null, d.pos); }; };
      const goto = k => { if (!ord.length) return; st.cur = (k + ord.length) % ord.length; const d = ord[st.cur]; let b = d.b; if (b < 0) { for (let o = d.off; o >= 0 && b < 0; o--) b = a.refRead[o]; } if (b < 0) b = 0; wrap.scrollLeft = bx(b) - wrap.clientWidth / 2 + 44; info.innerHTML = `Difference ${st.cur + 1} of ${ord.length}: <b>${diffKind(d)}</b> at position <b>${fmt(d.pos + 1)}</b> · reference ${d.refB}, read ${d.readB} · QV ${d.q}${d.sure ? '' : ' (low quality)'}${diffEffect(doc, d) ? ' · ' + diffEffect(doc, d) : ''}${d.kind !== 'amb' ? ' <button class="btn xs" id="tvAcc" title="Change the reference to match this read">Accept read base</button>' : ''}`; bindAccept(d); setSel(doc, { start: d.pos, len: d.kind === 'ins' ? 0 : 1 }, 'panel'); draw(); };
      size(); draw(); wrap.addEventListener('scroll', () => requestAnimationFrame(draw));
      wrap.addEventListener('wheel', e => { if (Math.abs(e.deltaY) > Math.abs(e.deltaX)) { e.preventDefault(); if (e.ctrlKey) { const mid = wrap.scrollLeft + e.clientX - wrap.getBoundingClientRect().left; const z0 = st.zx; st.zx = clamp(st.zx * Math.exp(-e.deltaY * 0.002), 0.5, 7); $('#tvZoom', m).value = st.zx; size(); wrap.scrollLeft = mid * st.zx / z0 - (e.clientX - wrap.getBoundingClientRect().left); } else wrap.scrollLeft += e.deltaY; draw(); } }, { passive: false });
      $('#tvZoom', m).oninput = e => { const mid = (wrap.scrollLeft + wrap.clientWidth / 2) / st.zx; st.zx = +e.target.value; size(); wrap.scrollLeft = mid * st.zx - wrap.clientWidth / 2; draw(); };
      $('#tvVs', m).oninput = e => { st.vs = +e.target.value; draw(); };
      $('#tvQ', m).onchange = e => { st.showQ = e.target.checked; draw(); };
      if (ok) { $('#tvRef', m).onchange = e => { st.showRef = e.target.checked; draw(); }; const pv = $('#tvPrev', m), nx = $('#tvNext', m); if (pv) pv.onclick = () => goto(st.cur - 1); if (nx) nx.onclick = () => goto(st.cur + 1); }
      // keys are caught on the dialog element, which is shared by all dialogs: each handler removes itself once this viewer is closed
      const onKey = h => { const fn = e => { if (!wrap.isConnected) { m.removeEventListener('keydown', fn); return; } h(e); }; m.addEventListener('keydown', fn); };
      onKey(e => { if (e.target.matches('input,select')) return; if (e.key === 'ArrowRight' && ord.length) { e.preventDefault(); goto(st.cur + 1); } else if (e.key === 'ArrowLeft' && ord.length) { e.preventDefault(); goto(st.cur - 1); } });
      // drag across bases to select them; Ctrl+C copies them as shown (reverse reads are shown reverse-complemented)
      const baseAt = e => { const x = e.clientX - wrap.getBoundingClientRect().left + wrap.scrollLeft - 44; let best = -1, bd = 1e9; for (let b = 0; b < L; b++) { const dd = Math.abs(bx(b) - x); if (dd < bd) { bd = dd; best = b; } } return best; };
      const selText = () => { if (st.sa == null) return ''; const lo = Math.min(st.sa, st.sb), hi = Math.max(st.sa, st.sb); const sq = t.seq.slice(lo, hi + 1); return flip ? revcomp(sq) : sq; };
      const copySelection = () => { const sq = selText(); if (sq) copyText(sq, `Copied ${fmt(sq.length)} bases from ${t.name}${flip ? ' (reverse-complemented, as shown)' : ''}`); };
      const btnCopy = $('#tvCopy', m), btnUse = $('#tvUse', m);
      const selInfo = () => { const lo = Math.min(st.sa, st.sb), hi = Math.max(st.sa, st.sb); btnCopy.disabled = btnUse.disabled = false; info.innerHTML = `Selected <b>${fmt(hi - lo + 1)}</b> bases (read bases ${fmt(lo + 1)}–${fmt(hi + 1)}). Press <kbd>Ctrl</kbd>+<kbd>C</kbd> or <b>Copy</b> to copy them, or <b>Align selection only</b> to align just this part.`; };
      btnCopy.onclick = copySelection;
      btnUse.onclick = () => { const lo = Math.min(st.sa, st.sb), hi = Math.max(st.sa, st.sb); if (hi - lo < 20) return toast('Select at least 20 bases to align.', true); t.range = [lo, hi + 1]; SV.key = ''; renderAll(); scheduleAutosave(); closeModal(null); const x = alignTrace(doc, t); toast(x.fail ? `${t.name}: bases ${fmt(lo + 1)}–${fmt(hi + 1)} do not match ${doc.name}` : `${t.name}: aligned bases ${fmt(lo + 1)}–${fmt(hi + 1)}, ${x.sure ? x.sure + ' difference(s)' : 'no differences'}`, !!x.fail); openTraceViewer(doc, t); };
      onKey(e => { if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'c' && st.sa != null && !e.target.matches('input,textarea')) { e.preventDefault(); copySelection(); } else if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'a' && !e.target.matches('input,textarea')) { e.preventDefault(); st.sa = 0; st.sb = L - 1; selInfo(); draw(); } });
      let pd = null;
      wrap.addEventListener('pointerdown', e => { if (e.button !== 0 || e.clientY - wrap.getBoundingClientRect().top > wrap.clientHeight) return; const b = baseAt(e); if (b < 0) return; pd = { b, x: e.clientX }; wrap.setPointerCapture(e.pointerId); });
      wrap.addEventListener('pointermove', e => { if (!pd) return; if (Math.abs(e.clientX - pd.x) > 4) { st.sa = pd.b; st.sb = baseAt(e); draw(); const r = wrap.getBoundingClientRect(); if (e.clientX > r.right - 30) wrap.scrollLeft += 14; else if (e.clientX < r.left + 30) wrap.scrollLeft -= 14; } });
      wrap.addEventListener('pointerup', e => { const d = pd; pd = null; if (!d) return; if (Math.abs(e.clientX - d.x) > 4) { st.sb = baseAt(e); selInfo(); draw(); return; } st.sa = st.sb = null; btnCopy.disabled = btnUse.disabled = true; draw(); baseInfo(d.b); });
      const baseInfo = best => {
        if (best < 0) return; const r = refOf[best]; const q = D.qual[best];
        let acc = null; // a mismatch or an inserted base can be accepted into the reference
        if (ok && r >= 0 && 'ACGT'.includes(shown(best)) && doc.seq[r] !== shown(best)) acc = { kind: 'sub', pos: r, refB: doc.seq[r], readB: shown(best) };
        else if (ok && r < 0 && best >= a.readFrom && best <= a.readTo) for (const [off, list] of a.ins) if (list.includes(best)) acc = { kind: 'ins', pos: mod(a.start + off, n), refB: '-', readB: list.map(shown).join('') };
        info.innerHTML = `Read base <b>${fmt(best + 1)}</b>: <b>${shown(best)}</b> · QV <b>${q}</b> (${q >= 30 ? 'high' : q >= 20 ? 'fair' : 'low'} quality, about 1 error in ${fmt(Math.round(Math.pow(10, q / 10)))})${r >= 0 ? ` · reference position <b>${fmt(r + 1)}</b>: ${doc.seq[r]}${doc.seq[r] !== shown(best) ? ' <b style="color:' + diffRed() + '">mismatch</b>' : ''}` : ok && best >= a.readFrom && best <= a.readTo ? ' · <b style="color:' + diffRed() + '">not in the reference (insertion)</b>' : ok ? ' · outside the aligned region' : ''}${acc ? ` <button class="btn xs" id="tvAcc" title="Change the reference to match this read">Accept read base</button>` : ''}`;
        if (acc) bindAccept(acc);
        if (r >= 0) setSel(doc, { start: r, len: 1 }, 'panel');
      };
      new ResizeObserver(() => draw()).observe(wrap);
      // start position: a requested difference, the first confident one, or the start of the aligned region
      setTimeout(() => {
        if (diffIndex != null && ok) { const k = ord.findIndex(d => d.i === diffIndex); if (k >= 0) return goto(k); }
        if (atPos != null && ok) { const o = mod(atPos - a.start, n); let b = -1; for (let k = 0; k < 30 && b < 0; k++) b = a.refRead[o + k] ?? -1; if (b >= 0) { wrap.scrollLeft = bx(b) - wrap.clientWidth / 2 + 44; draw(); wrap.focus(); return; } }
        if (ok && ord.some(d => d.sure)) return goto(ord.findIndex(d => d.sure));
        const b0 = ok ? (flip ? a.readTo : a.readFrom) : D.trim[0]; wrap.scrollLeft = Math.max(0, bx(b0) - 40); draw(); wrap.focus();
      }, 20);
    }
  });
}
