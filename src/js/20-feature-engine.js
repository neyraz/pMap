/* ---------- feature matching engine ----------
   Finds library parts in a sequence, on both strands, at the DNA level and (for coding parts and peptide tags) at the
   protein level, so a codon-optimised copy of GFP is still recognised. It reports whether each hit covers the whole part
   ("complete") or only a piece of it ("partial", a fragment).

   featureEngine(job, progress) has no outside references on purpose: pMap runs it in a background worker built from its own
   source text (see runFeatureJob), and runs the very same function on the main thread when workers are not available.

   job = { seq, circular, maxMismatchPct, protein: true|false, lib: [ { id, name, type, d, aa, builtin } ] }
     d  = DNA of the part ('' for peptide tags);  aa = protein sequence of a coding part, or the peptide of a tag
   returns { hits, skipped } where skipped names the short peptide tags left out because they would match by chance in a sequence this long;
   each hit is { id, name, type, start, len, strand (1|-1), kind: 'dna'|'protein', ident, mm, cover, complete, libStart,
                   libEnd, libLen, frame, edge, builtin, alt: [ { name, ident } ] }
   start is 0-based on the forward strand; a hit that crosses the origin of a circular sequence has start + len > sequence length. */
function featureEngine(job, progress) {
  'use strict';
  const report = progress || function () { };
  const seq = job.seq, n = seq.length, circ = !!job.circular, lib = job.lib || [];
  const pct = job.maxMismatchPct == null ? 5 : job.maxMismatchPct;
  const dnaIdent = 1 - pct / 100, protIdent = pct === 0 ? 1 : 1 - Math.max(pct, 15) / 100;
  if (!n || !lib.length) return { hits: [], skipped: [] };

  /* ---- encode: A 0, C 1, G 2, T 3, anything else 4 ---- */
  const CODE = new Uint8Array(128).fill(4);
  'ACGT'.split('').forEach(function (b, i) { CODE[b.charCodeAt(0)] = i; CODE[b.toLowerCase().charCodeAt(0)] = i; });
  let maxL = 0;
  for (const e of lib) if (e.d && e.d.length > maxL) maxL = e.d.length;
  const N = circ ? n + Math.min(n, Math.max(maxL, 1)) - 1 + 1 : n;           // circular: look a little past the end, to catch parts that cross the origin
  const f = new Uint8Array(N), comp = [0, 0, 0, 0, 0];
  for (let i = 0; i < N; i++) { const c = seq.charCodeAt(circ ? i % n : i); f[i] = c < 128 ? CODE[c] : 4; if (i < n) comp[f[i]]++; }
  const r = new Uint8Array(N);
  for (let i = 0; i < N; i++) { const c = f[N - 1 - i]; r[i] = c > 3 ? 4 : 3 - c; }
  report(0.03);

  const raw = [];   // verified segments before they are merged and ranked
  let skippedPeptides = [];
  const OFF = 1 << 22, EMAX = 4096;

  /* ================= DNA ================= */
  const K = 12;
  const dEntries = [];
  lib.forEach(function (e, ei) { if (e.d && e.d.length >= 8 && e.d.length <= 300000) dEntries.push(ei); });
  const dCodes = {}, dIdx = new Map(), dBits = new Uint32Array(1 << 19);
  for (const ei of dEntries) {
    const d = lib[ei].d, L = d.length, c = new Uint8Array(L);
    for (let i = 0; i < L; i++) { const x = d.charCodeAt(i); c[i] = x < 128 ? CODE[x] : 4; }
    dCodes[ei] = c;
    let key = 0, valid = 0;
    for (let i = 0; i < L; i++) {
      if (c[i] > 3) { valid = 0; key = 0; continue; }
      key = ((key << 2) | c[i]) & 0xFFFFFF;
      if (++valid >= K) {
        dBits[key >>> 5] |= 1 << (key & 31);
        const v = ei * 1048576 + (i - K + 1);
        const l = dIdx.get(key); if (l) l.push(v); else dIdx.set(key, [v]);
      }
    }
  }
  const nk = ei => Math.max(1, lib[ei].d.length - K + 1);

  function scanDNA(a, strand, lo, hi) {
    const votes = new Map(); let key = 0, valid = 0;
    for (let i = 0; i < N; i++) {
      if ((i & 0x7FFFF) === 0) report(lo + (hi - lo) * 0.7 * (i / N));
      const c = a[i];
      if (c > 3) { valid = 0; key = 0; continue; }
      key = ((key << 2) | c) & 0xFFFFFF;
      if (++valid >= K && (dBits[key >>> 5] & (1 << (key & 31)))) {
        const list = dIdx.get(key); if (!list) continue;
        const p = i - K + 1;
        for (let t = 0; t < list.length; t++) {
          const v = list[t], ei = Math.floor(v / 1048576), pos = v - ei * 1048576;
          const k2 = (p - pos + OFF) * EMAX + ei;
          votes.set(k2, (votes.get(k2) || 0) + 1);
        }
      }
    }
    votes.forEach(function (cnt, k2) {
      const ei = k2 % EMAX, d = Math.floor(k2 / EMAX) - OFF, L = lib[ei].d.length;
      if (cnt < (L >= 100 ? 2 : Math.min(3, nk(ei)))) return;
      verifyDNA(a, strand, ei, d);
    });
    report(hi);
  }

  function verifyDNA(a, strand, ei, d) {
    const q = dCodes[ei], L = q.length;
    const js = Math.max(0, -d), je = Math.min(L, N - d);
    if (je - js < Math.min(L, 30)) return;
    let ls, le, m;
    if (L < 60) {                                    // short parts (primer sites, promoters, sites): the whole part, nothing less
      if (js !== 0 || je !== L) return;
      ls = 0; le = L; m = 0;
      for (let j = 0; j < L; j++) if (a[d + j] === q[j] && q[j] < 4) m++;
    } else {                                         // longer parts: best-scoring stretch on this diagonal (match +1, mismatch -2)
      let best = 0, cur = 0, cs = js, cm = 0; ls = -1; le = -1; m = 0;
      for (let j = js; j < je; j++) {
        if (a[d + j] === q[j] && q[j] < 4) { cur += 1; cm++; } else cur -= 2;
        if (cur <= 0) { cur = 0; cs = j + 1; cm = 0; } else if (cur > best) { best = cur; ls = cs; le = j + 1; m = cm; }
      }
      if (ls < 0) return;
      // a few bases at either end of the part may have been trimmed off by a mismatch: take them back if the sequence has them
      if (ls > 0 && ls <= 3 && js === 0) { for (let j = 0; j < ls; j++) if (a[d + j] === q[j] && q[j] < 4) m++; ls = 0; }
      if (le < L && L - le <= 3 && je === L) { for (let j = le; j < L; j++) if (a[d + j] === q[j] && q[j] < 4) m++; le = L; }
    }
    const len = le - ls, mm = len - m;
    if (len < Math.min(L, 40) || (L >= 60 && len < 0.15 * L)) return;
    if (m / len < dnaIdent - 1e-9) return;
    if (L < 60 && mm > Math.floor(L * pct / 100)) return;
    raw.push({ ei: ei, kind: 'dna', strand: strand, qs: d + ls, qe: d + le, ls: ls, le: le, m: m, L: L, frame: 0 });
  }

  report(0.05);
  scanDNA(f, 1, 0.05, 0.3);
  scanDNA(r, -1, 0.3, 0.55);

  /* ================= protein ================= */
  if (job.protein !== false) {
    const AAL = 'ACDEFGHIKLMNPQRSTVWY*', AAC = new Uint8Array(128).fill(21);
    for (let i = 0; i < AAL.length; i++) { AAC[AAL.charCodeAt(i)] = i; AAC[AAL.toLowerCase().charCodeAt(i)] = i; }
    const TCAG = 'TCAG', STD = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
    const codon = new Uint8Array(64).fill(21);
    for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) for (let k = 0; k < 4; k++) {
      const x = 'ACGT'.indexOf(TCAG[i]), y = 'ACGT'.indexOf(TCAG[j]), z = 'ACGT'.indexOf(TCAG[k]);
      codon[x * 16 + y * 4 + z] = AAC[STD.charCodeAt(16 * i + 4 * j + k)];
    }
    const KA = 5, skipped = [];
    const acgt = comp[0] + comp[1] + comp[2] + comp[3] || 1, gcf = (comp[1] + comp[2]) / acgt;
    const pBase = [(1 - gcf) / 2, gcf / 2, gcf / 2, (1 - gcf) / 2], pAA = {};      // A C G T (the two strands average out)
    for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) for (let k = 0; k < 4; k++) {
      const x = 'ACGT'.indexOf(TCAG[i]), y = 'ACGT'.indexOf(TCAG[j]), z = 'ACGT'.indexOf(TCAG[k]), a = STD[16 * i + 4 * j + k];
      pAA[a] = (pAA[a] || 0) + pBase[x] * pBase[y] * pBase[z];
    }
    const pCodes = {}, pIdx = new Map(), pBits = new Uint32Array(1 << 20), peps = [];
    lib.forEach(function (e, ei) {
      const aa = e.aa; if (!aa || aa.length < 4) return;
      const c = new Uint8Array(aa.length);
      for (let i = 0; i < aa.length; i++) c[i] = AAC[aa.charCodeAt(i)];
      pCodes[ei] = c;
      if (aa.length < 30) {                                       // peptide tags and protease sites: exact, the whole peptide
        // a short peptide turns up by chance in a long sequence: skip it when it would be expected more than 0.2 times, given
        // the base composition of THIS sequence (a GC-rich genome makes Leu, Val, Pro, Arg, Gly and Ala much more common)
        let pe = 2 * n; for (let i = 0; i < aa.length; i++) pe *= pAA[aa[i]] || 0;
        if (pe <= 0.2) peps.push(ei); else skipped.push(e.name);
        return;
      }
      let key = 0, valid = 0;
      for (let i = 0; i < c.length; i++) {
        if (c[i] > 20) { valid = 0; key = 0; continue; }
        key = ((key << 5) | c[i]) & 0x1FFFFFF;
        if (++valid >= KA) {
          pBits[key >>> 5] |= 1 << (key & 31);
          const v = ei * 1048576 + (i - KA + 1);
          const l = pIdx.get(key); if (l) l.push(v); else pIdx.set(key, [v]);
        }
      }
    });
    const pepKey = new Map(), pepBits = new Uint32Array(1 << 15);
    for (const ei of peps) {
      const c = pCodes[ei]; let key = 0; for (let i = 0; i < 4; i++) key = (key << 5) | c[i];
      pepBits[key >>> 5] |= 1 << (key & 31);
      const l = pepKey.get(key); if (l) l.push(ei); else pepKey.set(key, [ei]);
    }
    skippedPeptides = skipped;
    const haveProt = pIdx.size > 0, havePep = peps.length > 0;

    if (haveProt || havePep) {
      for (let s = 0; s < 2; s++) {
        const a = s === 0 ? f : r, strand = s === 0 ? 1 : -1;
        for (let fr = 0; fr < 3; fr++) {
          report(0.55 + 0.4 * ((s * 3 + fr) / 6));
          const M = Math.floor((N - fr) / 3), t = new Uint8Array(M);
          for (let i = 0, p = fr; i < M; i++, p += 3) {
            const x = a[p], y = a[p + 1], z = a[p + 2];
            t[i] = (x > 3 || y > 3 || z > 3) ? 21 : codon[x * 16 + y * 4 + z];
          }
          if (haveProt) {
            const votes = new Map(); let key = 0, valid = 0;
            for (let i = 0; i < M; i++) {
              const c = t[i];
              if (c > 20) { valid = 0; key = 0; continue; }
              key = ((key << 5) | c) & 0x1FFFFFF;
              if (++valid >= KA && (pBits[key >>> 5] & (1 << (key & 31)))) {
                const list = pIdx.get(key); if (!list) continue; const p = i - KA + 1;
                for (let q = 0; q < list.length; q++) {
                  const v = list[q], ei = Math.floor(v / 1048576), pos = v - ei * 1048576;
                  const k2 = (p - pos + OFF) * EMAX + ei; votes.set(k2, (votes.get(k2) || 0) + 1);
                }
              }
            }
            votes.forEach(function (cnt, k2) {
              if (cnt < 2) return;
              const ei = k2 % EMAX, d = Math.floor(k2 / EMAX) - OFF, q = pCodes[ei], L = q.length;
              const js = Math.max(0, -d), je = Math.min(L, M - d); if (je - js < 20) return;
              let best = 0, cur = 0, cs = js, cm = 0, ls = -1, le = -1, m = 0;
              for (let j = js; j < je; j++) {
                if (t[d + j] === q[j] && q[j] < 20) { cur += 1; cm++; } else cur -= 2;
                if (cur <= 0) { cur = 0; cs = j + 1; cm = 0; } else if (cur > best) { best = cur; ls = cs; le = j + 1; m = cm; }
              }
              if (ls < 0) return;
              if (ls > 0 && ls <= 2 && js === 0) { for (let j = 0; j < ls; j++) if (t[d + j] === q[j]) m++; ls = 0; }
              if (le < L && L - le <= 2 && je === L) { for (let j = le; j < L; j++) if (t[d + j] === q[j]) m++; le = L; }
              const len = le - ls; if (len < 20 || len < 0.15 * L || m / len < protIdent - 1e-9) return;
              raw.push({ ei: ei, kind: 'protein', strand: strand, qs: fr + 3 * (d + ls), qe: fr + 3 * (d + le), ls: ls, le: le, m: m, L: L, frame: fr, stopAfter: (d + le < M && t[d + le] === 20) });
            });
          }
          if (havePep) {
            for (let i = 0; i + 4 <= M; i++) {
              const c0 = t[i], c1 = t[i + 1], c2 = t[i + 2], c3 = t[i + 3];
              if (c0 > 20 || c1 > 20 || c2 > 20 || c3 > 20) continue;
              const key = (((((c0 << 5) | c1) << 5) | c2) << 5) | c3;
              if (!(pepBits[key >>> 5] & (1 << (key & 31)))) continue;
              const list = pepKey.get(key); if (!list) continue;
              for (const ei of list) {
                const q = pCodes[ei], L = q.length; if (i + L > M) continue;
                let ok = true; for (let j = 4; j < L; j++) if (t[i + j] !== q[j]) { ok = false; break; }
                if (ok) raw.push({ ei: ei, kind: 'protein', strand: strand, qs: fr + 3 * i, qe: fr + 3 * (i + L), ls: 0, le: L, m: L, L: L, frame: fr, peptide: true });
              }
            }
          }
        }
      }
    }
  }
  report(0.96);

  /* ================= merge pieces, classify, rank ================= */
  // pieces of one part on one strand that line up (a small insertion or deletion between them) become one hit
  const groups = new Map();
  raw.forEach(function (h) { const k = h.ei + ':' + h.strand + ':' + h.kind; const g = groups.get(k); if (g) g.push(h); else groups.set(k, [h]); });
  const merged = [];
  groups.forEach(function (g) {
    g.sort(function (x, y) { return x.ls - y.ls || x.qs - y.qs; });
    const unit = g[0].kind === 'protein' ? 3 : 1;
    let cur = null;
    for (const h of g) {
      if (cur) {
        const lg = h.ls - cur.le, qg = (h.qs - cur.qe) / unit;
        const overlapSame = h.ls < cur.le && h.qs < cur.qe && Math.abs((h.qs - h.ls * unit) - (cur.qs - cur.ls * unit)) <= 30 * unit;
        if (overlapSame) { if (h.m > cur.m) cur = Object.assign({}, h); continue; }           // the same stretch seen on a neighbouring diagonal
        if (lg >= -5 && lg <= 40 && qg >= -5 && qg <= 40 && Math.abs(lg - qg) <= 12) {
          cur = { ei: cur.ei, kind: cur.kind, strand: cur.strand, frame: cur.frame, qs: cur.qs, qe: h.qe, ls: cur.ls, le: h.le, m: cur.m + h.m, L: cur.L, gaps: (cur.gaps || 0) + 1, stopAfter: h.stopAfter };
          continue;
        }
        merged.push(cur);
      }
      cur = Object.assign({}, h);
    }
    if (cur) merged.push(cur);
  });

  const hits = [];
  for (const h of merged) {
    const e = lib[h.ei], L = h.L, len = h.le - h.ls, cover = len / L;
    let qs = h.qs, qe = h.qe;
    const complete = h.ls === 0 && h.le === L;
    if (h.kind === 'protein' && complete && h.stopAfter) qe += 3;                  // a complete coding part includes its stop codon
    const ntLen = qe - qs;
    // forward-strand start
    let start = h.strand === 1 ? qs : N - qe;
    if (circ) { if (start >= n) continue; if (ntLen > n) continue; }
    const edge = !circ && ((h.strand === 1 ? qs : N - qe) <= 0 || (h.strand === 1 ? qe : N - qs) >= n) && !complete;
    const ident = h.kind === 'protein' ? h.m / len : h.m / len;
    hits.push({
      id: e.id, name: e.name, type: e.type, start: start, len: ntLen, strand: h.strand, kind: h.kind, peptide: !!h.peptide,
      ident: ident, mm: len - h.m, cover: cover, complete: complete, libStart: h.ls, libEnd: h.le, libLen: L, frame: h.frame, edge: edge,
      builtin: !!e.builtin, gaps: h.gaps || 0, alt: [], _cds: e.type === 'CDS' || !!e.prot, _ei: h.ei
    });
  }

  // one hit per place: same strand, overlapping, same kind of part -> keep the best, list the others as alternatives
  const rank = h => (h.complete ? 1000 : 0) + h.ident * 100 + h.cover * 50 + (h.kind === 'dna' ? 5 : 0) + (h.builtin ? 2 : 0) + Math.min(h.len, 5000) / 10000;
  hits.sort(function (a, b) { return rank(b) - rank(a); });
  function overlap(a, b) {
    const seg = h => h.start + h.len <= n || !circ ? [[h.start, h.start + h.len]] : [[h.start, n], [0, h.start + h.len - n]];
    let o = 0; for (const x of seg(a)) for (const y of seg(b)) o += Math.max(0, Math.min(x[1], y[1]) - Math.max(x[0], y[0])); return o;
  }
  const kept = [];
  for (const h of hits) {
    let dup = null;
    for (const k of kept) {
      if (k.strand !== h.strand) continue;
      const ov = overlap(k, h);
      if (ov >= 0.8 * Math.min(k.len, h.len) && (k.name === h.name || k._cds === h._cds)) { dup = k; break; }
    }
    if (dup) { if (dup.name !== h.name) dup.alt.push({ name: h.name, ident: h.ident, complete: h.complete }); continue; }
    kept.push(h);
  }
  kept.forEach(function (h) { delete h._cds; delete h._ei; });
  kept.sort(function (a, b) { return a.start - b.start || b.len - a.len; });
  report(1);
  return { hits: kept, skipped: skippedPeptides };
}
