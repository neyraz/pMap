/* ============================================================
   COMPARE: align two sequences (parent A vs derivative B) and show
   both maps side by side, a list of differences and the alignment.
   Method: unique shared k-mers give anchors (both orientations tried);
   circular sequences are rotated to start inside a long shared block;
   the longest colinear chain of anchors is kept; the stretches between
   anchors are aligned base by base (Needleman-Wunsch).
   ============================================================ */
function uniqKmers(s, K, circular) {
  const m = new Map(), L = s.length, src = circular ? s + s.slice(0, K - 1) : s;
  for (let i = 0; i < L && i + K <= src.length; i++) { const k = src.substr(i, K); if (k.indexOf('N') >= 0) continue; m.set(k, m.has(k) ? -1 : i); }
  return m;
}
function rot(s, k) { k = mod(k, s.length || 1); return s.slice(k) + s.slice(0, k); }
function nwAlign(x, y) { // global alignment of two short stretches
  const m = x.length, n = y.length, MA = 2, MM = -3, G = -4; const W = n + 1;
  const tb = new Uint8Array((m + 1) * W); let prev = new Float64Array(W), cur = new Float64Array(W);
  for (let j = 1; j <= n; j++) { prev[j] = j * G; tb[j] = 3; }
  for (let i = 1; i <= m; i++) {
    cur[0] = i * G; tb[i * W] = 2; const xc = x.charCodeAt(i - 1);
    for (let j = 1; j <= n; j++) {
      const d = prev[j - 1] + (xc === y.charCodeAt(j - 1) ? MA : MM), u = prev[j] + G, l = cur[j - 1] + G;
      if (d >= u && d >= l) { cur[j] = d; tb[i * W + j] = 1; } else if (u >= l) { cur[j] = u; tb[i * W + j] = 2; } else { cur[j] = l; tb[i * W + j] = 3; }
    }
    const t = prev; prev = cur; cur = t;
  }
  let i = m, j = n, a = [], b = [], same = 0;
  while (i > 0 || j > 0) { const t = tb[i * W + j]; if (t === 1) { a.push(x[i - 1]); b.push(y[j - 1]); if (x[i - 1] === y[j - 1]) same++; i--; j--; } else if (t === 2) { a.push(x[i - 1]); b.push('-'); i--; } else { a.push('-'); b.push(y[j - 1]); j--; } }
  return { a: a.reverse().join(''), b: b.reverse().join(''), ident: same / Math.max(1, Math.max(m, n)) };
}
function compareSeqs(A, B) {
  const sA = A.seq.toUpperCase(), nA = sA.length, nB = B.seq.length;
  if (!nA || !nB) return { fail: 'One of the sequences is empty.' };
  if (nA + nB > 4e6) return { fail: 'These sequences are too long to compare here (up to about 2 Mb each).' };
  const K = Math.min(nA, nB) < 3000 ? 12 : 16;
  const iA = uniqKmers(sA, K, A.circular); let best = null;
  for (const strand of [1, -1]) {
    const sB = strand === 1 ? B.seq.toUpperCase() : revcomp(B.seq.toUpperCase()); const iB = uniqKmers(sB, K, B.circular); const anchors = [];
    for (const [k, pb] of iB) { if (pb < 0) continue; const pa = iA.get(k); if (pa == null || pa < 0) continue; anchors.push([pa, pb]); }
    if (!best || anchors.length > best.anchors.length) best = { strand, sB, anchors };
  }
  if (best.anchors.length < 3) return { fail: 'These two sequences share too little sequence to compare.' };
  const { strand, sB } = best; let anchors = best.anchors.sort((x, y) => x[0] - y[0]);
  // where to start: inside the longest run of anchors on one diagonal (so no difference is cut by the origin)
  let offA = 0, offB = 0;
  if (A.circular && B.circular) {
    let bestRun = null, run = null;
    for (const [pa, pb] of anchors) { if (run && pb - pa === run.d && pa - run.last <= K) { run.last = pa; run.span = pa - run.pa; } else { run = { pa, pb, d: pb - pa, last: pa, span: 0 }; } if (!bestRun || run.span > bestRun.span) bestRun = run; }
    offA = bestRun.pa; offB = bestRun.pb;
  } else if (A.circular) { const f = anchors.reduce((m, x) => x[1] < m[1] ? x : m); offA = mod(f[0] - f[1], nA); }
  else if (B.circular) { const f = anchors[0]; offB = mod(f[1] - f[0], nB); }
  const Ar = rot(sA, offA), Br = rot(sB, offB);
  anchors = anchors.map(([pa, pb]) => [mod(pa - offA, nA), mod(pb - offB, nB)]).filter(([pa, pb]) => pa + K <= nA && pb + K <= nB).sort((x, y) => x[0] - y[0]);
  // longest chain increasing in both sequences (patience sorting)
  const tails = [], tailIdx = [], prevI = new Int32Array(anchors.length).fill(-1);
  anchors.forEach(([, pb], i) => { let lo = 0, hi = tails.length; while (lo < hi) { const md = (lo + hi) >> 1; if (tails[md] < pb) lo = md + 1; else hi = md; } tails[lo] = pb; tailIdx[lo] = i; prevI[i] = lo ? tailIdx[lo - 1] : -1; });
  const chain = []; for (let i = tailIdx[tails.length - 1]; i >= 0; i = prevI[i]) chain.push(anchors[i]); chain.reverse();
  // merge anchors into exact-match blocks
  const segs = [];
  for (const [pa, pb] of chain) {
    const last = segs[segs.length - 1];
    if (last && pa - pb === last.a - last.b && pa <= last.a + last.len) { last.len = Math.max(last.len, pa + K - last.a); continue; }
    let a = pa, b = pb, len = K; if (last) { const ov = Math.max(last.a + last.len - a, last.b + last.len - b, 0); if (ov >= len) continue; a += ov; b += ov; len -= ov; }
    segs.push({ a, b, len });
  }
  for (let i = 0; i < segs.length; i++) { // grow blocks over neighbouring identical bases
    const s = segs[i], nx = segs[i + 1], pv = segs[i - 1];
    const maxA = nx ? nx.a : nA, maxB = nx ? nx.b : nB; while (s.a + s.len < maxA && s.b + s.len < maxB && Ar[s.a + s.len] === Br[s.b + s.len]) s.len++;
    const minA = pv ? pv.a + pv.len : 0, minB = pv ? pv.b + pv.len : 0; while (s.a > minA && s.b > minB && Ar[s.a - 1] === Br[s.b - 1]) { s.a--; s.b--; s.len++; }
  }
  // assemble the alignment
  const pa = [], pb = []; let a = 0, b = 0;
  const gap = (a0, a1, b0, b1) => {
    const la = a1 - a0, lb = b1 - b0; if (!la && !lb) return;
    if (!la) { pa.push('-'.repeat(lb)); pb.push(Br.slice(b0, b1)); return; }
    if (!lb) { pa.push(Ar.slice(a0, a1)); pb.push('-'.repeat(la)); return; }
    if (la * lb <= 4e6) { const r = nwAlign(Ar.slice(a0, a1), Br.slice(b0, b1)); if (r.ident >= 0.5 || Math.min(la, lb) <= 12) { pa.push(r.a); pb.push(r.b); return; } }
    pa.push(Ar.slice(a0, a1) + '-'.repeat(lb)); pb.push('-'.repeat(la) + Br.slice(b0, b1)); // unrelated stretches: shown as replaced
  };
  for (const s of segs) { gap(a, s.a, b, s.b); pa.push(Ar.substr(s.a, s.len)); pb.push(Br.substr(s.b, s.len)); a = s.a + s.len; b = s.b + s.len; }
  gap(a, nA, b, nB);
  const alnA = pa.join(''), alnB = pb.join(''), L = alnA.length;
  // map rotated / oriented coordinates back to each file's own numbering (0-based)
  const posA = i => mod(i + offA, nA);
  const posB = i => { const o = mod(i + offB, nB); return strand === 1 ? o : nB - 1 - o; };
  // differences: each run of non-identical columns is one event
  const evs = []; let ia = 0, ib = 0, cur = null, same = 0, both = 0, bOrigin = null;
  for (let c = 0; c < L; c++) {
    const x = alnA[c], y = alnB[c];
    if (x !== '-' && y !== '-') both++;
    if (bOrigin == null && y !== '-' && posB(ib) === 0) bOrigin = posA(Math.min(ia, nA - 1)); // where B's position 1 lines up in A
    if (x === y) { same++; cur = null; }
    else {
      if (!cur) { cur = { c0: c, c1: c, a0: ia, b0: ib, sa: '', sb: '' }; evs.push(cur); }
      cur.c1 = c + 1; if (x !== '-') cur.sa += x; if (y !== '-') cur.sb += y;
    }
    if (x !== '-') ia++; if (y !== '-') ib++;
  }
  evs.forEach(e => {
    e.aLen = e.sa.length; e.bLen = e.sb.length;
    e.kind = !e.aLen ? 'ins' : !e.bLen ? 'del' : e.aLen === e.bLen && !alnA.slice(e.c0, e.c1).includes('-') && !alnB.slice(e.c0, e.c1).includes('-') ? 'sub' : 'replace';
    // A side: first base of the event, or (insertions) the base after the insertion point
    // B side: first base in B's own numbering; for a gap in B, the base after the gap (reverse: the gap lies after posB(b0))
    e.aPos = posA(e.a0); e.bPos = e.bLen ? (strand === 1 ? posB(e.b0) : posB(e.b0 + e.bLen - 1)) : (strand === 1 ? posB(e.b0) : mod(posB(e.b0) + 1, nB));
  });
  evs.sort((x, y) => x.aPos - y.aPos || x.c0 - y.c0); evs.forEach((e, i) => { e.i = i; }); // numbered by position in A
  return { strand, offA, offB, alnA, alnB, L, same, both, bOrigin, evs, nA, nB, K, posA, posB, segs: segs.length };
}
// what a difference does to the features of A (and the features of B for inserted DNA)
function cmpEffect(A, B, r, e) {
  const nA = A.seq.length, nB = B.seq.length, out = [];
  if (e.kind === 'sub' && e.aLen === 1) { const t = diffEffect(A, { kind: 'sub', pos: e.aPos, readB: e.sb }); if (t) out.push(t); }
  else {
    const ra = { start: e.aPos, len: Math.max(1, e.aLen) };
    A.features.filter(f => f.type !== 'source' && (e.aLen ? fOverlaps(f, ra, nA) : inRange(e.aPos, f, nA) && e.aPos !== f.start)).forEach(f => {
      if (e.aLen && fInside(f, ra, nA)) out.push(`${esc(f.name)} removed`);
      else if (f.type === 'CDS' || f.translate) { const dl = e.bLen - e.aLen; out.push(`${esc(f.name)}: ${dl % 3 ? 'frameshift' : dl ? `in frame, ${dl > 0 ? '+' : '−'}${Math.abs(dl / 3)} aa` : `${e.aLen} bp changed`}`); }
      else out.push(`${e.aLen ? 'in' : 'inside'} ${esc(f.name)}`);
    });
    if (e.bLen) { const rb = { start: e.bPos, len: e.bLen }; const fb = B.features.filter(f => f.type !== 'source' && fOverlaps(f, rb, nB)).map(f => esc(f.name)); if (fb.length) out.push(`B: ${fb.slice(0, 5).join(', ')}${fb.length > 5 ? '…' : ''}`); }
  }
  return out.join(' · ');
}
const cmpKind = e => ({ sub: e.aLen > 1 ? `${e.aLen} substitutions` : 'Substitution', ins: 'Insertion in B', del: 'Deletion in B', replace: 'Replaced' })[e.kind];
const cmpChange = e => e.kind === 'sub' ? `${e.sa} → ${e.sb}` : e.kind === 'ins' ? `+${fmt(e.bLen)} bp` : e.kind === 'del' ? `−${fmt(e.aLen)} bp` : `${fmt(e.aLen)} → ${fmt(e.bLen)} bp`;
const cmpPos = (p, len, n) => len > 1 ? `${fmt(p + 1)}–${fmt(mod(p + len - 1, n) + 1)}` : len === 1 ? fmt(p + 1) : `after ${fmt(mod(p - 1, n) + 1)}`;

function compareDialog(preA, preB) { // preA, preB: documents to compare (optional; a click event is ignored)
  if (!preA || !preA.seq) preA = null; if (!preB || !preB.seq) preB = null;
  if (state.docs.length < 2) return openModal({ title: 'Compare two sequences', body: `<p>Open both files first: the parent (for example the empty vector) and the derivative (your construct). Each opens in its own tab.</p><p class="small">Then choose <b>Compare</b> again.</p>`, buttons: [{ label: 'Open files…', action: () => { closeModal(null); openFilePicker(null, handleFiles); return false; } }, { label: 'Close', primary: true, value: null }] });
  const cur = preA || activeDoc() || state.docs[0]; let A = cur, B = preB && preB !== cur ? preB : state.docs.find(d => d !== cur);
  const opts = sel => state.docs.map(d => `<option value="${d.id}" ${d === sel ? 'selected' : ''}>${esc(d.name)} (${fmt(d.seq.length)} bp)</option>`).join('');
  let R = null, focus = -1;
  openModal({
    title: 'Compare two sequences', wide: true, cls: 'cmpmodal', body: `
    <div class="cmpbar">
      <label>Parent (A) <select id="cmpA">${opts(A)}</select></label>
      <button class="btn sm ghost" id="cmpSwap" title="Swap parent and derivative">⇄</button>
      <label>Derivative (B) <select id="cmpB">${opts(B)}</select></label>
    </div>
    <div class="cmpsum" id="cmpSum"></div>
    <div class="cmpmaps"><div class="cmpmap"><div class="cmphd" id="cmpHA"></div><svg id="cmpSA" xmlns="http://www.w3.org/2000/svg"></svg></div><div class="cmpmap"><div class="cmphd" id="cmpHB"></div><svg id="cmpSB" xmlns="http://www.w3.org/2000/svg"></svg></div></div>
    <div class="cmpgrid">
      <div class="cmpcol"><b>Differences</b><div class="cmpdiffs" id="cmpDiffs"></div></div>
      <div class="cmpcol"><div class="row between"><b>Alignment</b><label class="small"><input type="checkbox" id="cmpOnly" checked> Only around differences</label></div><svg class="cmpov" id="cmpOv" preserveAspectRatio="none"></svg><div class="cmptext" id="cmpText"></div></div>
    </div>`,
    buttons: [{ label: 'Copy differences', action: () => { if (R && !R.fail) copyText(diffTSV(), `Copied ${R.evs.length} difference(s) as a table`); return false; } }, { label: 'Close', primary: true, value: null }],
    onOpen: m => {
      const run = () => {
        A = state.docs.find(d => d.id === $('#cmpA', m).value); B = state.docs.find(d => d.id === $('#cmpB', m).value); focus = -1;
        if (A === B) { $('#cmpSum', m).innerHTML = '<span class="chip warn">Choose two different files.</span>'; R = null; drawAll(); return; }
        $('#cmpSum', m).textContent = 'Comparing…';
        setTimeout(() => { try { R = compareSeqs(A, B); } catch (e) { console.error(e); R = { fail: 'Comparison failed: ' + e.message }; } drawAll(); }, 10);
      };
      const summary = () => {
        if (!R) return ''; if (R.fail) return `<span class="chip bad">${esc(R.fail)}</span>`;
        const k = t => R.evs.filter(e => e.kind === t), sum = (l, f) => l.reduce((s, e) => s + f(e), 0);
        const subs = sum(k('sub'), e => e.aLen), ins = k('ins'), del = k('del'), rep = k('replace');
        const parts = [];
        if (subs) parts.push(`${subs} substitution${subs > 1 ? 's' : ''}`);
        if (ins.length) parts.push(`${ins.length} insertion${ins.length > 1 ? 's' : ''} (${fmt(sum(ins, e => e.bLen))} bp)`);
        if (del.length) parts.push(`${del.length} deletion${del.length > 1 ? 's' : ''} (${fmt(sum(del, e => e.aLen))} bp)`);
        if (rep.length) parts.push(`${rep.length} replaced stretch${rep.length > 1 ? 'es' : ''}`);
        const rotated = A.circular && B.circular && R.bOrigin != null && R.bOrigin !== 0;
        return `<b>${R.evs.length ? `${R.evs.length} difference${R.evs.length > 1 ? 's' : ''}` : 'Identical sequences'}</b>${parts.length ? ': ' + parts.join(', ') : ''} · ${(100 * R.same / Math.max(1, R.both)).toFixed(2)}% identical where both have DNA (${fmt(R.same)} of ${fmt(R.both)} positions)${R.strand === -1 ? ' · <span class="chip warn">B is reverse-complemented to match A</span>' : ''}${rotated ? ` · <span class="chip">B’s position 1 lines up with A position ${fmt(R.bOrigin + 1)}</span>` : ''}`;
      };
      const drawAll = () => { $('#cmpSum', m).innerHTML = summary(); drawMaps(); drawTable(); drawText(); };
      const drawMaps = () => {
        [[A, '#cmpSA', '#cmpHA', 'A'], [B, '#cmpSB', '#cmpHB', 'B']].forEach(([doc, sid, hid, side]) => {
          const svg = $(sid, m); $(hid, m).innerHTML = `<span class="cmptag">${side}</span> ${esc(doc.name)} <span class="small">${fmt(doc.seq.length)} bp · ${doc.circular ? 'circular' : 'linear'}</span>`;
          svg.innerHTML = cmpMapSVG(doc, svg, R && !R.fail ? R.evs : [], side, focus);
          svg.querySelectorAll('[data-ev]').forEach(el => el.onclick = () => pick(+el.dataset.ev));
        });
      };
      const drawTable = () => {
        const el = $('#cmpDiffs', m); if (!R || R.fail) { el.innerHTML = ''; return; }
        if (!R.evs.length) { el.innerHTML = '<div class="empty">No differences.</div>'; return; }
        el.innerHTML = `<table class="tbl cmptbl"><tr><th>#</th><th>Type</th><th>A position</th><th>B position</th><th>Change</th><th>Effect</th></tr>${R.evs.slice(0, 500).map(e => `<tr data-ev="${e.i}" class="${e.i === focus ? 'on' : ''}" title="${e.kind === 'ins' || e.kind === 'replace' ? esc((e.sb.length > 60 ? e.sb.slice(0, 60) + '…' : e.sb)) : ''}"><td>${e.i + 1}</td><td>${cmpKind(e)}</td><td>${cmpPos(e.aPos, e.aLen, R.nA)}</td><td>${cmpPos(e.bPos, e.bLen, R.nB)}</td><td class="mono">${cmpChange(e)}</td><td>${cmpEffect(A, B, R, e) || '<span class="small">—</span>'}</td></tr>`).join('')}</table>${R.evs.length > 500 ? `<div class="small">Showing 500 of ${R.evs.length}.</div>` : ''}`;
        el.querySelectorAll('tr[data-ev]').forEach(r => r.onclick = () => pick(+r.dataset.ev));
      };
      const drawText = () => {
        const el = $('#cmpText', m), ov = $('#cmpOv', m); if (!R || R.fail) { el.innerHTML = ''; ov.innerHTML = ''; return; }
        const W = 60, only = $('#cmpOnly', m).checked, L = R.L, nb = Math.ceil(L / W);
        // which blocks to show
        const has = new Uint8Array(nb); R.evs.forEach(e => { for (let b = Math.floor(e.c0 / W); b <= Math.floor((e.c1 - 1) / W); b++) has[b] = 1; });
        const show = new Uint8Array(nb); for (let b = 0; b < nb; b++) if (!only || has[b] || (b && has[b - 1]) || has[b + 1]) show[b] = 1;
        // position counters at the start of every block
        const sa = new Int32Array(nb + 1), sb = new Int32Array(nb + 1); let ca = 0, cb = 0;
        for (let b = 0; b < nb; b++) { sa[b] = ca; sb[b] = cb; for (let c = b * W; c < Math.min(L, b * W + W); c++) { if (R.alnA[c] !== '-') ca++; if (R.alnB[c] !== '-') cb++; } }
        const evAt = new Int32Array(L).fill(-1); R.evs.forEach(e => { for (let c = e.c0; c < e.c1; c++) evAt[c] = e.i; });
        const out = []; let skipped = 0, skipCols = 0, folded = 0, foldKind = '';
        const flushSkip = () => { if (skipped) out.push(`<div class="cmpskip">··· ${fmt(skipCols)} identical positions ···</div>`); skipped = skipCols = 0; };
        const flushFold = () => { if (folded) out.push(`<div class="cmpskip">··· ${fmt(folded)} more positions of the ${foldKind} ···</div>`); folded = 0; };
        const gapOnly = b => { const c0 = b * W, c1 = Math.min(L, c0 + W); return /^-+$/.test(R.alnA.slice(c0, c1)) ? 'insertion in B' : /^-+$/.test(R.alnB.slice(c0, c1)) ? 'deletion in B' : ''; };
        for (let b = 0; b < nb; b++) {
          if (!show[b]) { flushFold(); skipped++; skipCols += Math.min(W, L - b * W); continue; }
          const c0 = b * W, c1 = Math.min(L, c0 + W), ta = R.alnA.slice(c0, c1), tb = R.alnB.slice(c0, c1);
          // long insertions or deletions: keep their first and last lines, fold the middle
          const g = gapOnly(b); if (g && b > 0 && b + 1 < nb && show[b - 1] && show[b + 1] && gapOnly(b - 1) === g && gapOnly(b + 1) === g) { folded += c1 - c0; foldKind = g; continue; }
          flushFold(); flushSkip();
          let la = '', lm = '', lb = '';
          for (let i = 0; i < ta.length; i++) {
            const x = ta[i], y = tb[i], e = evAt[c0 + i], cls = x === y ? '' : (x === '-' || y === '-') ? 'cg' : 'cx', f = e === focus && e >= 0 ? ' cf' : '';
            la += cls ? `<span class="${cls}${f}">${x}</span>` : x; lb += cls ? `<span class="${cls}${f}">${y}</span>` : y; lm += x === y ? '|' : ' ';
          }
          const a1 = sa[b] < R.nA ? R.posA(Math.min(sa[b], R.nA - 1)) + 1 : '', b1 = R.posB(Math.min(sb[b], R.nB - 1)) + 1;
          out.push(`<div class="cmpblk" data-c0="${c0}"><span class="cl">A ${String(fmt(a1)).padStart(7, ' ')} </span>${la}\n<span class="cl">${' '.repeat(10)}</span><span class="cm">${lm}</span>\n<span class="cl">B ${String(fmt(b1)).padStart(7, ' ')} </span>${lb}</div>`);
        }
        flushFold(); flushSkip();
        el.innerHTML = out.join('') || '<div class="empty">No differences.</div>';
        // overview: one tick per difference along the alignment
        ov.setAttribute('viewBox', `0 0 1000 14`);
        ov.innerHTML = `<rect x="0" y="5" width="1000" height="4" rx="2" fill="${THEME.line2}"/>` + R.evs.map(e => `<rect data-ev="${e.i}" x="${(e.c0 / L * 1000).toFixed(1)}" y="1" width="${Math.max(2.5, (e.c1 - e.c0) / L * 1000).toFixed(1)}" height="12" fill="${e.kind === 'sub' ? diffRed() : e.kind === 'ins' ? '#8a5cd0' : e.kind === 'del' ? '#e08a2c' : '#b0476b'}" style="cursor:pointer"><title>${cmpKind(e)} ${cmpChange(e)}</title></rect>`).join('');
        ov.querySelectorAll('[data-ev]').forEach(r => r.onclick = () => pick(+r.dataset.ev));
      };
      const pick = i => {
        focus = i; drawMaps(); drawText(); $$('#cmpDiffs tr[data-ev]', m).forEach(r => r.classList.toggle('on', +r.dataset.ev === i));
        const e = R.evs[i]; const row = $(`#cmpDiffs tr[data-ev="${i}"]`, m); if (row) row.scrollIntoView({ block: 'nearest' });
        const blk = [...$$('#cmpText .cmpblk', m)].reverse().find(x => +x.dataset.c0 <= e.c0); if (blk) { blk.scrollIntoView({ block: 'center' }); blk.classList.add('flash'); setTimeout(() => blk.classList.remove('flash'), 900); }
      };
      const diffTSV = () => ['#\tType\tA position\tB position\tChange\tEffect'].concat(R.evs.map(e => [e.i + 1, cmpKind(e), cmpPos(e.aPos, e.aLen, R.nA), cmpPos(e.bPos, e.bLen, R.nB), cmpChange(e), stripHtml(cmpEffect(A, B, R, e))].join('\t'))).join('\n');
      $('#cmpA', m).onchange = run; $('#cmpB', m).onchange = run; $('#cmpOnly', m).onchange = drawText;
      $('#cmpSwap', m).onclick = () => { const a = $('#cmpA', m).value; $('#cmpA', m).value = $('#cmpB', m).value; $('#cmpB', m).value = a; run(); };
      run();
    }
  }).then(() => renderMap());
}
// a whole map (circular or linear) with every difference marked and numbered
function cmpMapSVG(doc, svg, evs, side, focus) {
  readTheme(); const W = svg.clientWidth || 560, H = svg.clientHeight || 340; svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  const keep = { hover: state.hoverPos, sel: doc._sel, hits: doc._hits };
  state.hoverPos = null; doc._sel = null; doc._hits = null;
  const n = doc.seq.length, v = { zoom: 1, panX: 0, panY: 0, rot: 0, lin: [0, n], mapType: doc.circular ? 'circular' : 'linear' };
  let body; try { body = doc.circular ? circularSVG(doc, W, H, v, { export: true }) : linearSVG(doc, W, H, v, { export: true, full: true }); } finally { state.hoverPos = keep.hover; doc._sel = keep.sel; doc._hits = keep.hits; }
  const G = MAPGEO, marks = [];
  const col = e => e.kind === 'sub' ? diffRed() : e.kind === 'ins' ? '#8a5cd0' : e.kind === 'del' ? '#e08a2c' : '#b0476b';
  evs.forEach(e => {
    const start = side === 'A' ? e.aPos : e.bPos, len = side === 'A' ? e.aLen : e.bLen, c = col(e), on = e.i === focus, w = on ? 3 : 1.6;
    if (G.type === 'circular') {
      const ang = p => p / n * 2 * Math.PI - Math.PI / 2 + (G.rot || 0); const r0 = Math.max(6, G.ringIn + 14), r1 = G.ringOut - 4, P = (r, a) => `${(G.cx + r * Math.cos(a)).toFixed(1)},${(G.cy + r * Math.sin(a)).toFixed(1)}`;
      if (len > 1 && len / n > 0.004) { const a0 = ang(start), a1 = ang(start + len); marks.push(`<path d="M${P(r1, a0)} A${r1},${r1} 0 ${len / n > 0.5 ? 1 : 0} 1 ${P(r1, a1)}" fill="none" stroke="${c}" stroke-width="${on ? 10 : 7}" opacity="${on ? 0.8 : 0.5}" data-ev="${e.i}" style="cursor:pointer"/>`); }
      const am = ang(start + Math.max(len, 0) / 2); marks.push(`<line x1="${(G.cx + r0 * Math.cos(am)).toFixed(1)}" y1="${(G.cy + r0 * Math.sin(am)).toFixed(1)}" x2="${(G.cx + r1 * Math.cos(am)).toFixed(1)}" y2="${(G.cy + r1 * Math.sin(am)).toFixed(1)}" stroke="${c}" stroke-width="${w}" data-ev="${e.i}" style="cursor:pointer"/>`);
      if (evs.length <= 40) { const rb = r1 + 9; marks.push(`<g data-ev="${e.i}" style="cursor:pointer"><circle cx="${(G.cx + rb * Math.cos(am)).toFixed(1)}" cy="${(G.cy + rb * Math.sin(am)).toFixed(1)}" r="${on ? 8.5 : 7}" fill="${c}"/><text x="${(G.cx + rb * Math.cos(am)).toFixed(1)}" y="${(G.cy + rb * Math.sin(am)).toFixed(1)}" font-size="9" font-weight="700" fill="#fff" text-anchor="middle" dominant-baseline="central">${e.i + 1}</text></g>`); }
    } else {
      const X = p => G.left + (p - G.v0) / (G.v1 - G.v0) * G.pw, x0 = X(start), x1 = X(start + Math.max(len, 0));
      if (len > 1 && x1 - x0 > 2) marks.push(`<rect x="${x0}" y="${G.yAxis - 6}" width="${x1 - x0}" height="${G.yEnd - G.yAxis + 12}" fill="${c}" opacity="${on ? 0.25 : 0.14}" data-ev="${e.i}" style="cursor:pointer"/>`);
      const xm = (x0 + x1) / 2; marks.push(`<line x1="${xm}" x2="${xm}" y1="${G.yAxis - 10}" y2="${G.yEnd + 4}" stroke="${c}" stroke-width="${w}" data-ev="${e.i}" style="cursor:pointer"/>`);
      if (evs.length <= 40) marks.push(`<g data-ev="${e.i}" style="cursor:pointer"><circle cx="${xm}" cy="${G.yAxis - 18}" r="${on ? 8.5 : 7}" fill="${c}"/><text x="${xm}" y="${G.yAxis - 18}" font-size="9" font-weight="700" fill="#fff" text-anchor="middle" dominant-baseline="central">${e.i + 1}</text></g>`);
    }
  });
  return body + marks.join('');
}
