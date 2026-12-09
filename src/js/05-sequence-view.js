/* ============================================================
   SEQUENCE VIEW: virtualised canvas with strands, features,
   translations, primers, enzymes, comments, editing caret
   ============================================================ */
const SV = { rows: [], offs: [], total: 0, bpr: 60, cw: 8, left: 50, right: 40, gap: 0, font: 13, lab: 10, docId: null, key: '' };
const SVH = { pad: 6, enz: 12, prim: 13, strand: 17, feat: 18, trans: 15, bottom: 10 };

function svX(j) { return SV.left + j * SV.cw + (SV.gap ? Math.floor(j / 10) * SV.gap : 0); }
function svXEnd(j) { return j <= 0 ? SV.left : svX(j - 1) + SV.cw; } // right edge after j bases
function svIndexAt(x, round) { // index within row from x (round => boundary)
  const xx = x - SV.left; if (xx <= 0) return 0;
  const gw = 10 * SV.cw + SV.gap; let j;
  if (SV.gap) { const g = Math.floor(xx / gw); const r = xx - g * gw; const k = Math.min(9, r / SV.cw); j = g * 10 + (round ? (r > 10 * SV.cw ? 10 : Math.round(k)) : Math.floor(k)); }
  else j = round ? Math.round(xx / SV.cw) : Math.floor(xx / SV.cw);
  return clamp(j, 0, round ? SV.bpr : SV.bpr - 1);
}
function svSizes(f) { // track heights scale with the sequence font size
  Object.assign(SVH, { pad: 6 + Math.round((state.settings.lineGap || 0) / 2), strand: Math.round(f * 1.34), feat: Math.round(f * 1.1) + 7, trans: Math.round(f * 1.18) + 2, prim: Math.round(f * 0.8) + 6, enz: Math.round(f * 0.82) + 3, bottom: Math.round(f * 0.85) });
  SV.lab = Math.max(9, Math.round(f * 0.8 * 10) / 10);
  SVH.bottom += Math.round((state.settings.lineGap || 0) / 2); // extra space between rows, from Settings
}

function svLayout(doc, force) {
  const sc = $('#seqScroll'); const W = sc.clientWidth; if (!W) return;
  const S = state.settings, show = S.show;
  const key = [doc.id, doc._ver, W, sc.clientHeight, S.comp, S.trans, S.frames, S.group, show.features, show.primers, show.enzymes, show.comments, S.enzFilter, (doc.enzymes || []).join(','), S.aa3, S.minAnneal, S.seqFont, S.bpr, S.lineGap, doc.circular, isDark(), show.traces, S.chrom, S.traceH, traceSig(doc)].join('|');
  if (!force && key === SV.key) return; SV.key = key;
  readTheme();
  SV.font = S.seqFont || 13; svSizes(SV.font);
  const ctx = $('#seqCanvas').getContext('2d'); ctx.font = `${SV.font}px ${THEME.mono}`; SV.cw = Math.ceil(ctx.measureText('ACGT').width / 4 * 10) / 10 + SV.font * 0.05;
  const n = doc.seq.length;
  ctx.font = `${Math.max(10, SV.font * 0.85)}px ${THEME.font}`; const numW = ctx.measureText(fmt(n)).width;
  SV.left = numW + 22; SV.right = numW + 18;
  SV.gap = S.group ? Math.round(SV.cw * 0.7) : 0;
  const usable = W - SV.left - SV.right;
  const fit = S.group ? Math.max(10, Math.floor((usable + SV.gap) / (10 * SV.cw + SV.gap)) * 10) : Math.max(10, Math.floor(usable / SV.cw));
  SV.bpr = S.bpr > 0 ? Math.min(S.bpr, fit) : fit;
  const bpr = SV.bpr, nRows = Math.max(1, Math.ceil(n / bpr));
  const rows = new Array(nRows); for (let r = 0; r < nRows; r++) rows[r] = { enz: [], fp: [], rp: [], feat: [], trans: [], reads: [] };
  const bucket = (range, cb) => { for (const [a, b] of rangeParts(range, n)) { for (let r = Math.floor(a / bpr); r <= Math.floor((b - 1) / bpr) && r < nRows; r++) cb(rows[r], Math.max(a, r * bpr), Math.min(b, (r + 1) * bpr)); } };
  if (show.features) doc.features.forEach(f => { if (f.visible === false) return; bucket(f, (row, a, b) => { row.feat.push({ f, a, b }); if (S.trans && f.translate) row.trans.push({ f, a, b }); }); });
  if (show.primers) primerSitesAll(doc).forEach(({ p, site }) => bucket(site, (row, a, b) => (site.strand === 1 ? row.fp : row.rp).push({ p, site, a, b })));
  if (show.enzymes) { const sites = findEnzymeSites(doc); const shown = shownEnzymes(doc, S); const mixed = shown.some(nm => sites[nm].length > 1); shown.forEach(nm => sites[nm].forEach(s => { const r = Math.min(Math.floor(s.cut / bpr), nRows - 1); rows[r] && rows[r].enz.push({ kind: 'enzyme', s, pos: s.cut, text: s.enz, bold: S.boldUnique && mixed && sites[nm].length === 1 }); })); }
  if (show.comments) doc.comments.forEach(c => { const r = Math.floor(c.pos / bpr); rows[r] && rows[r].enz.push({ kind: 'comment', c, pos: c.pos, text: '✎ ' + c.text.slice(0, 40) }); });
  const tsum = traceSummary(doc);
  tsum.reads.forEach(x => bucket(traceSpan(x.a), (row, a, b) => row.reads.push({ t: x.t, a: x.a, ra: a, rb: b })));
  if (tsum.reads.length >= 2) for (let r = 0; r < nRows; r++) { for (let p = r * bpr; p < Math.min(n, (r + 1) * bpr); p++) if (tsum.any[p]) { rows[r].cons = true; break; } } // consensus track where reads overlap the row
  SV.consH = SV.lab + 4 + 6 + SVH.strand + 4;
  SV.readH = SV.lab + 4 + (S.chrom !== false ? (S.traceH || 46) : 0) + SVH.strand + 4;
  // lanes (labels that do not fit inside a bar reserve room beside it)
  const offs = new Float64Array(nRows + 1); let y = 0;
  ctx.font = `600 ${Math.max(10, SV.font * 0.8)}px ${THEME.font}`; const featLabW = it => ctx.measureText(it.f.name).width;
  const lanePack = (items, getA, getB) => { const ends = []; for (const it of items.sort((x, z) => getA(x) - getA(z))) { let L = 0; while (ends[L] != null && ends[L] > getA(it)) L++; ends[L] = getB(it); it.L = L; } return ends.length; };
  for (let r = 0; r < nRows; r++) {
    const row = rows[r]; const base = r * bpr;
    row.enz.sort((a, b) => a.pos - b.pos);
    ctx.font = `${SV.lab}px ${THEME.font}`;
    const ends = [];
    for (const e of row.enz) { const x = svXEnd(e.pos - base); const w = ctx.measureText(e.text).width + 6; let L = 0; while (ends[L] != null && ends[L] > x - 2) L++; e.L = L; e.x = x; ends[L] = x + w; }
    row.nEnz = Math.min(ends.length, 8);
    ctx.font = `600 ${Math.max(10, SV.font * 0.8)}px ${THEME.font}`;
    row.nFp = lanePack(row.fp, i => svX(i.a - base), i => svXEnd(i.b - base) + 2);
    row.nRp = lanePack(row.rp, i => svX(i.a - base), i => svXEnd(i.b - base) + 2);
    row.nFeat = lanePack(row.feat, i => svX(i.a - base), i => { const x0 = svX(i.a - base), x1 = svXEnd(i.b - base); const tw = featLabW(i); return tw + 10 > x1 - x0 ? Math.max(x1, x1 + tw + 10) : x1 + 2; });
    row.nTrans = lanePack(row.trans, i => i.a, i => i.b);
    row.nFrames = S.frames ? 3 : 0;
    let h = SVH.pad; row.yEnz = h; h += row.nEnz * SVH.enz + (row.nEnz ? 3 : 0);
    row.yFp = h; h += row.nFp * SVH.prim;
    row.yTop = h; h += SVH.strand; row.yBot = h; if (S.comp) h += SVH.strand;
    row.yRp = h + 1; h += row.nRp * SVH.prim + (row.nRp ? 2 : 0);
    row.yFeat = h + 3; h += row.nFeat * SVH.feat + (row.nFeat ? 3 : 0);
    row.yTrans = h; h += row.nTrans * SVH.trans;
    row.yFrames = h; h += row.nFrames * SVH.trans;
    row.yCons = h + 4; if (row.cons) h += SV.consH + 4;
    row.yReads = h + (row.reads.length ? 4 : 0); h += row.reads.length * SV.readH + (row.reads.length ? 4 : 0);
    h += SVH.bottom; row.h = h;
    offs[r] = y; y += h;
  }
  offs[nRows] = y;
  Object.assign(SV, { rows, offs, total: y, nRows, docId: doc.id });
  // A circular sequence has no first or last row: the view scrolls on and on in both directions. The rows are drawn
  // wrapped around, and a tall empty margin above and below lets the scrollbar run; svRecenter() silently moves the
  // scroll position back by one sequence height whenever it leaves that range, which looks seamless because the
  // content repeats exactly.
  const prevTop = SV.docId === doc.id ? svTop() : null;
  SV.wrap = !!doc.circular && y > sc.clientHeight;
  SV.pad = SV.wrap ? Math.max(sc.clientHeight * 2, Math.min(y, 60000)) : 0;
  $('#seqSpacer').style.height = Math.max(0, y + 2 * SV.pad - sc.clientHeight) + 'px';
  if (prevTop != null) svSetTop(prevTop); else if (SV.pad) sc.scrollTop = SV.pad;
}
const svTop = () => $('#seqScroll').scrollTop - (SV.pad || 0);                       // scroll position in sequence coordinates
function svSetTop(v) { const sc = $('#seqScroll'); sc.scrollTop = (SV.wrap ? mod(v, SV.total || 1) : clamp(v, 0, Math.max(0, SV.total - sc.clientHeight))) + (SV.pad || 0); }
function svRecenter() { if (!SV.wrap || !SV.total) return; const sc = $('#seqScroll'); const t = sc.scrollTop - SV.pad; if (t < 0) sc.scrollTop += SV.total; else if (t >= SV.total) sc.scrollTop -= SV.total; }
function svRowAt(y) { let lo = 0, hi = SV.nRows - 1; while (lo < hi) { const m = (lo + hi + 1) >> 1; if (SV.offs[m] <= y) lo = m; else hi = m - 1; } return lo; }

function renderSeq() {
  const doc = activeDoc(); const cv = $('#seqCanvas'); const sc = $('#seqScroll');
  if (!doc || $('#seqPane').offsetParent === null) return;
  svLayout(doc);
  const W = sc.clientWidth, H = sc.clientHeight, dpr = window.devicePixelRatio || 1;
  if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); cv.style.width = W + 'px'; cv.style.height = H + 'px'; }
  const ctx = cv.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.fillStyle = THEME.bg; ctx.fillRect(0, 0, W, H);
  if (!doc.seq.length) { ctx.fillStyle = THEME.faint; ctx.font = `${SV.font}px ${THEME.font}`; ctx.fillText('Empty sequence. Click here and type or paste bases.', 20, 30); if (doc._sel) { ctx.fillStyle = THEME.accent; ctx.fillRect(20, 40, 2, 16); } return; }
  const top = SV.wrap ? mod(svTop(), SV.total) : clamp(svTop(), 0, SV.total);
  let r = svRowAt(top), dy = SV.offs[r] - top;
  for (let k = 0; k < SV.nRows && dy < H; k++) { drawRow(ctx, doc, r, dy, W); dy += SV.rows[r].h; if (++r >= SV.nRows) { if (!SV.wrap) break; r = 0; } }
  if (SV.wrap) { // a thin line where the sequence starts again
    const t0 = mod(-top, SV.total); if (t0 < H) { ctx.strokeStyle = THEME.accent; ctx.globalAlpha = .5; ctx.setLineDash([5, 4]); ctx.beginPath(); ctx.moveTo(0, t0 + .5); ctx.lineTo(W, t0 + .5); ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha = 1;
      ctx.font = `${SV.lab}px ${THEME.font}`; ctx.fillStyle = THEME.accent; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom'; ctx.fillText('origin · base 1', SV.left, t0 - 1); ctx.textBaseline = 'alphabetic'; }
  }
}
function drawRow(ctx, doc, r, y, W) {
  const row = SV.rows[r]; const S = state.settings; const n = doc.seq.length; const bpr = SV.bpr; const base = r * bpr; const end = Math.min(n, base + bpr); const cnt = end - base;
  const yT = y + row.yTop, yB = y + row.yBot, mono = `${SV.font}px ${THEME.mono}`, f = SV.font;
  const strandH = S.comp ? SVH.strand * 2 : SVH.strand;
  const overlap = (rg) => { const res = []; for (const [a, b] of rangeParts(rg, n)) { const s = Math.max(a, base), e = Math.min(b, end); if (e > s) res.push([s - base, e - base]); } return res; };
  // backgrounds: search hits, selection, hovered base
  for (const h of doc._hits || []) for (const [a, b] of overlap(h)) { ctx.fillStyle = h.cur ? THEME.selStrong : THEME.hit; ctx.fillRect(svX(a), yT, svXEnd(b) - svX(a), strandH); }
  const sel = doc._sel;
  if (sel && sel.len > 0) for (const [a, b] of overlap(sel)) { // filled band plus an outline, so the selection stands out in both themes
    const x0 = svX(a) - 1, w = svXEnd(b) - svX(a) + 2; ctx.fillStyle = THEME.sel; ctx.fillRect(x0, yT - 1, w, strandH + 2);
    ctx.strokeStyle = THEME.selLine || THEME.accent; ctx.lineWidth = 1.4; ctx.strokeRect(Math.round(x0) + .5, Math.round(yT) - 1.5, Math.round(w) - 1, Math.round(strandH) + 3); }
  if (state.hoverPos != null && state.hoverSrc === 'seq' && state.hoverPos >= base && state.hoverPos < end) { ctx.fillStyle = THEME.dark ? 'rgba(255,255,255,0.08)' : 'rgba(30,40,52,0.08)'; const j = state.hoverPos - base; ctx.fillRect(svX(j), yT, SV.cw, strandH); }
  // position numbers at both ends of the row
  ctx.font = `${Math.max(10, f * 0.85)}px ${THEME.font}`; ctx.fillStyle = THEME.faint; ctx.textBaseline = 'middle';
  ctx.textAlign = 'right'; ctx.fillText(fmt(base + 1), SV.left - 10, yT + SVH.strand / 2);
  ctx.textAlign = 'left'; ctx.fillText(fmt(end), svXEnd(cnt) + 9, yT + SVH.strand / 2);
  // strands
  ctx.font = mono; ctx.textAlign = 'left';
  const seg = doc.seq.substr(base, cnt);
  const colorAt = new Array(cnt).fill(null);
  for (const c of doc.colorRanges) for (const [a, b] of overlap(c)) for (let j = a; j < b; j++) colorAt[j] = c.color;
  const gx = f * 0.025;
  for (let j = 0; j < cnt; j++) { ctx.fillStyle = colorAt[j] || THEME.ink; ctx.fillText(seg[j], svX(j) + gx, yT + SVH.strand / 2 + 0.5); }
  if (S.comp) { for (let j = 0; j < cnt; j++) { ctx.fillStyle = colorAt[j] ? colorAt[j] : THEME.muted; ctx.globalAlpha = colorAt[j] ? 0.7 : 1; ctx.fillText(COMP[seg[j]] || 'N', svX(j) + gx, yB + SVH.strand / 2 + 0.5); } ctx.globalAlpha = 1; }
  // enzyme / comment labels with cut marks
  ctx.textBaseline = 'alphabetic';
  for (const e of row.enz) {
    if (e.L >= 8) continue; const ly = y + row.yEnz + (row.nEnz - e.L) * SVH.enz - 2; const col = e.kind === 'enzyme' ? THEME.enz : THEME.comment;
    const ehl = e.kind === 'enzyme' && state.mapHL === 'enzyme|' + e.s.enz + ':' + e.s.pos;
    ctx.font = `${e.bold || ehl ? '650 ' : ''}${SV.lab}px ${THEME.font}`;
    ctx.fillStyle = ehl ? THEME.accent : col; ctx.textAlign = 'left'; ctx.fillText(e.text, e.x - 2, ly);
    ctx.strokeStyle = col; ctx.globalAlpha = 0.5; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(e.x + 0.5, ly + 2); ctx.lineTo(e.x + 0.5, yT); ctx.stroke(); ctx.globalAlpha = 1;
    if (e.kind === 'enzyme') {
      const bj = e.s.bcut - base; ctx.strokeStyle = col; ctx.lineWidth = 1.3; ctx.beginPath(); ctx.moveTo(e.x + 0.5, yT); ctx.lineTo(e.x + 0.5, yT + SVH.strand);
      if (S.comp && bj >= 0 && bj <= bpr) { const bx = svXEnd(bj) + 0.5; ctx.lineTo(bx, yT + SVH.strand); ctx.lineTo(bx, yB + SVH.strand); }
      ctx.stroke();
    }
  }
  const rowEndX = svXEnd(bpr);
  // primers
  const pfont = `${SV.lab}px ${THEME.font}`;
  const drawPrimer = (it, yy, next) => {
    const x0 = svX(it.a - base), x1 = svXEnd(it.b - base); const col = it.p.color || THEME.primer; const h = SVH.prim - 3; const fwd = it.site.strand === 1;
    const realTip = fwd ? it.b === mod(it.site.start + it.site.len - 1, n) + 1 : it.a === it.site.start;
    const tip = Math.min(6, (x1 - x0) / 2);
    ctx.fillStyle = col; ctx.globalAlpha = 0.88; ctx.beginPath();
    if (fwd) { ctx.moveTo(x0, yy); ctx.lineTo(x1 - (realTip ? tip : 0), yy); ctx.lineTo(x1, yy + h / 2); ctx.lineTo(x1 - (realTip ? tip : 0), yy + h); ctx.lineTo(x0, yy + h); }
    else { ctx.moveTo(x1, yy); ctx.lineTo(x0 + (realTip ? tip : 0), yy); ctx.lineTo(x0, yy + h / 2); ctx.lineTo(x0 + (realTip ? tip : 0), yy + h); ctx.lineTo(x1, yy + h); }
    ctx.closePath(); ctx.fill(); ctx.globalAlpha = 1;
    if (state.mapHL === 'primer|' + it.p.id) { ctx.strokeStyle = THEME.accent; ctx.lineWidth = 2; ctx.stroke(); }
    ctx.font = pfont; const tw = ctx.measureText(it.p.name).width; ctx.textBaseline = 'middle';
    if (tw + 10 < x1 - x0) { ctx.fillStyle = textOn(toHex(col) || '#4e9a74'); ctx.textAlign = 'center'; ctx.fillText(it.p.name, (x0 + x1) / 2, yy + h / 2 + 0.5); }
    else if (next - x1 > tw + 8) { ctx.fillStyle = col; ctx.textAlign = 'left'; ctx.fillText(it.p.name, x1 + 4, yy + h / 2 + 0.5); }
    it._box = [x0, yy, x1, yy + h];
  };
  const nextInLane = (list, it) => { let nx = rowEndX + SV.right; for (const o of list) if (o !== it && o.L === it.L && o.a >= it.b) nx = Math.min(nx, svX(o.a - base)); return nx; };
  for (const it of row.fp) drawPrimer(it, y + row.yFp + (row.nFp - 1 - it.L) * SVH.prim + 1.5, nextInLane(row.fp, it));
  for (const it of row.rp) drawPrimer(it, y + row.yRp + it.L * SVH.prim + 1.5, nextInLane(row.rp, it));
  // features
  const ffont = `600 ${Math.max(10, f * 0.8)}px ${THEME.font}`;
  for (const it of row.feat) {
    const fe = it.f; const yy = y + row.yFeat + it.L * SVH.feat; const h = SVH.feat - 4;
    const x0 = svX(it.a - base), x1 = svXEnd(it.b - base);
    const fEnd = mod(fe.start + fe.len - 1, n) + 1; const tipR = fe.strand === 1 && it.b === fEnd; const tipL = fe.strand === -1 && it.a === fe.start;
    const tip = Math.min(h * 0.55, (x1 - x0) / 2);
    const fc = featColor(fe); ctx.fillStyle = fc; ctx.beginPath();
    ctx.moveTo(x0 + (tipL ? tip : 0), yy); ctx.lineTo(x1 - (tipR ? tip : 0), yy); ctx.lineTo(x1, yy + (tipR ? h / 2 : 0)); if (!tipR) ctx.lineTo(x1, yy + h); else ctx.lineTo(x1 - tip, yy + h);
    ctx.lineTo(x0 + (tipL ? tip : 0), yy + h); ctx.lineTo(x0, yy + (tipL ? h / 2 : h)); if (!tipL) ctx.lineTo(x0, yy); ctx.closePath(); ctx.fill();
    const st = featStroke(fc); ctx.strokeStyle = st.c; ctx.lineWidth = st.w; ctx.lineJoin = 'round'; ctx.stroke();
    if (state.mapHL === 'feature|' + fe.id) { ctx.strokeStyle = THEME.accent; ctx.lineWidth = 2.4; ctx.stroke(); } // hovered here, on the map or in the list
    ctx.font = ffont; ctx.textBaseline = 'middle';
    const label = (fe.strand === -1 ? '◂ ' : '') + fe.name + (fe.strand === 1 ? ' ▸' : '');
    const tw = ctx.measureText(label).width, tn = ctx.measureText(fe.name).width;
    if (tw + 8 < x1 - x0) { ctx.textAlign = 'center'; ctx.fillStyle = textOn(fc); ctx.fillText(label, (x0 + x1) / 2, yy + h / 2 + 0.5); }
    else if (tn + 6 < x1 - x0) { ctx.textAlign = 'center'; ctx.fillStyle = textOn(fc); ctx.fillText(fe.name, (x0 + x1) / 2, yy + h / 2 + 0.5); }
    else if (nextInLane(row.feat, it) - x1 > tn + 8) { ctx.textAlign = 'left'; ctx.fillStyle = THEME.ink2; ctx.fillText(fe.name, x1 + 5, yy + h / 2 + 0.5); }
    it._box = [x0, yy, x1, yy + h];
  }
  // translations
  ctx.font = `${f - 1}px ${THEME.mono}`; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
  for (const it of row.trans) {
    const fe = it.f; const yy = y + row.yTrans + it.L * SVH.trans; const cp = cdsPhase(fe);
    for (let p = it.a; p < it.b; p++) {
      const d = (fe.strand === -1 ? mod(fe.start + fe.len - 1 - p, n) : mod(p - fe.start, n)) - cp; if (d < 0) continue;
      const k = Math.floor(d / 3), ph = d % 3; if (cp + k * 3 + 3 > fe.len) continue;
      const j = p - base; ctx.fillStyle = featColor(fe); ctx.globalAlpha = k % 2 ? 0.22 : 0.42; ctx.fillRect(svX(j), yy + 1, (SV.gap && j % 10 === 9) ? SV.cw : (svX(j + 1) - svX(j)), SVH.trans - 2); ctx.globalAlpha = 1;
      const codonStart = fe.strand === -1 ? mod(fe.start + fe.len - cp - 3 * k - 3, n) : mod(fe.start + cp + 3 * k, n);
      if (S.aa3 || ph === 1) {
        let c = subseq(doc, codonStart, 3); if (fe.strand === -1) c = revcomp(c); const aa = codonAA(c);
        const ch = S.aa3 ? (AA3[aa] || 'Xaa')[fe.strand === -1 ? 2 - ph : ph] : aa;
        ctx.fillStyle = aa === '*' ? THEME.bad || '#c06262' : THEME.ink; ctx.fillText(ch, svX(j) + SV.cw / 2, yy + SVH.trans / 2 + 0.5);
      }
    }
    it._box = [svX(it.a - base), yy, svXEnd(it.b - base), yy + SVH.trans];
  }
  // 3-frame translation
  if (row.nFrames) {
    for (let fr = 0; fr < 3; fr++) {
      const yy = y + row.yFrames + fr * SVH.trans; ctx.fillStyle = THEME.faint; ctx.font = `${SV.lab}px ${THEME.font}`; ctx.textAlign = 'right'; ctx.fillText('+' + (fr + 1), SV.left - 10, yy + SVH.trans / 2);
      ctx.font = `${f - 1}px ${THEME.mono}`; ctx.textAlign = 'center';
      for (let p = base; p < end; p++) {
        const ph = mod(p - fr, 3); if (ph !== 1) continue; const cs = p - 1; if (cs < 0 || cs + 3 > n) continue;
        const aa = codonAA(doc.seq.substr(cs, 3)); const j = p - base;
        ctx.fillStyle = aa === '*' ? (THEME.bad || '#c06262') : aa === 'M' ? (THEME.good || '#4f9472') : THEME.muted; ctx.fillText(S.aa3 ? AA3[aa] : aa, svX(j) + SV.cw / 2, yy + SVH.trans / 2 + 0.5);
      }
    }
  }
  // sequencing reads
  if (row.cons) drawConsTrack(ctx, doc, row, y + row.yCons, base, cnt);
  row.reads.forEach((it, k) => drawReadTrack(ctx, doc, it, y + row.yReads + k * SV.readH, base, cnt));
  // caret
  if (sel && sel.len === 0 && sel.start >= base && (sel.start < end || (sel.start === n && end === n))) {
    const j = sel.start - base; const x = j === 0 ? SV.left - 1 : svXEnd(j) + (SV.gap && j % 10 === 0 ? SV.gap / 2 : 0.5);
    ctx.fillStyle = THEME.accent; ctx.fillRect(Math.round(x) - 1, yT - 2, 2, strandH + 4);
  }
}

/* consensus of all reads in one row: coverage strip and consensus bases (differences highlighted) */
function drawConsTrack(ctx, doc, row, y, base, cnt) {
  const S = traceSummary(doc); const hdr = SV.lab + 4, yStrip = y + hdr, yL = yStrip + 6;
  let first = -1, last = -1; for (let j = 0; j < cnt; j++) if (S.any[base + j]) { if (first < 0) first = j; last = j; } if (first < 0) return;
  row._consBox = [svX(first), y, svXEnd(last + 1), yL + SVH.strand];
  ctx.font = `600 ${SV.lab}px ${THEME.font}`; ctx.fillStyle = THEME.ink2; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
  ctx.fillText(`Consensus of ${S.reads.length} reads`, svX(first) + 2, y + hdr / 2 + 1);
  for (let j = first; j <= last; j++) { const k = S.cls[base + j]; ctx.fillStyle = covColor(k); ctx.globalAlpha = k === COV.NONE ? 0.5 : 1; ctx.fillRect(svX(j), yStrip + (k === COV.NONE ? 1.5 : 0), (SV.gap && j % 10 === 9) ? SV.cw : svX(j + 1) - svX(j), k === COV.NONE ? 1.5 : 4); ctx.globalAlpha = 1; }
  ctx.font = `${SV.font}px ${THEME.mono}`; const gx = SV.font * 0.025, ym = yL + SVH.strand / 2 + 0.5;
  for (let j = first; j <= last; j++) {
    const pos = base + j, c = S.cons.get(pos); if (!c) continue; const x = svX(j);
    if (c.base === doc.seq[pos]) { ctx.fillStyle = THEME.ink2; ctx.globalAlpha = c.q < 20 ? 0.4 : 1; ctx.fillText(c.base, x + gx, ym); ctx.globalAlpha = 1; if (S.diffAt.get(pos)) { ctx.fillStyle = diffAmber(); ctx.fillRect(x, yL + SVH.strand - 3, SV.cw, 2.5); } continue; }
    const d = S.diffAt.get(pos), st = d ? d.status : 'weak';
    ctx.fillStyle = st === 'confirmed' ? diffRed() : st === 'conflict' ? diffAmber() : (THEME.faint || '#9aa5b4'); ctx.fillRect(x, yL + 1, SV.cw, SVH.strand - 2);
    ctx.fillStyle = '#fff'; ctx.fillText(c.base === '-' ? '–' : c.base, x + gx, ym);
  }
  for (const [pos, ins] of S.consIns) { const j = pos - base; if (j <= first || j > last) continue; const bx = (svXEnd(j) + svX(j)) / 2; const d = S.insDiffAt.get(pos); ctx.fillStyle = d && d.status === 'conflict' ? diffAmber() : '#8a5cd0'; ctx.beginPath(); ctx.moveTo(bx - 4, yL - 1); ctx.lineTo(bx + 4, yL - 1); ctx.lineTo(bx, yL + 5); ctx.closePath(); ctx.fill(); ctx.fillRect(bx - 0.75, yL + 3, 1.5, SVH.strand - 4); }
}

/* one sequencing read in one row: header, quality bars, chromatogram, base calls with differences */
function drawReadTrack(ctx, doc, it, y, base, cnt) {
  const S = state.settings, n = doc.seq.length, { t, a } = it, D = trData(t), flip = a.strand === -1;
  const hdr = SV.lab + 4, chH = S.chrom !== false ? (S.traceH || 46) : 0, yC = y + hdr, yBot = yC + chH, yL = yBot + 2;
  const cols = []; for (let j = it.ra - base; j < it.rb - base; j++) { const o = mod(base + j - a.start, n); if (o < a.len) cols.push({ j, o, b: a.refRead[o] }); }
  if (!cols.length) return;
  const x0 = svX(cols[0].j), x1 = svXEnd(cols[cols.length - 1].j + 1);
  it._box = [x0, y, x1, yL + SVH.strand];
  ctx.fillStyle = THEME.dark ? 'rgba(255,255,255,0.025)' : 'rgba(30,40,52,0.025)'; ctx.fillRect(x0, y + 1, x1 - x0, yL + SVH.strand - y - 1);
  ctx.font = `${SV.lab}px ${THEME.font}`; ctx.fillStyle = THEME.read; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
  ctx.fillText(`${a.strand === 1 ? '→' : '←'} ${t.name}`, x0 + 2, y + hdr / 2 + 1);
  const shown = b => flip ? (COMP[t.seq[b]] || 'N') : t.seq[b];
  if (chH) {
    for (const c of cols) if (c.b >= 0) { const q = D.qual[c.b]; const h = Math.min(1, q / 60) * chH * 0.9; ctx.fillStyle = qvCol(q); ctx.globalAlpha = 0.2; ctx.fillRect(svX(c.j) + 1, yBot - h, SV.cw - 2, h); ctx.globalAlpha = 1; }
    // trace points mapped to x: each called peak sits over its base; half a base is added at both ends of the row
    const pts = cols.filter(c => c.b >= 0).map(c => ({ x: svX(c.j) + SV.cw / 2, p: D.ploc[c.b], b: c.b }));
    if (pts.length) {
      const step = flip ? -1 : 1; const f0 = pts[0], fl = pts[pts.length - 1];
      const pb = f0.b - step, nb = fl.b + step;
      if (pb >= 0 && pb < t.seq.length) pts.unshift({ x: f0.x - SV.cw / 2, p: Math.round((D.ploc[pb] + f0.p) / 2) });
      if (nb >= 0 && nb < t.seq.length) pts.push({ x: fl.x + SV.cw / 2, p: Math.round((D.ploc[nb] + fl.p) / 2) });
      ctx.save(); ctx.beginPath(); ctx.rect(x0, yC - 2, x1 - x0, chH + 3); ctx.clip(); ctx.lineWidth = 1.1;
      for (const Lt of 'ACGT') {
        const data = D.ch[flip ? COMP[Lt] : Lt]; ctx.strokeStyle = baseCol(Lt); ctx.beginPath(); let first = true;
        for (let k = 0; k + 1 < pts.length; k++) {
          const A = pts[k], B = pts[k + 1]; const steps = Math.abs(B.p - A.p); if (!steps) continue; const sg = Math.sign(B.p - A.p);
          for (let s2 = 0; s2 <= steps; s2++) { const v = Math.max(0, data[A.p + sg * s2] || 0); const xx = A.x + (B.x - A.x) * s2 / steps, yy = yBot - Math.min(1.05, v / D.scale) * chH; if (first) { ctx.moveTo(xx, yy); first = false; } else ctx.lineTo(xx, yy); }
        }
        ctx.stroke();
      }
      ctx.restore();
    }
  }
  ctx.font = `${SV.font}px ${THEME.mono}`; ctx.textAlign = 'left'; ctx.textBaseline = 'middle'; const gx = SV.font * 0.025, ym = yL + SVH.strand / 2 + 0.5;
  for (const c of cols) {
    const x = svX(c.j); const ref = doc.seq[mod(base + c.j, n)];
    if (c.b < 0) { ctx.fillStyle = THEME.bad || diffRed(); ctx.fillText('–', x + gx, ym); continue; }
    const B = shown(c.b), q = D.qual[c.b];
    if (B !== ref) { ctx.fillStyle = q >= 20 ? diffRed() : diffAmber(); ctx.fillRect(x, yL + 1, SV.cw, SVH.strand - 2); ctx.fillStyle = '#fff'; }
    else { ctx.fillStyle = THEME.muted; ctx.globalAlpha = q < 20 ? 0.45 : 1; }
    ctx.fillText(B, x + gx, ym); ctx.globalAlpha = 1;
  }
  for (const c of cols) { const ins = a.ins.get(c.o); if (!ins || c.o === 0) continue; const bx = c.j === 0 ? svX(0) : (svXEnd(c.j) + svX(c.j)) / 2; ctx.fillStyle = '#8a5cd0'; ctx.beginPath(); ctx.moveTo(bx - 4, yL - 1); ctx.lineTo(bx + 4, yL - 1); ctx.lineTo(bx, yL + 5); ctx.closePath(); ctx.fill(); ctx.fillRect(bx - 0.75, yL + 3, 1.5, SVH.strand - 4); }
}

/* hit testing */
function svHit(clientX, clientY) {
  const sc = $('#seqScroll'); const rc = sc.getBoundingClientRect(); const x = clientX - rc.left; let y = clientY - rc.top + svTop();
  if (!SV.nRows) return null;
  y = SV.wrap ? mod(y, SV.total) : clamp(y, 0, Math.max(0, SV.total - 1));
  const r = svRowAt(y); const row = SV.rows[r]; const yr = y - SV.offs[r]; const base = r * SV.bpr; const vy = clientY - rc.top;
  const res = { r, base, x, y: yr, pos: Math.min(activeDoc().seq.length, base + svIndexAt(x, true)), idx: Math.min(activeDoc().seq.length - 1, base + svIndexAt(x, false)) };
  const inBox = it => it._box && x >= it._box[0] && x <= it._box[2] && vy >= it._box[1] && vy <= it._box[3];
  for (const it of row.feat) if (inBox(it)) return { ...res, kind: 'feature', item: it.f };
  for (const it of row.fp.concat(row.rp)) if (inBox(it)) return { ...res, kind: 'primer', item: it.p, site: it.site };
  for (const it of row.trans) if (inBox(it)) return { ...res, kind: 'trans', item: it.f };
  for (const it of row.reads) if (inBox(it)) return { ...res, kind: 'read', item: it };
  if (row._consBox && x >= row._consBox[0] && x <= row._consBox[2] && vy >= row._consBox[1] && vy <= row._consBox[3]) return { ...res, kind: 'cons' };
  if (yr < row.yTop) {
    const ctx = $('#seqCanvas').getContext('2d'); ctx.font = `${SV.lab}px ${THEME.font}`;
    for (const e of row.enz) { const ly = row.yEnz + (row.nEnz - e.L) * SVH.enz - 2; const w = ctx.measureText(e.text).width; if (x >= e.x - 3 && x <= e.x + w && yr >= ly - SV.lab && yr <= ly + 2) return { ...res, kind: e.kind, item: e.kind === 'enzyme' ? e.s : e.c }; }
  }
  return { ...res, kind: 'strand' };
}
function seqVisibleRange(doc) { // bases shown in the sequence view right now (shaded on the small map)
  const sc = $('#seqScroll'); if (!SV.nRows || SV.docId !== doc.id || !sc.clientHeight || $('#seqPane').offsetParent === null) return null; const n = doc.seq.length;
  const t = SV.wrap ? mod(svTop(), SV.total) : clamp(svTop(), 0, SV.total);
  const r0 = svRowAt(t); let rows = 1, y = SV.offs[r0] + SV.rows[r0].h - t;
  while (y < sc.clientHeight && rows < SV.nRows) { y += SV.rows[(r0 + rows) % SV.nRows].h; rows++; }
  const len = Math.min(n, rows * SV.bpr); return { start: mod(r0 * SV.bpr, n), len };
}
function scrollSeqTo(pos, center = true) {
  const doc = activeDoc(); if (!doc || !SV.nRows) return; svLayout(doc); const sc = $('#seqScroll');
  const r = Math.floor(clamp(pos, 0, Math.max(0, doc.seq.length - 1)) / SV.bpr); const y = SV.offs[r], h = SV.rows[r].h;
  const t = SV.wrap ? mod(svTop(), SV.total) : svTop();
  const d = SV.wrap ? mod(y - t, SV.total) : y - t;
  if (d >= 10 && d + h <= sc.clientHeight - 10) return; // already in view
  svSetTop(center ? y - sc.clientHeight / 3 : y);
}

function initSeqEvents() {
  const sc = $('#seqScroll'); let drag = null;
  sc.addEventListener('scroll', () => { svRecenter(); requestAnimationFrame(renderSeq); scheduleMiniRender(); });
  sc.addEventListener('mousedown', e => {
    const doc = activeDoc(); if (!doc || e.button !== 0) return; sc.focus({ preventScroll: true });
    if (!doc.seq.length) { setSel(doc, { start: 0, len: 0 }, 'seq'); return; }
    const h = svHit(e.clientX, e.clientY); if (!h) return;
    if (e.detail === 2 && h.kind === 'feature') { editFeatureDialog(doc, h.item); return; }
    if (e.detail === 2 && h.kind === 'primer') { editPrimerDialog(doc, h.item); return; }
    if (e.detail === 2 && h.kind === 'comment') { editCommentDialog(doc, h.item); return; }
    if (h.kind === 'cons') { if (e.detail === 2) { const c = traceSummary(doc).cons.get(h.idx); const best = c && c.list.slice().sort((p, q) => q.q - p.q)[0]; if (best) openTraceViewer(doc, best.t, null, h.idx); } else setSel(doc, { start: h.idx, len: 1 }, 'seq'); return; }
    if (h.kind === 'read') { state.focus.traces = h.item.t.id; if (e.detail === 2) openTraceViewer(doc, h.item.t, null, h.idx); else setSel(doc, { start: h.idx, len: 1 }, 'seq'); return; }
    if (h.kind === 'feature' || h.kind === 'trans') { setSel(doc, { start: h.item.start, len: h.item.len }, 'seq'); focusItem('features', h.item.id); return; }
    if (h.kind === 'primer') { setSel(doc, { start: h.site.start, len: h.site.len }, 'seq'); focusItem('primers', h.item.id); return; }
    if (h.kind === 'enzyme') { setSel(doc, { start: h.item.pos, len: h.item.len }, 'seq'); return; }
    if (h.kind === 'comment') { setSel(doc, { start: h.item.pos, len: 1 }, 'seq'); return; }
    const anchor = e.shiftKey && doc._sel ? (doc._sel.anchor ?? doc._sel.start) : h.pos;
    drag = { anchor };
    if (e.shiftKey) selectTo(doc, anchor, h.pos); else setSel(doc, { start: h.pos, len: 0, anchor: h.pos }, 'seq');
  });
  window.addEventListener('mousemove', e => {
    const doc = activeDoc(); if (!doc || !doc.seq.length) return;
    const rc = sc.getBoundingClientRect();
    const inside = e.clientX >= rc.left && e.clientX <= rc.right && e.clientY >= rc.top && e.clientY <= rc.bottom;
    if (drag) {
      if (e.clientY < rc.top + 20) sc.scrollTop -= 18; else if (e.clientY > rc.bottom - 20) sc.scrollTop += 18;
      const h = svHit(e.clientX, clamp(e.clientY, rc.top + 1, rc.bottom - 1)); if (h) selectTo(doc, drag.anchor, h.pos);
      return;
    }
    if (inside && e.target.closest('#seqScroll')) {
      const h = svHit(e.clientX, e.clientY); if (!h) return;
      const prev = state.hoverPos; state.hoverPos = h.idx; state.hoverSrc = 'seq';
      showHoverInfo(doc, h.idx, null, e, h);
      const it = h.item; setMapHL(h.kind === 'feature' || h.kind === 'trans' ? 'feature|' + it.id : h.kind === 'primer' ? 'primer|' + it.id : h.kind === 'enzyme' ? 'enzyme|' + it.enz + ':' + it.pos : h.kind === 'read' ? 'read|' + it.t.id : h.kind === 'comment' ? 'comment|' + it.id : null);
      if (prev !== h.idx) { requestAnimationFrame(renderSeq); scheduleMapRender(); }
    }
  });
  window.addEventListener('mouseup', () => { drag = null; });
  sc.addEventListener('mouseleave', () => { setMapHL(null); if (state.hoverSrc === 'seq') { state.hoverPos = null; hideTip(); requestAnimationFrame(renderSeq); scheduleMapRender(); updateStatus(); } });
  sc.addEventListener('contextmenu', e => { e.preventDefault(); const doc = activeDoc(); if (!doc) return; const h = svHit(e.clientX, e.clientY); showContextMenu(e, doc, h ? h.pos : 0, null, h); });
  sc.addEventListener('keydown', e => seqKey(e));
  sc.addEventListener('paste', e => { const t = e.clipboardData.getData('text'); if (t) { e.preventDefault(); pasteText(t); } });
  sc.addEventListener('copy', e => { const doc = activeDoc(); if (!doc || !doc._sel || !doc._sel.len) return; e.preventDefault(); const s = subseq(doc, doc._sel.start, doc._sel.len); e.clipboardData.setData('text/plain', s); state.clip = { text: s, ann: annotationsInRange(doc, doc._sel) }; toast(`Copied ${fmt(s.length)} bp`); });
  sc.addEventListener('cut', e => { const doc = activeDoc(); if (!doc || !doc._sel || !doc._sel.len || isLocked()) return; e.preventDefault(); const s = subseq(doc, doc._sel.start, doc._sel.len); e.clipboardData.setData('text/plain', s); state.clip = { text: s, ann: annotationsInRange(doc, doc._sel) }; deleteSelection(); });
}
function selectTo(doc, anchor, pos) { const a = Math.min(anchor, pos), b = Math.max(anchor, pos); setSel(doc, { start: a, len: b - a, anchor }, 'seq'); }
function seqKey(e) {
  const doc = activeDoc(); if (!doc) return; const n = doc.seq.length; const sel = doc._sel || { start: 0, len: 0 };
  const ctrl = e.ctrlKey || e.metaKey;
  if (ctrl && e.key.toLowerCase() === 'a') { e.preventDefault(); setSel(doc, { start: 0, len: n, anchor: 0 }, 'seq'); return; }
  if (ctrl) return; // other shortcuts handled globally
  const move = (to) => { e.preventDefault(); to = clamp(to, 0, n); if (e.shiftKey) { const anc = sel.anchor ?? sel.start; selectTo(doc, anc, to); } else setSel(doc, { start: to, len: 0, anchor: to }, 'seq'); scrollSeqTo(to, false); };
  const caret = sel.len && !e.shiftKey ? null : (sel.anchor != null && sel.len ? (sel.anchor === sel.start ? sel.start + sel.len : sel.start) : sel.start);
  if (e.key === 'ArrowLeft') return move((caret ?? sel.start) - 1 + (sel.len && !e.shiftKey ? 1 : 0));
  if (e.key === 'ArrowRight') return move((caret ?? sel.start + sel.len) + 1 - (sel.len && !e.shiftKey ? 1 : 0));
  if (e.key === 'ArrowUp') return move((caret ?? sel.start) - SV.bpr);
  if (e.key === 'ArrowDown') return move((caret ?? sel.start) + SV.bpr);
  if (e.key === 'Home') return move(Math.floor((caret ?? sel.start) / SV.bpr) * SV.bpr);
  if (e.key === 'End') return move(Math.min(n, Math.floor((caret ?? sel.start) / SV.bpr) * SV.bpr + SV.bpr));
  if (e.key === 'Escape') { setSel(doc, { start: sel.start, len: 0 }, 'seq'); return; }
  if (e.key === 'Backspace' || e.key === 'Delete') {
    e.preventDefault(); if (isLocked()) return lockedMsg();
    if (sel.len) return deleteSelection();
    if (e.key === 'Backspace' && sel.start > 0) { pushUndo(doc, 'Delete base'); applyDelete(doc, { start: sel.start - 1, len: 1 }); setSel(doc, { start: sel.start - 1, len: 0 }, 'seq'); afterEdit(); }
    if (e.key === 'Delete' && sel.start < n) { pushUndo(doc, 'Delete base'); applyDelete(doc, { start: sel.start, len: 1 }); setSel(doc, { start: sel.start, len: 0 }, 'seq'); afterEdit(); }
    return;
  }
  if (e.key.length === 1 && /[ACGTURYKMSWBVDHNacgturykmswbvdhn]/.test(e.key)) { e.preventDefault(); if (isLocked()) return lockedMsg(); insertAtSelection(e.key.toUpperCase(), 'Type'); }
}
