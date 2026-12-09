/* ============================================================
   MAP VIEW: circular and linear SVG maps (zoom, pan, rotate)
   ============================================================ */
let THEME = {};
function isDark() { const t = document.documentElement.dataset.theme; return t ? t === 'dark' : matchMedia('(prefers-color-scheme: dark)').matches; }
function readTheme() {
  const cs = getComputedStyle(document.documentElement); const g = k => cs.getPropertyValue(k).trim();
  THEME = { bg: g('--surface'), ink: g('--ink'), ink2: g('--ink2'), muted: g('--muted'), faint: g('--faint'), line: g('--line'), line2: g('--line2'), accent: g('--accent'), accentInk: g('--accent-ink'), sel: g('--sel'), selStrong: g('--sel-strong'), selLine: g('--sel-line'), hit: g('--hit'), enz: g('--enz'), primer: g('--primer'), orf: g('--orf'), comment: g('--comment'), read: g('--read') || '#5b86c9', surface2: g('--surface2'), surface3: g('--surface3'), bad: g('--bad'), good: g('--good'), font: g('--font'), mono: g('--mono'), dark: isDark() };
}
const LIGHT_EXPORT_THEME = { bg: '#ffffff', ink: '#1e2834', ink2: '#3d4a5a', muted: '#6b788a', faint: '#9aa5b4', line: '#dbe1e9', line2: '#c9d2dd', surface3: '#eaeef4', enz: '#5d6c82', primer: '#4e9a74', orf: '#b49a6a', comment: '#c07f3a', accent: '#5a7db5', read: '#5b86c9', dark: false };
const _mctx = document.createElement('canvas').getContext('2d');
function textW(t, size = 11, weight = 400) { _mctx.font = `${weight} ${size}px ${THEME.font || 'sans-serif'}`; return _mctx.measureText(t).width; }
function niceStep(raw) { const p = Math.pow(10, Math.floor(Math.log10(Math.max(raw, 1e-9)))); const f = raw / p; return Math.max(1, (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * p); }
const xmlEsc = s => esc(s);
function shade(hex, f) { // f<0 darken, f>0 lighten
  const c = toHex(hex) || '#9aa5b4'; let r = parseInt(c.slice(1, 3), 16), g = parseInt(c.slice(3, 5), 16), b = parseInt(c.slice(5, 7), 16);
  if (f < 0) { r *= 1 + f; g *= 1 + f; b *= 1 + f; } else { r += (255 - r) * f; g += (255 - g) * f; b += (255 - b) * f; }
  return '#' + [r, g, b].map(x => Math.round(clamp(x, 0, 255)).toString(16).padStart(2, '0')).join('');
}
function featStroke(color) { // outline that keeps every feature crisp against the background
  const L = luminance(color);
  if (L > 0.78) return THEME.dark ? { c: shade(color, -0.5), w: 1.2 } : { c: 'rgba(40,52,70,0.72)', w: 1.35 };
  return { c: shade(color, -0.42), w: 1.1 };
}
const THICK_BY_TYPE = { CDS: 1, gene: 1, rep_origin: 1, mobile_element: 0.9, misc_RNA: 0.85, oriT: 0.85, promoter: 0.78, terminator: 0.78, 'protein tag': 0.8, sig_peptide: 0.8, regulatory: 0.7, misc_feature: 0.7, RBS: 0.66, protein_bind: 0.66, repeat_region: 0.6, primer_bind: 0.55, other: 0.75 };
const thickF = f => state.settings.thickByType ? (THICK_BY_TYPE[schemeKey(f.type)] ?? 0.75) : 1;
const shaded = () => state.settings.featStyle !== 'flat';
/* GC content in a window around each position (prefix sums, cached per sequence version) */
function gcPrefix(doc) { const c = docCache(doc); if (c.gcP) return c.gcP; const s = doc.seq, n = s.length, P = new Int32Array(n + 1); for (let i = 0; i < n; i++) { const x = s.charCodeAt(i); P[i + 1] = P[i] + (x === 71 || x === 67 || x === 83 ? 1 : 0); } c.gcP = P; return P; }
function gcIn(doc, a, b) { // GC fraction of [a,b); wraps on circular sequences
  const n = doc.seq.length, P = gcPrefix(doc); if (!doc.circular) { a = clamp(Math.round(a), 0, n); b = clamp(Math.round(b), 0, n); } else { a = Math.round(a); b = Math.round(b); }
  if (b <= a) return P[n] / Math.max(1, n); const f = x => { const k = Math.floor(x / n); return k * P[n] + P[x - k * n]; }; return (f(b) - f(a)) / (b - a);
}
const gcWin = n => clamp(Math.round(n / 100), 25, 5000);
/* where unique cutters cluster: smoothed density of the cut positions of every enzyme that cuts once */
function uniqueCuts(doc) { const c = docCache(doc); if (c.uCuts) return c.uCuts; const sites = findEnzymeSites(doc); c.uCuts = ENZYMES.filter(e => sites[e.name].length === 1).map(e => ({ enz: e.name, cut: sites[e.name][0].cut, six: e.site.replace(/N/g, '').length >= 6 })); return c.uCuts; }
function cutDensity(doc, a, b, bins) { // density per bin over [a,b), 0..1
  const n = doc.seq.length, cuts = uniqueCuts(doc), out = new Float32Array(bins), sig = Math.max((b - a) / bins * 1.6, n / 140), w = (b - a) / bins;
  for (let i = 0; i < bins; i++) { const p = a + (i + 0.5) * w; let v = 0; for (const c of cuts) { let d = Math.abs(c.cut - p); if (doc.circular) d = Math.min(mod(d, n), n - mod(d, n)); if (d < sig * 3) v += Math.exp(-d * d / (2 * sig * sig)) * (c.six ? 1 : 0.6); } out[i] = v; }
  return out;
}
const heatCol = () => state.settings.cbSafe ? '#e69f00' : (THEME.dark ? '#e8a25a' : '#dd7a2f');
function heatTip(doc, pos) { const n = doc.seq.length, R = Math.max(30, n / 40); const near = uniqueCuts(doc).filter(c => { let d = Math.abs(c.cut - pos); if (doc.circular) d = Math.min(d, n - d); return d <= R; }).sort((x, y) => x.cut - y.cut); return near.length ? `Unique cutters within ${fmt(Math.round(R))} bp of ${fmt(pos + 1)} (${near.length}):\n${near.slice(0, 14).map(c => `${c.enz} (${fmt(c.cut)})`).join(', ')}${near.length > 14 ? ' …' : ''}${near.length >= 2 ? '\nTwo of these could open the plasmid here for cloning.' : ''}` : `No unique cutters within ${fmt(Math.round(R))} bp of ${fmt(pos + 1)}`; }
const diffRed = () => state.settings.cbSafe ? '#d55e00' : '#d64545', diffAmber = () => state.settings.cbSafe ? '#e69f00' : '#e0a83c'; // read differences
function enzLabel(s) { return state.settings.enzPos ? `${s.enz} (${s.cut})` : s.enz; }

function mapView(doc) {
  const v = doc.view || (doc.view = {}); const n = doc.seq.length;
  if (v.zoom == null) Object.assign(v, { zoom: 1, panX: 0, panY: 0, rot: 0 });
  const okSpan = v.lin && v.lin[1] - v.lin[0] >= Math.min(10, n) && v.lin[1] - v.lin[0] <= n * 1.0001;
  if (doc.circular && okSpan && n) { const k = Math.floor(v.lin[0] / n); if (k) v.lin = [v.lin[0] - k * n, v.lin[1] - k * n]; }
  else if (!okSpan || v.lin[0] >= n || v.lin[1] <= 0) v.lin = [0, n];
  if (!doc.circular) v.mapType = 'linear'; else if (!v.mapType) v.mapType = 'circular';
  return v;
}
let MAPGEO = null; // geometry of the last render, used for hit-testing

function laneAssign(items, n) { // items with start,len; greedy lanes, longest first
  const order = items.map((it, i) => i).sort((a, b) => items[b].len - items[a].len);
  const lanes = []; const res = new Array(items.length);
  for (const i of order) {
    const parts = rangeParts(items[i], n); let L = 0;
    for (; ; L++) { lanes[L] = lanes[L] || []; if (!lanes[L].some(o => parts.some(([a, b]) => o.some(([c, d]) => a < d + 1 && c < b + 1)))) { lanes[L].push(parts); break; } }
    res[i] = L;
  }
  return res;
}
function pxPack(ext) { // ext: [x0,x1] in pixels; returns lane per item
  const order = ext.map((_, i) => i).sort((a, b) => ext[a][0] - ext[b][0]); const ends = []; const res = [];
  for (const i of order) { let L = 0; while (ends[L] != null && ends[L] > ext[i][0] - 5) L++; ends[L] = ext[i][1]; res[i] = L; }
  return res;
}
function pxPackMulti(exts) { // exts[i]: list of [x0,x1] intervals for item i (copies of a feature on an endless map)
  const order = exts.map((_, i) => i).filter(i => exts[i].length).sort((a, b) => exts[a][0][0] - exts[b][0][0]); const lanes = []; const res = exts.map(() => 0);
  for (const i of order) { let L = 0; while (lanes[L] && lanes[L].some(([c, d]) => exts[i].some(([a, b]) => a < d + 5 && c < b + 5))) L++; (lanes[L] = lanes[L] || []).push(...exts[i]); res[i] = L; }
  return res;
}
// Feature label inside an arrow: full name, or (style "inside") a shortened name; null when it does not fit.
function insideLabel(name, room, size) {
  const st = state.settings.labelStyle || 'auto'; if (st === 'outside' || st === 'off' || size < 7) return null;
  if (textW(name, size, 600) + 10 <= room) return name;
  if (st !== 'inside') return null;
  for (let k = name.length - 1; k >= 2; k--) { const t = name.slice(0, k).replace(/[\s_-]+$/, '') + '…'; if (textW(t, size, 600) + 8 <= room) return t; }
  return null;
}
function collectMapItems(doc) {
  const S = Object.assign({}, state.settings.show, { readMap: state.settings.readMap });
  const feats = S.features ? doc.features.filter(f => f.visible !== false) : [];
  const prim = S.primers ? primerSitesAll(doc) : [];
  const enzN = S.enzymes ? shownEnzymes(doc, state.settings) : [];
  const sites = findEnzymeSites(doc); const enz = [];
  enzN.forEach(nm => sites[nm].forEach(s => enz.push({ ...s, unique: sites[nm].length === 1, k: sites[nm].length })));
  const mixed = enz.some(e => !e.unique); enz.forEach(e => e.bold = state.settings.boldUnique && mixed && e.unique);
  const orfs = S.orfs ? findORFs(doc, state.settings.orfMin).slice(0, 60) : [];
  const comments = S.comments ? doc.comments : [];
  // sequencing reads: arrows and/or a coverage track, as chosen in Settings
  const tsum = traceSummary(doc);
  const reads = S.readMap === 'coverage' ? [] : tsum.reads;
  const cov = tsum.reads.length && S.readMap !== 'reads' ? tsum : null;
  return { feats, prim, enz, orfs, comments, reads, cov };
}
function posBadge(x, y, text, anchor = 'middle') {
  const w = textW(text, 10.5, 600) + 14; const bx = anchor === 'start' ? x : anchor === 'end' ? x - w : x - w / 2;
  return `<g pointer-events="none"><rect x="${bx.toFixed(1)}" y="${(y - 9).toFixed(1)}" width="${w.toFixed(1)}" height="18" rx="9" fill="${THEME.accent}"/><text x="${(bx + w / 2).toFixed(1)}" y="${y.toFixed(1)}" font-size="10.5" font-weight="600" fill="${THEME.bg}" text-anchor="middle" dominant-baseline="central">${text}</text></g>`;
}

function renderMap() {
  const svg = $('#mapSvg'); const doc = activeDoc();
  if (!doc || !doc.seq.length) { svg.innerHTML = ''; $('#mapNote').hidden = true; return; }
  readTheme();
  const W = svg.clientWidth || 600, H = svg.clientHeight || 500;
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.setAttribute('width', W); svg.setAttribute('height', H);
  const v = mapView(doc);
  svg.innerHTML = v.mapType === 'circular' ? circularSVG(doc, W, H, v) : linearSVG(doc, W, H, v);
  $('#rotateBox').hidden = v.mapType !== 'circular';
  $('#rotate').value = v.rot || 0;
  $$('#mapSeg button').forEach(b => { b.classList.toggle('on', b.dataset.map === v.mapType); if (b.dataset.map === 'circular') { b.disabled = !doc.circular; b.title = doc.circular ? 'Circular map' : 'Linear sequences are drawn as a linear map. Use Edit → Switch circular / linear to change the topology.'; } });
  updateMapNote(doc); applyMapHL(); updateZoomBar(doc); scheduleMiniRender();
  if ($('#mapHint')) $('#mapHint').textContent = v.mapType === 'circular' ? 'Scroll to zoom · drag the ring to select · drag elsewhere to move · Shift+scroll to rotate' : 'Scroll to zoom · drag the ruler to select · drag elsewhere to move left or right';
}

// Hover highlight: the object under the mouse (or hovered in a side-panel list) is outlined everywhere it is drawn.
function setMapHL(k) { if (state.mapHL === k) return; state.mapHL = k; applyMapHL(); syncHLOthers(); }
function applyMapHL() {
  const svg = $('#mapSvg'); svg.querySelectorAll('.hl').forEach(e => e.classList.remove('hl')); const k = state.mapHL; svg.classList.toggle('hlon', !!k); if (!k) return;
  const i = k.indexOf('|'), kind = k.slice(0, i), id = k.slice(i + 1); let found = false;
  svg.querySelectorAll('[data-kind],[data-for]').forEach(e => { if ((e.dataset.kind === kind && e.dataset.id === id) || e.dataset.for === k) { e.classList.add('hl'); found = true; } });
  svg.classList.toggle('hlon', found);
}
function syncHLOthers() { // the same object is outlined in the side list and in the sequence view
  const k = state.mapHL; $$('#sidebody .item.hov').forEach(x => x.classList.remove('hov'));
  if (k) { const i = k.indexOf('|'), kind = k.slice(0, i), id = k.slice(i + 1); const tab = { feature: 'features', primer: 'primers', read: 'traces' }[kind];
    if (tab === state.tab) $$('#sidebody [data-item],#sidebody [data-trace]').forEach(x => { if ((x.dataset.item || x.dataset.trace) === id) x.classList.add('hov'); }); }
  if (state._hlSeq !== k) { state._hlSeq = k; requestAnimationFrame(renderSeq); }
}
// Explains an empty-looking map: features switched off, all hidden, none in the file, or no enzymes ticked.
function updateMapNote(doc) {
  const el = $('#mapNote'); const S = state.settings, sh = S.show;
  const real = doc.features.filter(f => f.type !== 'source');
  let note = null;
  if (real.length && !sh.features) note = ['Features are switched off in the Show menu.', 'Show features', () => { state.settings.show.features = true; }];
  else if (real.length && real.every(f => f.visible === false)) note = ['All features are hidden in the Features list.', 'Show all features', () => { real.forEach(f => { f.visible = true; f.userShown = true; }); doc.dirty = true; }];
  else if (!real.length && sh.features && doc._auto && doc._auto.hits && doc._auto.ver === doc._ver && doc._auto.hits.some(h => h.complete)) { const hs = doc._auto.hits.filter(h => h.complete), nm = [...new Set(hs.map(h => h.name))]; note = [`Found ${hs.length} common feature${hs.length > 1 ? 's' : ''}: ${nm.slice(0, 4).join(', ')}${nm.length > 4 ? '…' : ''}`, 'Review and add…', null, doc._auto.hits]; }
  else if (!real.length && sh.features) note = ['This file has no annotated features.', 'Auto-annotate…', null];
  else if (sh.enzymes && S.enzFilter === 'chosen' && !(doc.enzymes || []).length) note = ['Enzymes are set to “Ticked”, but none are ticked.', 'Show unique 6+ cutters', () => { state.settings.enzFilter = 'unique6'; }];
  if (!note || doc._noteOff === note[0]) { el.hidden = true; return; }
  el.hidden = false; $('#mapNoteText').textContent = note[0];
  const b = $('#mapNoteBtn'); b.textContent = note[1];
  b.onclick = () => { if (note[2]) { note[2](); saveSettings(); syncShowMenu(); SV.key = ''; renderAll(); } else autoAnnotateDialog(doc, note[3]); };
  $('#mapNoteX').onclick = () => { doc._noteOff = note[0]; el.hidden = true; };
}

/* ---------------- circular ---------------- */
function circularSVG(doc, W, H, v, opts = {}) {
  const S = state.settings, n = doc.seq.length, it = collectMapItems(doc);
  const fz = S.mapFont; let T = S.featThick * clamp(Math.pow(v.zoom, 0.22), 1, 1.6), GAP = Math.max(3, T * 0.22);
  // the circle is centred in the space right of the show/hide icons, and kept small enough to leave room for labels
  const mini = !!opts.mini, lx = opts.export || mini ? 6 : 68, ox = (lx - 6) / 2;
  const cx = W / 2 + ox + v.panX, cy = H / 2 + v.panY;
  let R0 = Math.min(W * 0.27, H * 0.33) * v.zoom, limited = false;
  const off = S.featPos === 'off'; // features on the backbone line, or beside it (outside)
  const rot = (v.rot || 0) * Math.PI / 180;
  const ang = p => (p / n) * 2 * Math.PI - Math.PI / 2 + rot;
  const pt = (r, a) => [cx + r * Math.cos(a), cy + r * Math.sin(a)];
  const P = (r, a) => { const [x, y] = pt(r, a); return `${x.toFixed(2)},${y.toFixed(2)}`; };
  const out = [];
  out.push(`<rect x="0" y="0" width="${W}" height="${H}" fill="${opts.white ? '#ffffff' : THEME.bg}" data-kind="bg"/>`);
  // the small map: features, coverage and the visible part only, everything scaled to its size
  if (mini) { Object.assign(it, { prim: [], reads: [], orfs: [], enz: [], comments: [] }); R0 = Math.max(12, Math.min(W, H) / 2 - 8 - (it.cov ? 7 : 0)); }
  const minF = mini ? 2 : S.minFeat;
  // visual minimum size for small features (in bp at the backbone radius)
  const minBp = minF / (2 * Math.PI * Math.max(R0, 1)) * n;
  const widened = it.feats.map(f => f.len >= minBp ? f : { start: mod(f.start - (minBp - f.len) / 2, n), len: minBp });
  const featLanes = laneAssign(widened, n); const nLanes = Math.max(1, ...featLanes.map(l => l + 1));
  if (mini) { T = clamp(Math.min(R0 * 0.11, R0 * 0.42 / nLanes), 1.5, 10); GAP = Math.max(0.5, T * 0.2); } // feature thickness follows the size of the small map
  { // leave about 100 px for labels beside the outermost ring (primers, coverage and reads add rings outside the features)
    const nP0 = it.prim.length ? Math.max(...laneAssign(it.prim.map(x => x.site), n)) + 1 : 0, nR0 = it.reads.length ? Math.max(...laneAssign(it.reads.map(x => traceSpan(x.a)), n)) + 1 : 0;
    const extra = (off ? 6 + nLanes * (T + GAP) : T / 2) + (it.cov ? 9 : 0) + (nP0 ? 8 + nP0 * 8 : 4) + (nR0 ? 4 + nR0 * 9 : 0) + 12;
    // beside the circle labels need ~110 px; above and below they sit side by side and need only ~2 lines
    if (mini) { if (off) R0 = Math.max(12, R0 - 6 - nLanes * (T + GAP)); limited = true; } else {
    const top = opts.export ? 14 : 50, fitW = (W - lx - 6) / 2 - extra - clamp(W * 0.14, 64, 110), fitH = (H - top - 22) / 2 - extra - 34;
    const fit = Math.min(fitW, fitH, W * 0.36, H * 0.42);
    R0 = Math.max(fit, Math.min(W, H) * 0.2) * v.zoom; limited = true; }
  }
  // off the line: features run outside the backbone, so the backbone circle is drawn a little smaller (unless already fitted)
  const R = off && !limited ? Math.max(R0 * 0.55, R0 - (6 + nLanes * (T + GAP)) * 0.7) : R0;
  const laneR = L => off ? R + 6 + T / 2 + L * (T + GAP) : R - L * (T + GAP);
  const featOut = off ? laneR(nLanes - 1) + T / 2 : R + T / 2;
  const innerFeat = off ? R - 4 : laneR(nLanes - 1) - T / 2;
  const orfLanes = laneAssign(it.orfs, n); const nOrf = it.orfs.length ? Math.max(...orfLanes) + 1 : 0;
  const heatW = S.heatStrip && !mini ? 8 : 0, heatR = innerFeat - 5; // density of unique cutters: a thin ring inside the features
  const orfR = L => innerFeat - 8 - heatW - L * 6;
  // zoomed in far enough: the bases themselves are written inside the backbone, as in the sequence view
  const perBase = 2 * Math.PI * R / n, showSeq = !mini && !opts.export && perBase >= 7 && n <= 60000;
  const bfz = showSeq ? Math.min(15, perBase * 0.88) : 0, seqBand = showSeq ? bfz * 2.3 + 8 : 0;
  const tickR = (nOrf ? orfR(nOrf - 1) : innerFeat - heatW) - 6 - seqBand;
  const widen = (a0, a1, r) => { const need = minF / Math.max(r, 1); if (a1 - a0 >= need) return [a0, a1]; const m = (a0 + a1) / 2; return [m - need / 2, m + need / 2]; };
  // primer lanes (outside the backbone)
  const pLanes = laneAssign(it.prim.map(x => x.site), n);
  const nP = it.prim.length ? Math.max(...pLanes) + 1 : 0;
  const covW = it.cov ? (mini ? 6 : 9) : 0, covR = featOut + (mini ? 3.5 : 5.5); // coverage ring just outside the features
  const primR = L => featOut + covW + 8 + L * 8;
  const rLanes = laneAssign(it.reads.map(x => traceSpan(x.a)), n); const nR = it.reads.length ? Math.max(...rLanes) + 1 : 0;
  const primOut = featOut + covW + (nP ? 8 + nP * 8 : 4);
  const readR = L => primOut + 7 + L * 9;
  const outerR = primOut + (nR ? 4 + nR * 9 : 0);
  const RL = outerR + 22;
  const whole = cx - RL > -W * 0.02 && cx + RL < W * 1.02 && cy - RL > -H * 0.02 && cy + RL < H * 1.02;
  const visibleArc = (a0, a1, r) => { // angular part of an arc that lies inside the view
    let lo = null, hi = null; const N = 96;
    for (let k = 0; k <= N; k++) { const a = a0 + (a1 - a0) * k / N, x = cx + r * Math.cos(a), y = cy + r * Math.sin(a); if (x > 12 && x < W - 12 && y > 12 && y < H - 12) { if (lo === null) lo = a; hi = a; } }
    return lo === null ? null : [lo, hi];
  };
  // selection
  const sel = doc._sel;
  if (sel && sel.len > 0) {
    const a0 = ang(sel.start), a1 = ang(sel.start + sel.len); const big = sel.len / n > 0.5 ? 1 : 0; const r1 = Math.max(4, tickR - 18), r2 = outerR + 4;
    if (sel.len >= n) out.push(`<circle cx="${cx}" cy="${cy}" r="${(r1 + r2) / 2}" fill="none" stroke="${THEME.sel}" stroke-width="${r2 - r1}"/>`);
    else out.push(`<path d="M${P(r1, a0)} L${P(r2, a0)} A${r2},${r2} 0 ${big} 1 ${P(r2, a1)} L${P(r1, a1)} A${r1},${r1} 0 ${big} 0 ${P(r1, a0)} Z" fill="${THEME.sel}" stroke="${THEME.selLine}" stroke-width="1.3" stroke-opacity=".9"/>`);
  }
  // search hits
  const hitR = featOut + 3;
  (doc._hits || []).slice(0, 300).forEach(h => { const [a0, a1] = widen(ang(h.start), ang(h.start + h.len), hitR); out.push(`<path d="M${P(hitR, a0)} A${hitR},${hitR} 0 0 1 ${P(hitR, a1)}" stroke="${THEME.hit.replace(/[\d.]+\)$/, '0.95)')}" stroke-width="6" fill="none"/>`); });
  // backbone
  out.push(`<circle cx="${cx}" cy="${cy}" r="${R}" fill="none" stroke="${THEME.ink2}" stroke-width="1.6" data-kind="ring"/>`);
  out.push(`<circle cx="${cx}" cy="${cy}" r="${R - 3.2}" fill="none" stroke="${THEME.line2}" stroke-width="1" data-kind="ring"/>`);
  for (const c of doc.colorRanges) { const a0 = ang(c.start), a1 = ang(c.start + c.len); const big = c.len / n > 0.5 ? 1 : 0; out.push(`<path d="M${P(R - 1.6, a0)} A${R - 1.6},${R - 1.6} 0 ${big} 1 ${P(R - 1.6, a1)}" stroke="${c.color}" stroke-width="3.2" fill="none" opacity=".85"/>`); }
  const leaderSlot = out.length; out.push(''); // label leader lines go here, under features, primers and reads
  // coverage ring: green both strands, amber one strand, red low quality only, thin grey not covered
  if (it.cov) it.cov.segs.forEach((g, i) => {
    const col = covColor(g.cls), w = g.cls === COV.NONE ? 1.4 : mini ? 3 : 4.5, attrs = `data-kind="coverage" data-id="${i}" style="cursor:pointer"`;
    if (g.len >= n) out.push(`<circle cx="${cx}" cy="${cy}" r="${covR}" fill="none" stroke="${col}" stroke-width="${w}" ${attrs}/>`);
    else { const a0 = ang(g.start), a1 = ang(g.start + g.len); out.push(`<path d="M${P(covR, a0)} A${covR},${covR} 0 ${g.len / n > 0.5 ? 1 : 0} 1 ${P(covR, a1)}" fill="none" stroke="${col}" stroke-width="${w}" ${attrs}/>`); }
  });
  // ticks
  const tfz = Math.max(8.5, fz * 0.9);
  const step = niceStep(n / clamp(2 * Math.PI * tickR / (tfz * 7.5), 4, 4000));
  for (let p = 0; p < n - step * 0.4 || p === 0; p += step) {
    const a = ang(p); const [x1, y1] = pt(tickR, a), [x2, y2] = pt(tickR - 5, a);
    if ((x1 < -20 || x1 > W + 20 || y1 < -20 || y1 > H + 20)) continue;
    out.push(`<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="${THEME.faint}" stroke-width="1"/>`);
    if (tickR < 50) continue; // a very small map (a short pane): tick marks only, numbers would pile up in the centre
    const lbl = p === 0 ? '1' : fmtK(p); const rt = tickR - 10 - Math.abs(Math.cos(a)) * textW(lbl, tfz) / 2 - Math.abs(Math.sin(a)) * tfz * 0.62;
    const [tx, ty] = pt(rt, a);
    out.push(`<text x="${tx.toFixed(1)}" y="${ty.toFixed(1)}" font-size="${tfz}" fill="${THEME.muted}" text-anchor="middle" dominant-baseline="central">${lbl}</text>`);
  }
  // GC content: deviation from the average, outward = GC-rich, inward = AT-rich
  const gcOn = S.gcRing && !mini && tickR >= 105; let gcIn0 = 0;
  if (gcOn) {
    const NB = clamp(Math.round(2 * Math.PI * tickR / 3), 90, 360), w = gcWin(n), mean = gcIn(doc, 0, n), rb = tickR - 46, A = 11; let up = '', dn = '', mx = 0.04;
    const vals = []; for (let i = 0; i < NB; i++) { const p = (i + 0.5) * n / NB; const g = gcIn(doc, p - w / 2, p + w / 2) - mean; vals.push(g); mx = Math.max(mx, Math.abs(g)); }
    vals.forEach((g, i) => { const a0 = ang(i * n / NB), a1 = ang((i + 1) * n / NB), r2 = rb + g / mx * A; const d = `M${P(rb, a0)} L${P(r2, a0)} A${r2},${r2} 0 0 1 ${P(r2, a1)} L${P(rb, a1)} Z`; if (g >= 0) up += d; else dn += d; });
    out.push(`<circle cx="${cx}" cy="${cy}" r="${rb}" fill="none" stroke="${THEME.line2}" stroke-width="0.8" pointer-events="none"/>`);
    out.push(`<path d="${up}" fill="${S.cbSafe ? '#0072b2' : '#4f9a6a'}" fill-opacity=".75" data-kind="gc" data-id="gc"/><path d="${dn}" fill="${S.cbSafe ? '#e69f00' : '#c98a3a'}" fill-opacity=".7" data-kind="gc" data-id="gc"/>`);
    out.push(`<text x="${cx.toFixed(1)}" y="${(cy - rb + A + 8).toFixed(1)}" text-anchor="middle" font-size="${(fz * 0.78).toFixed(1)}" fill="${THEME.muted}" pointer-events="none">GC ${(mean * 100).toFixed(1)}%</text>`);
    gcIn0 = rb - A - 4;
  }
  if (heatW) { // unique-cutter density ring
    const NB = clamp(Math.round(2 * Math.PI * heatR / 3), 90, 360), dens = cutDensity(doc, 0, n, NB); const mx = Math.max(0.6, ...dens); const col = heatCol();
    out.push(`<circle cx="${cx}" cy="${cy}" r="${heatR}" fill="none" stroke="${THEME.line}" stroke-width="5" data-kind="heat" data-id="heat"/>`);
    let dd = ''; dens.forEach((v, i) => { const o = Math.min(1, v / mx); if (o < 0.04) return; const a0 = ang(i * n / NB), a1 = ang((i + 1) * n / NB); out.push(`<path d="M${P(heatR, a0)} A${heatR},${heatR} 0 0 1 ${P(heatR, a1)}" stroke="${col}" stroke-opacity="${(0.12 + 0.88 * o).toFixed(2)}" stroke-width="5" fill="none" data-kind="heat" data-id="heat"/>`); });
  }
  if (showSeq) { // both strands, each letter turned to stand upright on the circle
    const topR = innerFeat - heatW - 8 - bfz * 0.55, cmpR = topR - bfz * 1.12, mono = esc(THEME.mono);
    let drawn = 0, tops = '', cmps = '';
    for (let p = 0; p < n && drawn < 4000; p++) {
      const a = ang(p + 0.5), [x, y] = pt(topR, a);
      if (x < -16 || x > W + 16 || y < -16 || y > H + 16) continue;
      const [x2, y2] = pt(cmpR, a), deg = (a * 180 / Math.PI + 90).toFixed(1), ch = doc.seq[p];
      const cr = doc.colorRanges.length ? doc.colorRanges.find(c => inRange(p, c, n)) : null;
      tops += `<text x="${x.toFixed(1)}" y="${y.toFixed(1)}" transform="rotate(${deg} ${x.toFixed(1)} ${y.toFixed(1)})" fill="${cr ? cr.color : THEME.ink}">${ch}</text>`;
      cmps += `<text x="${x2.toFixed(1)}" y="${y2.toFixed(1)}" transform="rotate(${deg} ${x2.toFixed(1)} ${y2.toFixed(1)})" fill="${cr ? cr.color : THEME.faint}">${COMP[ch] || 'N'}</text>`;
      drawn++;
    }
    if (drawn) out.push(`<g font-size="${bfz.toFixed(1)}" font-family="${esc(THEME.mono)}" text-anchor="middle" dominant-baseline="central" pointer-events="none">${tops}${cmps}</g>`);
  }
  // ORFs
  it.orfs.forEach((o, i) => { out.push(arcArrow(cx, cy, orfR(orfLanes[i]), 3, ang(o.start), ang(o.start + o.len), o.strand, n, o.len, THEME.orf, THEME.orf, 0.6, `data-kind="orf" data-i="${i}"`, 0.85)); });
  // features
  const labels = [];
  it.feats.forEach((f, i) => {
    const r = laneR(featLanes[i]); let [a0, a1] = [ang(f.start), ang(f.start + f.len)]; [a0, a1] = widen(a0, a1, r);
    const fc = featColor(f), st = featStroke(fc), Tf = T * thickF(f), ap = Math.min(T * 0.8, 12);
    out.push(arcArrow(cx, cy, r, Tf, a0, a1, f.strand, n, f.len, fc, st.c, st.w, `data-kind="feature" data-id="${f.id}"`, 1, ap));
    if (shaded() && f.len < n && Tf >= 6) out.push(arcShine(cx, cy, r, Tf, a0, a1, f.strand, ap));
    let la0 = a0, la1 = a1;
    if (!whole) { const va = visibleArc(a0, a1, r); if (!va) return; [la0, la1] = va; }
    if (S.labelStyle === 'off') return;
    if (mini) return;
    const isz = Math.min(fz, Tf - 3), arrowRoom = f.strand ? ap : 0;
    const inTxt = f.len < n ? insideLabel(f.name, r * (la1 - la0) - arrowRoom - 4, isz) : null;
    if (inTxt) {
      const mid = (la0 + la1) / 2; const bottom = Math.sin(mid) > 0.05; const pid = 'tp' + f.id + (opts.export ? 'x' : '');
      const big = la1 - la0 > Math.PI ? 1 : 0;
      const pa = bottom ? `M${P(r, la1)} A${r},${r} 0 ${big} 0 ${P(r, la0)}` : `M${P(r, la0)} A${r},${r} 0 ${big} 1 ${P(r, la1)}`;
      out.push(`<path id="${pid}" d="${pa}" fill="none" stroke="none"/>`);
      out.push(`<text font-size="${isz}" font-weight="600" fill="${textOn(fc)}" dominant-baseline="central" pointer-events="none"><textPath href="#${pid}" startOffset="50%" text-anchor="middle">${xmlEsc(inTxt)}</textPath></text>`);
    } else if (S.labelStyle !== 'inside') labels.push({ a: (la0 + la1) / 2, text: f.name, color: THEME.ink, r0: r + Tf / 2, kind: 'feature', id: f.id, pri: 0, weight: 600, size: fz });
  });
  // primers
  it.prim.forEach(({ p, site }, i) => {
    const r = primR(pLanes[i]); let [a0, a1] = widen(ang(site.start), ang(site.start + site.len), r); const col = p.color || THEME.primer;
    out.push(arcArrow(cx, cy, r, 4.5, a0, a1, site.strand, n, site.len, col, col, 0.5, `data-kind="primer" data-id="${p.id}" data-site="${site.start}:${site.strand}"`, 1, 7));
    labels.push({ a: (a0 + a1) / 2, text: p.name, color: col, r0: r + 3, kind: 'primer', id: p.id, pri: 2, size: fz * 0.95 });
  });
  // sequencing reads: thin arrows outside the primers, red ticks where the read differs from the sequence
  it.reads.forEach(({ t, a: al }, i) => {
    const r = readR(rLanes[i]); const [a0, a1] = widen(ang(al.start), ang(al.start + al.len), r);
    out.push(arcArrow(cx, cy, r, 4.5, a0, a1, al.strand, n, al.len, THEME.read, THEME.read, 0.5, `data-kind="read" data-id="${t.id}"`, 0.92, 7));
    al.diffs.filter(d => d.sure).slice(0, 400).forEach(d => { const aa = ang(d.pos + 0.5); const [x1, y1] = pt(r - 6, aa), [x2, y2] = pt(r + 6, aa); out.push(`<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="${diffRed()}" stroke-width="1.8" pointer-events="none"/>`); });
    if (S.readLabels === 'all') labels.push({ a: (a0 + a1) / 2, text: t.name + (al.sure ? ` (${al.sure} diff.)` : ''), color: THEME.read, r0: r + 3, kind: 'read', id: t.id, pri: 0.5, size: fz * 0.95 });
  });
  // enzymes: with very many sites (the "All" filter on a large sequence) only the 300 rarest cutters are offered a label;
  // every site keeps its tick, and hovering it names the enzyme
  const enzLab = it.enz.length > 300 ? new Set(it.enz.slice().sort((x, y) => x.k - y.k || x.cut - y.cut).slice(0, 300)) : null;
  it.enz.forEach(s => {
    const a = ang(s.cut); const [x1, y1] = pt(R - 6, a), [x2, y2] = pt(R + 6, a);
    out.push(`<line data-for="enzyme|${s.enz}:${s.pos}" x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="${THEME.enz}" stroke-width="1.3"/>`);
    if (!enzLab || enzLab.has(s)) labels.push({ a, text: enzLabel(s), color: THEME.enz, r0: R + 6, kind: 'enzyme', id: s.enz + ':' + s.pos, pri: 1, k: s.k, size: fz * 0.95, weight: s.bold ? 650 : 400 });
  });
  it.comments.forEach(c => { const a = ang(c.pos + 0.5); const [x, y] = pt(R, a); out.push(`<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="4" fill="${THEME.comment}" stroke="${THEME.bg}" stroke-width="1.2" data-kind="comment" data-id="${c.id}" style="cursor:pointer"/>`); labels.push({ a, text: '✎ ' + c.text.slice(0, 28), color: THEME.comment, r0: R + 4, kind: 'comment', id: c.id, pri: 1, size: fz * 0.95 }); });
  // labels: whole map visible → stacked columns; zoomed in → labels placed beside their features
  const top = opts.export ? 14 : 50; // keep clear of the map's corner buttons
  const lg = { cx, cy, Rin: outerR + 8, W, H, minX: lx, minY: top, whole };
  const lab = mini ? { lines: '', texts: '' } : whole && S.labLayout !== 'around' ? placeLabelsColumns(labels, lg) : placeLabelsFan(labels, lg);
  out[leaderSlot] = lab.lines; out.push(lab.texts);
  // hover marker + position badge
  if (state.hoverPos != null && state.hoverSrc === 'map') {
    const a = ang(state.hoverPos); const [x1, y1] = pt(Math.max(4, tickR - 2), a), [x2, y2] = pt(outerR + 6, a);
    out.push(`<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="${THEME.accent}" stroke-width="1.2" stroke-dasharray="3 3" pointer-events="none"/>`);
    const [bx, by] = pt(outerR + 14, a); out.push(posBadge(bx, by, fmt(state.hoverPos + 1), Math.abs(Math.cos(a)) < 0.25 ? 'middle' : Math.cos(a) > 0 ? 'start' : 'end'));
  }
  if (sel && sel.len === 0) { const a = ang(sel.start); const [x1, y1] = pt(Math.max(4, tickR - 2), a), [x2, y2] = pt(outerR + 6, a); out.push(`<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="${THEME.accent}" stroke-width="1.8" pointer-events="none"/>`); }
  // centre title
  const fs = clamp(R / 12, 11, 20) * (fz / 10.5) ** 0.5; const maxW = Math.max(60, ((gcOn ? gcIn0 : tickR - 26)) * 1.75);
  const words = doc.name.split(/(?<=[_\s-])/); const lines = []; let cur = '';
  for (const w of words) { if (cur && textW(cur + w, fs, 650) > maxW) { lines.push(cur); cur = w; } else cur += w; }
  if (cur) lines.push(cur);
  const shown = tickR >= 45 && !mini ? lines.slice(0, 3) : []; if (lines.length > 3 && shown.length) shown[2] = shown[2].replace(/.$/, '…'); // no room inside a small map: length only
  const lh = fs * 1.18; const y0 = cy - (shown.length * lh) / 2 + lh * 0.5 - fs * 0.35;
  shown.forEach((ln, i) => out.push(`<text x="${cx.toFixed(1)}" y="${(y0 + i * lh).toFixed(1)}" text-anchor="middle" dominant-baseline="central" font-size="${fs.toFixed(1)}" font-weight="650" fill="${THEME.ink}">${xmlEsc(ln)}</text>`));
  if (tickR >= 26) out.push(`<text x="${cx.toFixed(1)}" y="${(y0 + shown.length * lh + 2).toFixed(1)}" text-anchor="middle" dominant-baseline="central" font-size="${(fs * 0.72).toFixed(1)}" fill="${THEME.muted}">${fmt(n)} bp</text>`);
  // "one label for all reads": a summary line in the centre of the map
  if (S.readLabels === 'summary' && (it.cov || it.reads.length)) {
    const sum = traceSummary(doc), pctC = Math.round(100 * (sum.cnt[COV.ONE] + sum.cnt[COV.BOTH]) / n);
    out.push(`<text x="${cx.toFixed(1)}" y="${(y0 + shown.length * lh + 2 + fs * 0.95).toFixed(1)}" text-anchor="middle" dominant-baseline="central" font-size="${(fs * 0.66).toFixed(1)}" font-weight="600" fill="${THEME.read}" data-kind="coverage" data-id="sum" style="cursor:pointer">${sum.reads.length} read${sum.reads.length > 1 ? 's' : ''} · ${pctC}% covered${sum.sure ? ` · ${sum.sure} diff.` : ''}</text>`);
  }
  if (mini) { const vr = seqVisibleRange(doc); if (vr && vr.len < n) { const a0 = ang(vr.start), a1 = ang(vr.start + vr.len), r1 = Math.max(3, tickR - 4), r2 = outerR + 5, big = vr.len / n > 0.5 ? 1 : 0; out.push(`<path d="M${P(r1, a0)} L${P(r2, a0)} A${r2},${r2} 0 ${big} 1 ${P(r2, a1)} L${P(r1, a1)} A${r1},${r1} 0 ${big} 0 ${P(r1, a0)} Z" fill="${THEME.accent}" fill-opacity=".14" stroke="${THEME.accent}" stroke-width="1.4" pointer-events="none"/>`); } }
  MAPGEO = { type: 'circular', ox, cx, cy, R, rot, n, ringIn: Math.max(0, tickR - 20), ringOut: outerR + 10, mini };
  return out.join('');
}
function fmtK(p) { return p >= 1e6 ? (p / 1e6).toFixed(p % 1e6 ? 1 : 0) + ' M' : p >= 1e4 ? (p / 1e3).toFixed(p % 1e3 ? 1 : 0) + ' k' : fmt(p); }
function arcArrow(cx, cy, r, T, a0, a1, strand, n, len, fill, stroke, sw, attrs, op = 1, arrowPx = 10) {
  const pt = (rr, a) => `${(cx + rr * Math.cos(a)).toFixed(2)},${(cy + rr * Math.sin(a)).toFixed(2)}`;
  const ro = r + T / 2, ri = r - T / 2;
  if (len >= n) return `<circle cx="${cx}" cy="${cy}" r="${r}" fill="none" stroke="${fill}" stroke-width="${T}" ${attrs} opacity="${op}"/>`;
  const span = a1 - a0; let aw = Math.min(arrowPx / r, span * 0.5); if (!strand) aw = 0;
  let b0 = a0, b1 = a1;
  if (strand === 1) b1 = a1 - aw; else if (strand === -1) b0 = a0 + aw;
  const big = (b1 - b0) > Math.PI ? 1 : 0;
  let d = `M${pt(ro, b0)} A${ro},${ro} 0 ${big} 1 ${pt(ro, b1)}`;
  if (strand === 1) d += ` L${pt(r, a1)}`;
  d += ` L${pt(ri, b1)} A${ri},${ri} 0 ${big} 0 ${pt(ri, b0)}`;
  if (strand === -1) d += ` L${pt(r, a0)}`;
  d += ' Z';
  return `<path d="${d}" fill="${fill}" stroke="${stroke}" stroke-width="${sw}" stroke-linejoin="round" opacity="${op}" ${attrs} style="cursor:pointer"/>`;
}
// a light band along the outer part of an arrow's body: gives features a gently rounded, shaded look
function arcShine(cx, cy, r, T, a0, a1, strand, arrowPx) {
  const span = a1 - a0; let aw = strand ? Math.min(arrowPx / r, span * 0.5) : 0; let b0 = a0, b1 = a1; if (strand === 1) b1 -= aw; else if (strand === -1) b0 += aw;
  const m = 1.6 / r; b0 += m; b1 -= m; if (b1 <= b0) return '';
  const pt = (rr, a) => `${(cx + rr * Math.cos(a)).toFixed(2)},${(cy + rr * Math.sin(a)).toFixed(2)}`, big = b1 - b0 > Math.PI ? 1 : 0, rs = r + T * 0.24, rd = r - T * 0.3;
  return `<path d="M${pt(rs, b0)} A${rs},${rs} 0 ${big} 1 ${pt(rs, b1)}" fill="none" stroke="#ffffff" stroke-opacity=".24" stroke-width="${(T * 0.26).toFixed(2)}" pointer-events="none"/><path d="M${pt(rd, b0)} A${rd},${rd} 0 ${big} 1 ${pt(rd, b1)}" fill="none" stroke="#000000" stroke-opacity=".07" stroke-width="${(T * 0.22).toFixed(2)}" pointer-events="none"/>`;
}
/* SnapGene-style label columns: labels are stacked in two columns that follow the map (right half, left half), in the
   order of their sites, so leader lines never cross. Each label may only move up or down as far as its straight leader
   stays outside the map; crowded groups spread toward free space. When a group cannot fit, primers and the enzymes that
   cut most often are left out first (hovering still names them); feature labels are always kept. */
function placeLabelsColumns(labels, g) {
  const key = 'C' + [g.cx, g.cy, g.Rin, g.W, g.H, g.minX, g.minY].map(v => Math.round(v * 10)).join(',') + '|' + labels.map(l => l.kind + l.id + ':' + l.a.toFixed(4) + ':' + l.r0.toFixed(1) + ':' + l.text + ':' + l.size + l.color + (l.weight || '') + l.pri).join('|');
  if (_labCache && _labCache.key === key) return _labCache.res;
  const { cx, cy, Rin } = g, Rl = Rin + 14, Re = Rin - 2, minY = g.minY, maxY = g.H - 22, lines = [], texts = [], rest = [], boxes = [], segs = [];
  // x of a label: on the curve around the map, and never inside its own leader's start (labels above or below the map step
  // outward in site order, so a leader never runs through another label's text)
  const colX = (side, y, tw, E, edge) => { const dy = y - cy; let x = cx + side * Math.max(Math.sqrt(Math.max(0, Rl * Rl - dy * dy)), 10); if (side === 1) x = Math.max(x, E[0] + 8); else x = Math.min(x, E[0] - 8); if (edge) { if (side === 1 && x + tw > g.W - 4) x = Math.max(cx + 10, g.W - 4 - tw); if (side === -1 && x - tw < g.minX) x = Math.min(cx - 10, g.minX + tw); } return x; };
  const fits = (side, x, tw) => side === 1 ? x + tw <= g.W - 4 : x - tw >= g.minX;
  const clear = (E, T) => { // does the straight leader E→T stay outside the map (radius Re − 1.5)?
    const dx = T[0] - E[0], dy = T[1] - E[1], L2 = dx * dx + dy * dy || 1, t = clamp(((cx - E[0]) * dx + (cy - E[1]) * dy) / L2, 0, 1);
    return Math.hypot(E[0] + t * dx - cx, E[1] + t * dy - cy) >= Re - 1.5;
  };
  for (const side of [1, -1]) {
    const fitItem = (l, text) => { // the label as a column item, or null when it fits nowhere beside the map
      const lh = l.size * 1.3, tw = textW(text, l.size, l.weight || 400), y0 = cy + Rl * Math.sin(l.a), E = [cx + Re * Math.cos(l.a), cy + Re * Math.sin(l.a)];
      const ok = y => { const x = colX(side, y, tw, E); return fits(side, x, tw) && clear(E, [x - side * 2, y]); };
      let lb = clamp(y0, minY + lh / 2, maxY - lh / 2); // the nearest height where the label fits beside the map with a clear leader
      if (!ok(lb)) { let f = null; for (let d = 3; d < maxY - minY && f == null; d += 3) { if (lb - d >= minY + lh / 2 && ok(lb - d)) f = lb - d; else if (lb + d <= maxY - lh / 2 && ok(lb + d)) f = lb + d; } if (f == null) return null; lb = f; }
      let ub = lb; // how far the label may move up (lb) and down (ub)
      while (ub + 3 <= maxY - lh / 2 && ok(ub + 3)) ub += 3; while (lb - 3 >= minY + lh / 2 && ok(lb - 3)) lb -= 3;
      return { l: text === l.text ? l : { ...l, text }, lh, tw, y0, lb, ub, E };
    };
    let items = labels.filter(l => (Math.cos(l.a) >= 0 ? 1 : -1) === side).map(l => {
      let it = fitItem(l, l.text);
      for (let k = l.text.length - 2; !it && !l.pri && k >= 5; k -= 2) it = fitItem(l, l.text.slice(0, k).replace(/[\s_-]+$/, '') + '…'); // a long feature name is shortened rather than moved away
      if (!it && !l.pri) rest.push(l); return it;
    }).filter(Boolean).sort((x, y) => x.y0 - y.y0 || x.l.pri - y.l.pri);
    const dropOrder = (x, y) => (y.l.pri - x.l.pri) || ((y.l.k || 0) - (x.l.k || 0)) || (y.y0 - x.y0);
    for (let guard = 0; guard < 400; guard++) { // merge overlapping groups; a group that cannot be placed loses its least important label
      const cl = []; let bad = null;
      const place = c => { let off = 0, lo = -Infinity, hi = Infinity, sum = 0; c.its.forEach((it, j) => { if (j) off += (c.its[j - 1].lh + it.lh) / 2; it.off = off; lo = Math.max(lo, it.lb - off); hi = Math.min(hi, it.ub - off); sum += it.y0 - off; }); c.h = off; c.lo = lo; c.hi = hi; c.top = clamp(sum / c.its.length, lo, hi); return lo <= hi + 0.01; };
      for (const it of items) { let c = { its: [it] }; if (!place(c)) { bad = c; break; }
        while (cl.length) { const p = cl[cl.length - 1], pl = p.its[p.its.length - 1]; if (p.top + p.h + pl.lh / 2 <= c.top - c.its[0].lh / 2 + 0.01) break; cl.pop(); c = { its: p.its.concat(c.its) }; if (!place(c)) { bad = c; break; } }
        if (bad) break; cl.push(c); }
      if (!bad) { cl.forEach(c => c.its.forEach(it => it.y = c.top + it.off)); break; }
      const victim = bad.its.filter(it => it.l.pri > 0).sort(dropOrder)[0];
      if (victim) items = items.filter(it => it !== victim);
      else { const f = bad.its.slice().sort((x, y) => (x.ub - x.lb) - (y.ub - y.lb))[0]; rest.push(f.l); items = items.filter(it => it !== f); } // a feature label that does not fit: placed around the map instead
    }
    for (const it of items) {
      if (it.y == null) continue; const l = it.l, x = colX(side, it.y, it.tw, it.E, true);
      const A = [cx + l.r0 * Math.cos(l.a), cy + l.r0 * Math.sin(l.a)];
      lines.push(`<polyline data-for="${l.kind}|${esc(l.id)}" points="${A[0].toFixed(1)},${A[1].toFixed(1)} ${it.E[0].toFixed(1)},${it.E[1].toFixed(1)} ${(x - side * 2).toFixed(1)},${it.y.toFixed(1)}" fill="none" stroke="${l.color}" stroke-opacity=".5" stroke-width="0.85"/>`);
      texts.push(labelSVG(l, x, it.y, side === 1 ? 'start' : 'end'));
      boxes.push(side === 1 ? [x - 1, it.y - it.lh / 2, x + it.tw + 2, it.y + it.lh / 2] : [x - it.tw - 2, it.y - it.lh / 2, x + 1, it.y + it.lh / 2]); segs.push([it.E[0], it.E[1], x - side * 2, it.y]);
    }
  }
  if (rest.length) { const f = placeLabelsFan(rest, { ...g, boxes, segs }); lines.push(f.lines); texts.push(f.texts); }
  const res = { lines: lines.join(''), texts: texts.join('') }; _labCache = { key, res }; return res;
}
function labelSVG(l, x, y, anchor) {
  return `<text x="${x.toFixed(1)}" y="${y.toFixed(1)}" font-size="${l.size}" font-weight="${l.weight || 400}" fill="${l.color}" text-anchor="${anchor}" dominant-baseline="central" data-kind="${l.kind}" data-id="${esc(l.id)}" style="cursor:pointer">${xmlEsc(l.text)}</text>`;
}
/* Labels around a circular map. Each label is tried at positions close to its feature: first a little further
   along the circle, then further out. A position is taken only if the label does not overlap another label or
   the map, and its leader line stays outside the map without crossing another leader or label. Leader lines are
   drawn underneath features, primers and reads, so they never cover them or their labels. */
const LAB_CANDS = (() => { const c = []; for (let k = 0; k <= 12; k++) for (let j = -30; j <= 30; j++) c.push([j, k, Math.abs(j) + k * 1.35]); return c.sort((x, y) => x[2] - y[2]); })();
const LAB_CANDS_NEAR = LAB_CANDS.filter(([j, k]) => Math.abs(j) <= 20 && k <= 8); // enzymes, primers and reads: a label far from its site helps little
let _labCache = null;
function placeLabelsFan(labels, g) {
  const key = [g.cx, g.cy, g.Rin, g.W, g.H, g.minX, g.minY].map(v => Math.round(v * 10)).join(',') + (g.boxes ? 'b' + g.boxes.map(b => b.map(Math.round).join(',')).join(';') : '') + '|' + labels.map(l => l.kind + l.id + ':' + l.a.toFixed(4) + ':' + l.r0.toFixed(1) + ':' + l.text + ':' + l.size + l.color + (l.weight || '') + (l.pri)).join('|');
  if (_labCache && _labCache.key === key) return _labCache.res;
  const { cx, cy, Rin } = g, Re = Rin - 4, minX = g.minX, maxX = g.W - 4, minY = g.minY, maxY = g.H - 22;
  const boxes = g.boxes ? g.boxes.slice() : [], segs = g.segs ? g.segs.slice() : [], rads = [], lines = [], texts = []; // rads: the short radial leg of each leader (site → elbow); boxes/segs: labels already placed (columns)
  const cross = (a, b) => { // do segments a and b cross?
    const d = (p, q, r) => (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]);
    const p1 = [a[0], a[1]], p2 = [a[2], a[3]], q1 = [b[0], b[1]], q2 = [b[2], b[3]];
    return d(p1, p2, q1) * d(p1, p2, q2) < 0 && d(q1, q2, p1) * d(q1, q2, p2) < 0;
  };
  const segBox = (sg, bx) => { // does a segment touch a box (shrunk by 1 px)?
    const b = [bx[0] + 1, bx[1] + 1, bx[2] - 1, bx[3] - 1]; const inB = (x, y) => x > b[0] && x < b[2] && y > b[1] && y < b[3];
    if (inB(sg[0], sg[1]) || inB(sg[2], sg[3])) return true;
    return [[b[0], b[1], b[2], b[1]], [b[2], b[1], b[2], b[3]], [b[2], b[3], b[0], b[3]], [b[0], b[3], b[0], b[1]]].some(e => cross(sg, e));
  };
  const segDist = sg => { const [x1, y1, x2, y2] = sg, dx = x2 - x1, dy = y2 - y1, L2 = dx * dx + dy * dy || 1; const t = clamp(((cx - x1) * dx + (cy - y1) * dy) / L2, 0, 1); return Math.hypot(x1 + t * dx - cx, y1 + t * dy - cy); };
  const boxDist = b => Math.hypot(Math.max(b[0] - cx, 0, cx - b[2]), Math.max(b[1] - cy, 0, cy - b[3]));
  const over = (a, b) => a[0] < b[2] + 2 && b[0] < a[2] + 2 && a[1] < b[3] + 1 && b[1] < a[3] + 1;
  const vis = labels.filter(l => { const x = cx + l.r0 * Math.cos(l.a), y = cy + l.r0 * Math.sin(l.a); return x > -8 && x < g.W + 8 && y > -8 && y < g.H + 8; });
  const norm = a => mod(a + Math.PI / 2, 2 * Math.PI); // 0 at the top, clockwise
  vis.sort((p, q) => p.pri - q.pri || norm(p.a) - norm(q.a));
  for (const l of vis) {
    const lh = l.size * 1.28, tw = textW(l.text, l.size, l.weight || 400);
    const E = [cx + Re * Math.cos(l.a), cy + Re * Math.sin(l.a)];
    const A = [cx + l.r0 * Math.cos(l.a), cy + l.r0 * Math.sin(l.a)], rad = [A[0], A[1], E[0], E[1]];
    const radCut = segs.some(o => cross(o, rad)); // another leader already runs across this one's elbow
    let placed = null;
    for (const strict of l.pri === 0 ? [2, 1, 0] : [2]) { // features never disappear: relax the rules if needed
      for (const [j, k] of (l.pri === 0 ? LAB_CANDS : LAB_CANDS_NEAR)) {
        const Rl = Rin + 4 + k * lh * 1.15, th = l.a + j * (lh * 1.05 / Rl), c = Math.cos(th), sn = Math.sin(th);
        let px = cx + Rl * c, py = cy + Rl * sn, anchor, box, ex, ey;
        if (Math.abs(c) < 0.3) { anchor = 'middle'; py += sn > 0 ? lh * 0.5 : -lh * 0.5; box = [px - tw / 2 - 2, py - lh / 2, px + tw / 2 + 2, py + lh / 2]; ex = px; ey = sn > 0 ? box[1] : box[3]; }
        else if (c > 0) { anchor = 'start'; box = [px - 1, py - lh / 2, px + tw + 2, py + lh / 2]; ex = px - 2; ey = py; }
        else { anchor = 'end'; box = [px - tw - 2, py - lh / 2, px + 1, py + lh / 2]; ex = px + 2; ey = py; }
        if (box[0] < minX || box[2] > maxX || box[1] < minY || box[3] > maxY) continue;
        if (boxDist(box) < Rin - 2) continue;                       // label would sit on the map
        if (boxes.some(b => over(b, box))) continue;               // overlaps another label
        const sg = [E[0], E[1], ex, ey];
        if (strict >= 1 && segDist(sg) < Re - 1.5) continue;       // leader would cut across the map
        if (strict >= 2 && (radCut || segs.some(o => cross(o, sg)) || rads.some(o => cross(o, sg)) || boxes.some(b => segBox(sg, b)) || segs.some(o => segBox(o, box)))) continue; // crossings
        placed = { box, px, py, anchor, sg }; break;
      }
      if (placed) break;
    }
    if (!placed) continue; // crowded: this enzyme or primer label is left out (hover still names it)
    boxes.push(placed.box); segs.push(placed.sg); rads.push(rad);
    lines.push(`<polyline data-for="${l.kind}|${esc(l.id)}" points="${A[0].toFixed(1)},${A[1].toFixed(1)} ${placed.sg[0].toFixed(1)},${placed.sg[1].toFixed(1)} ${placed.sg[2].toFixed(1)},${placed.sg[3].toFixed(1)}" fill="none" stroke="${l.color}" stroke-opacity=".5" stroke-width="0.85"/>`);
    texts.push(labelSVG(l, placed.px, placed.py, placed.anchor));
  }
  const res = { lines: lines.join(''), texts: texts.join('') }; _labCache = { key, res }; return res;
}

/* ---------------- linear ---------------- */
function linearSVG(doc, W, H, v, opts = {}) {
  const S = state.settings, n = doc.seq.length, it = collectMapItems(doc);
  if (opts.mini) Object.assign(it, { enz: [], comments: [], prim: [], orfs: [] }); // the small map in Focus view: features and reads only
  const fz = S.mapFont, efz = fz * 0.95, FT = opts.mini ? clamp(H * 0.055, 4, 12) : S.featThick, FG = opts.mini ? 3 : Math.round(fz * 1.7 + 6);
  const [v0, v1] = opts.full ? [0, n] : v.lin; const span = v1 - v0;
  const mini = !!opts.mini, left = mini ? 10 : opts.export ? 44 : 72, right = mini ? 10 : 44, pw = W - left - right;
  const X = p => left + (p - v0) / span * pw;
  const circ = doc.circular; // circular sequences repeat endlessly to the left and right
  const visParts = r => { // parts of a range inside the window, in window coordinates
    if (!circ) return rangeParts(r, n).filter(([a, b]) => b > v0 && a < v1);
    const out = [], s0 = r.start, e0 = r.start + Math.min(r.len, n);
    for (let k = Math.floor((v0 - e0) / n); k * n + s0 < v1; k++) { const a = s0 + k * n, b = e0 + k * n; if (b > v0 && a < v1) out.push([a, b]); }
    return out;
  };
  const copies = p => { if (!circ) return p >= v0 && p <= v1 ? [p] : []; const o = []; for (let k = Math.ceil((v0 - p) / n); p + k * n <= v1; k++) o.push(p + k * n); return o; };
  const near = p => circ ? p + n * Math.round(((v0 + v1) / 2 - p) / n - 1e-9) : p; // copy of a position closest to the centre (left one on a tie)
  const xs = (a, b) => { const x0 = X(Math.max(a, v0)), x1 = X(Math.min(b, v1)); if (x1 - x0 >= S.minFeat) return [x0, x1]; const m = (x0 + x1) / 2; return [m - S.minFeat / 2, m + S.minFeat / 2]; };
  const out = [];
  out.push(`<rect x="0" y="0" width="${W}" height="${H}" fill="${opts.white ? '#ffffff' : THEME.bg}" data-kind="bg"/>`);
  // enzyme & comment labels above the ruler
  const tops = []; const ends = [];
  const pushTop = (x, t, o) => { const w = textW(t, efz, o.weight || 400) + 8; const x0 = x - w / 2; let L = 0; while (ends[L] != null && ends[L] > x0) L++; if (L > 9) return; ends[L] = x0 + w; tops.push({ ...o, L, x, t }); };
  const enzAt = []; it.enz.forEach(s => copies(s.cut).forEach(p => enzAt.push({ s, p }))); enzAt.sort((a, b) => a.p - b.p);
  enzAt.forEach(({ s, p }) => pushTop(X(p), enzLabel(s), { kind: 'enzyme', s, weight: s.bold ? 650 : 400 }));
  it.comments.forEach(c => copies(c.pos).forEach(p => pushTop(X(p + 0.5), '✎ ' + c.text.slice(0, 30), { kind: 'comment', c })));
  const nEL = ends.length;
  // primers: label width counts when packing lanes
  const primItems = it.prim.filter(x => visParts(x.site).length);
  const pext = primItems.map(x => { const ps = visParts(x.site); const longest = ps.reduce((m, q) => (q[1] - q[0] > m[1] - m[0] ? q : m), ps[0]); const [x0, x1] = xs(longest[0], longest[1]); const tw = textW(x.p.name, efz); const c = (x0 + x1) / 2; x.lab = { c, longest }; return ps.map(q => q === longest ? [Math.min(x0, c - tw / 2), Math.max(x1, c + tw / 2)] : xs(q[0], q[1])); });
  const pl = pxPackMulti(pext); const nPL = primItems.length ? Math.max(...pl) + 1 : 0;
  // features: label width counts when it does not fit inside the arrow
  const featsV = it.feats.filter(f => visParts(f).length);
  const isz = Math.min(fz, FT - 3), outside = S.labelStyle !== 'off' && S.labelStyle !== 'inside' && !mini;
  const featParts = f => { const ps = visParts(f); return circ ? ps.map(p => [p]) : [ps]; }; // groups drawn as one arrow
  const fext = featsV.map(f => featParts(f).map(g => { const [x0] = xs(g[0][0], g[0][1]); const [, x1] = xs(g[g.length - 1][0], g[g.length - 1][1]); return !insideLabel(f.name, x1 - x0 - Math.min(FT * 0.6, (x1 - x0) / 2), isz) && outside ? [x0, Math.max(x1, x0 + textW(f.name, fz * 0.92) + 4)] : [x0, x1]; }));
  const fl = pxPackMulti(fext); const nFL = featsV.length ? Math.max(...fl) + 1 : 0;
  const orfsV = it.orfs.filter(o => visParts(o).length); const ol = laneAssign(orfsV, n); const nOL = orfsV.length ? Math.max(...ol) + 1 : 0;
  const rAll = S.readLabels === 'all';
  const readsV = it.reads.filter(x => visParts(traceSpan(x.a)).length); const rlh = rAll ? efz + 12 : 11;
  const rl = pxPackMulti(readsV.map(({ t, a }) => visParts(traceSpan(a)).map(([p, q]) => { const [x0, x1] = xs(p, q); return [x0, rAll ? Math.max(x1, x0 + textW(t.name, efz * 0.92) + 40) : x1]; })));
  const nRL = readsV.length ? Math.max(...rl) + 1 : 0;
  // vertical layout, centred in the available height
  const pxPerBase = pw / span; const showBases = pxPerBase >= 7; const bfz = Math.min(14, pxPerBase * 0.9);
  const enzLH = efz + 5, primLH = efz + 8, rulerH = fz + 9;
  const axisH = showBases ? Math.round(bfz * 2 + 10) : 9;
  const enzH = nEL * enzLH + (nEL ? 4 : 0), primH = nPL * primLH + (nPL ? 2 : 0);
  const covLab = it.cov && S.readLabels === 'summary';
  const heatH = S.heatStrip && !mini ? 7 : 0, gcH = S.gcRing && !mini ? 34 : 0; // unique-cutter density strip under the ruler, GC track under everything
  const featTop = (it.cov ? (covLab ? 30 : 20) : 16) + heatH, featH = nFL * (FT + FG), orfH = nOL ? nOL * 7 + 6 : 0, readH = nRL ? nRL * rlh + 6 : 0;
  const contentH = enzH + primH + rulerH + axisH + featTop + featH + orfH + readH + gcH;
  const topPad = opts.export ? 44 : mini ? 8 : 52; const compact = !opts.export && (mini || H - topPad - 60 < contentH); // short pane: drop the overview bar
  const botPad = opts.export ? 16 : compact ? (mini ? 8 : 14) : 60;
  const yTop = topPad + Math.max(0, (H - topPad - botPad - contentH) / 2);
  const yAxis = yTop + enzH + primH + rulerH, y0 = yAxis + axisH + featTop, yGC = y0 + featH + orfH + readH, yEnd = yGC + gcH;
  if (opts.export) out.push(`<text x="${left}" y="22" font-size="${fz * 1.35}" font-weight="650" fill="${THEME.ink}">${xmlEsc(doc.name)}<tspan font-weight="400" fill="${THEME.muted}" font-size="${fz * 1.05}">  ·  ${fmt(n)} bp · ${doc.circular ? 'circular' : 'linear'}</tspan></text>`);
  // selection and search hits
  const sel = doc._sel;
  if (sel && sel.len > 0) for (const [a, b] of visParts(sel)) { const x0 = X(Math.max(a, v0)); out.push(`<rect x="${x0}" y="${yAxis - rulerH + 2}" width="${Math.max(1.5, X(Math.min(b, v1)) - x0)}" height="${yEnd - yAxis + rulerH}" fill="${THEME.sel}" stroke="${THEME.selLine}" stroke-width="1.2" stroke-opacity=".85" rx="2"/>`); }
  (doc._hits || []).slice(0, 500).forEach(h => visParts(h).forEach(([a, b]) => { const [x0, x1] = xs(a, b); out.push(`<rect x="${x0}" y="${yAxis - 4}" width="${x1 - x0}" height="${axisH + 8}" fill="${THEME.hit}" rx="2"/>`); }));
  // ruler and backbone
  const ax0 = circ ? X(v0) : X(Math.max(0, v0)), ax1 = circ ? X(v1) : X(Math.min(n, v1));
  out.push(`<rect x="${ax0}" y="${yAxis}" width="${Math.max(0, ax1 - ax0)}" height="${axisH}" rx="${showBases ? 3 : 4}" fill="${THEME.surface3}" stroke="${THEME.line2}" data-kind="ring"/>`);
  for (const c of doc.colorRanges) visParts(c).forEach(([a, b]) => out.push(`<rect x="${X(Math.max(a, v0))}" y="${yAxis + axisH - 3}" width="${X(Math.min(b, v1)) - X(Math.max(a, v0))}" height="3" fill="${c.color}" opacity=".85" pointer-events="none"/>`));
  if (!doc.circular) { // linear molecule: mark the 5′ and 3′ ends
    if (v0 <= 0) out.push(`<text x="${ax0 - 6}" y="${yAxis + axisH / 2}" font-size="${fz * 0.9}" fill="${THEME.muted}" text-anchor="end" dominant-baseline="central">5′</text>`);
    if (v1 >= n) out.push(`<text x="${ax1 + 6}" y="${yAxis + axisH / 2}" font-size="${fz * 0.9}" fill="${THEME.muted}" text-anchor="start" dominant-baseline="central">3′</text>`);
  }
  const step = niceStep(span / Math.max(4, pw / (fz * 9)));
  const tick = (x, lbl) => { out.push(`<line x1="${x}" x2="${x}" y1="${yAxis - 4}" y2="${yAxis}" stroke="${THEME.faint}"/>`); out.push(`<text x="${x}" y="${yAxis - 7}" font-size="${fz * 0.9}" fill="${THEME.muted}" text-anchor="middle">${lbl}</text>`); };
  if (!circ) for (let p = Math.max(0, Math.ceil(v0 / step) * step); p <= Math.min(n, v1); p += step) tick(X(p), p === 0 ? '1' : fmt(p));
  else for (let k = Math.floor(v0 / n); k * n <= v1; k++) {
    for (let m = 0; m === 0 || m < n - step * 0.4; m += step) { const p = k * n + m; if (p >= v0 && p < v1 - 1e-6) tick(X(p), m === 0 ? '1' : fmt(m)); }
    const o = k * n; if (o > v0 + span * 0.005 && o < v1 - span * 0.005) out.push(`<line x1="${X(o)}" x2="${X(o)}" y1="${yAxis - 2}" y2="${yAxis + axisH + 2}" stroke="${THEME.accent}" stroke-width="1.4" stroke-dasharray="3 2" pointer-events="none"/><text x="${X(o) + 4}" y="${yAxis + axisH + 11}" font-size="${fz * 0.82}" fill="${THEME.accent}">origin</text>`);
  }
  if (showBases) {
    for (let pp = circ ? Math.floor(v0) : Math.max(0, Math.floor(v0)); pp < (circ ? Math.ceil(v1) : Math.min(n, Math.ceil(v1))); pp++) {
      const p = mod(pp, n), ch = doc.seq[p]; const cr = doc.colorRanges.find(c => inRange(p, c, n));
      out.push(`<text x="${X(pp + 0.5)}" y="${yAxis + 5 + bfz * 0.55}" font-size="${bfz}" font-family="${esc(THEME.mono)}" fill="${cr ? cr.color : THEME.ink}" text-anchor="middle" dominant-baseline="central" pointer-events="none">${ch}</text>`);
      out.push(`<text x="${X(pp + 0.5)}" y="${yAxis + 5 + bfz * 1.55}" font-size="${bfz}" font-family="${esc(THEME.mono)}" fill="${THEME.faint}" text-anchor="middle" dominant-baseline="central" pointer-events="none">${COMP[ch] || 'N'}</text>`);
    }
  }
  // unique-cutter density strip under the ruler
  if (heatH) {
    const NB = clamp(Math.round(pw / 4), 20, 400), dens = cutDensity(doc, v0, v1, NB), mx = Math.max(0.6, ...dens), col = heatCol(), hy = yAxis + axisH + 2, bw = pw / NB;
    out.push(`<rect x="${X(circ ? v0 : Math.max(0, v0))}" y="${hy}" width="${Math.max(0, (circ ? X(v1) : X(Math.min(n, v1))) - X(circ ? v0 : Math.max(0, v0)))}" height="5" rx="2" fill="${THEME.line}" data-kind="heat" data-id="heat"/>`);
    dens.forEach((d, i) => { const o = Math.min(1, d / mx); const p = v0 + (i + 0.5) * span / NB; if (o < 0.04 || (!circ && (p < 0 || p > n))) return; out.push(`<rect x="${(left + i * bw).toFixed(1)}" y="${hy}" width="${(bw + 0.4).toFixed(1)}" height="5" fill="${col}" fill-opacity="${(0.12 + 0.88 * o).toFixed(2)}" data-kind="heat" data-id="heat"/>`); });
  }
  // GC content track: deviation from the average (up = GC-rich)
  if (gcH) {
    const NB = clamp(Math.round(pw / 3), 20, 600), w = Math.max(gcWin(n), span / NB), mean = gcIn(doc, 0, n), yb = yGC + gcH / 2 + 2, A = gcH / 2 - 6; const vals = []; let mx = 0.04;
    for (let i = 0; i <= NB; i++) { const p = v0 + i * span / NB; const ok = circ || (p >= 0 && p <= n); const g = ok ? gcIn(doc, p - w / 2, p + w / 2) - mean : null; vals.push(g); if (g != null) mx = Math.max(mx, Math.abs(g)); }
    let up = '', dn = ''; vals.forEach((g, i) => { if (g == null || i === NB) return; const x0 = left + i * pw / NB, x1 = left + (i + 1) * pw / NB, h = g / mx * A; const r = `M${x0.toFixed(1)},${yb} V${(yb - h).toFixed(1)} H${x1.toFixed(1)} V${yb}Z`; if (g >= 0) up += r; else dn += r; });
    out.push(`<line x1="${left}" x2="${left + pw}" y1="${yb}" y2="${yb}" stroke="${THEME.line2}" stroke-width="0.8" pointer-events="none"/><path d="${up}" fill="${S.cbSafe ? '#0072b2' : '#4f9a6a'}" fill-opacity=".75" data-kind="gc" data-id="gc"/><path d="${dn}" fill="${S.cbSafe ? '#e69f00' : '#c98a3a'}" fill-opacity=".7" data-kind="gc" data-id="gc"/>`);
    out.push(`<text x="${left - 6}" y="${yb}" font-size="${fz * 0.82}" fill="${THEME.muted}" text-anchor="end" dominant-baseline="central" pointer-events="none">GC</text><text x="${left + pw}" y="${yGC + 6}" font-size="${fz * 0.78}" fill="${THEME.muted}" text-anchor="end" pointer-events="none">average ${(mean * 100).toFixed(1)}% · window ${fmt(Math.round(w))} bp</text>`);
  }
  // coverage bar under the ruler
  if (it.cov) {
    const cy0 = yAxis + axisH + 4 + heatH;
    it.cov.segs.forEach((g, i) => visParts(g).forEach(([p, q]) => { const x0 = X(Math.max(p, v0)), x1 = X(Math.min(q, v1)); const none = g.cls === COV.NONE; out.push(`<rect x="${x0}" y="${none ? cy0 + 2 : cy0}" width="${Math.max(1, x1 - x0)}" height="${none ? 1.5 : 5.5}" fill="${covColor(g.cls)}" data-kind="coverage" data-id="${i}" style="cursor:pointer"/>`); }));
    if (covLab) { const sum = it.cov; const pctC = Math.round(100 * (sum.cnt[COV.ONE] + sum.cnt[COV.BOTH]) / n); out.push(`<text x="${left}" y="${cy0 + 17}" font-size="${efz * 0.92}" font-weight="600" fill="${THEME.read}" data-kind="coverage" data-id="sum" style="cursor:pointer">${sum.reads.length} read${sum.reads.length > 1 ? 's' : ''} · ${pctC}% covered${sum.sure ? ` · ${sum.sure} difference${sum.sure > 1 ? 's' : ''}` : ''}</text>`); }
  }
  // enzyme / comment labels
  tops.forEach(e => {
    const y = yTop + enzH - 5 - e.L * enzLH; const col = e.kind === 'enzyme' ? THEME.enz : THEME.comment;
    out.push(`<line data-for="${e.kind === 'enzyme' ? 'enzyme|' + e.s.enz + ':' + e.s.pos : 'comment|' + e.c.id}" x1="${e.x}" x2="${e.x}" y1="${y + 3}" y2="${yAxis + axisH}" stroke="${col}" stroke-opacity=".45" stroke-width="0.85" pointer-events="none"/>`);
    out.push(`<text x="${e.x}" y="${y}" font-size="${efz}" font-weight="${e.weight || 400}" fill="${col}" text-anchor="middle" data-kind="${e.kind}" data-id="${e.kind === 'enzyme' ? e.s.enz + ':' + e.s.pos : e.c.id}" style="cursor:pointer">${xmlEsc(e.t)}</text>`);
  });
  // primers
  primItems.forEach(({ p, site, lab }, i) => {
    const y = yAxis - rulerH - 6 - pl[i] * primLH; const col = p.color || THEME.primer;
    visParts(site).forEach(([a, b]) => {
      const [x0, x1] = xs(a, b); const tip = Math.min(6, (x1 - x0) * 0.6);
      const d = site.strand === 1 ? `M${x0},${y - 2.5} L${x1 - tip},${y - 2.5} L${x1},${y} L${x1 - tip},${y + 2.5} L${x0},${y + 2.5}Z` : `M${x1},${y - 2.5} L${x0 + tip},${y - 2.5} L${x0},${y} L${x0 + tip},${y + 2.5} L${x1},${y + 2.5}Z`;
      out.push(`<path d="${d}" fill="${col}" data-kind="primer" data-id="${p.id}" data-site="${site.start}:${site.strand}" style="cursor:pointer"/>`);
    });
    out.push(`<text x="${lab.c}" y="${y - 5}" font-size="${efz}" fill="${col}" text-anchor="middle" data-kind="primer" data-id="${p.id}" style="cursor:pointer">${xmlEsc(p.name)}</text>`);
  });
  // features (on the line: a backbone line runs through the first lane of features)
  if (S.featPos !== 'off' && featsV.length) out.push(`<line x1="${ax0}" x2="${ax1}" y1="${y0 + FT / 2}" y2="${y0 + FT / 2}" stroke="${THEME.ink2}" stroke-width="1.6" pointer-events="none"/>`);
  featsV.forEach((f, i) => {
    const y = y0 + fl[i] * (FT + FG); const fc = featColor(f), st = featStroke(fc), fh = FT * thickF(f), yo = (FT - fh) / 2;
    visParts(f).forEach(([a, b], k, arr) => {
      const [x0, x1] = xs(a, b); const w = x1 - x0; const tip = Math.min(fh * 0.6, w * 0.5); const yt = y + yo, yb = y + yo + fh;
      const realEnd = f.strand === 1 ? (b <= v1 && (circ || k === arr.length - 1)) : (a >= v0 && (circ || k === 0));
      let d;
      if (f.strand === 1 && realEnd) d = `M${x0},${yt} L${x1 - tip},${yt} L${x1},${y + FT / 2} L${x1 - tip},${yb} L${x0},${yb}Z`;
      else if (f.strand === -1 && realEnd) d = `M${x1},${yt} L${x0 + tip},${yt} L${x0},${y + FT / 2} L${x0 + tip},${yb} L${x1},${yb}Z`;
      else d = `M${x0},${yt} H${x1} V${yb} H${x0}Z`;
      out.push(`<path d="${d}" fill="${fc}" stroke="${st.c}" stroke-width="${st.w}" stroke-linejoin="round" data-kind="feature" data-id="${f.id}" style="cursor:pointer"/>`);
      if (shaded() && fh >= 6) { const sx0 = (f.strand === -1 && realEnd ? x0 + tip : x0) + 1.5, sx1 = (f.strand === 1 && realEnd ? x1 - tip : x1) - 1.5; if (sx1 > sx0) out.push(`<rect x="${sx0.toFixed(1)}" y="${(yt + 1.3).toFixed(1)}" width="${(sx1 - sx0).toFixed(1)}" height="${(fh * 0.28).toFixed(1)}" rx="1" fill="#ffffff" fill-opacity=".22" pointer-events="none"/><rect x="${sx0.toFixed(1)}" y="${(yb - fh * 0.22 - 0.8).toFixed(1)}" width="${(sx1 - sx0).toFixed(1)}" height="${(fh * 0.22).toFixed(1)}" fill="#000000" fill-opacity=".06" pointer-events="none"/>`); }
      const inTxt = insideLabel(f.name, w - (realEnd && f.strand ? tip : 0), Math.min(isz, fh - 3));
      const cxl = (x0 + x1) / 2 + (realEnd ? (f.strand === 1 ? -tip / 2 : f.strand === -1 ? tip / 2 : 0) : 0);
      if (inTxt) out.push(`<text x="${cxl}" y="${y + FT / 2}" font-size="${Math.min(isz, fh - 3)}" font-weight="600" fill="${textOn(fc)}" text-anchor="middle" dominant-baseline="central" pointer-events="none">${xmlEsc(inTxt)}</text>`);
      else if ((circ || k === 0) && outside) out.push(`<text x="${x0}" y="${y + FT + fz * 0.95 + 2}" font-size="${fz * 0.92}" fill="${THEME.ink2}" data-kind="feature" data-id="${f.id}" style="cursor:pointer">${xmlEsc(f.name)}</text>`);
    });
  });
  // ORFs
  orfsV.forEach((o, i) => visParts(o).forEach(([a, b]) => { const [x0, x1] = xs(a, b); out.push(`<rect x="${x0}" y="${y0 + featH + ol[i] * 7}" width="${x1 - x0}" height="3" fill="${THEME.orf}" data-kind="orf" data-i="${it.orfs.indexOf(o)}" style="cursor:pointer"/>`); }));
  // sequencing reads
  readsV.forEach(({ t, a }, i) => {
    const y = y0 + featH + orfH + 4 + rl[i] * rlh + (rAll ? efz : 4); const col = THEME.read;
    visParts(traceSpan(a)).forEach(([p, q]) => {
      const [x0, x1] = xs(p, q); const tip = Math.min(6, (x1 - x0) / 2); const fwd = a.strand === 1;
      const d = fwd ? `M${x0},${y - 3} L${x1 - (q <= v1 ? tip : 0)},${y - 3} L${x1},${y} L${x1 - (q <= v1 ? tip : 0)},${y + 3} L${x0},${y + 3}Z` : `M${x1},${y - 3} L${x0 + (p >= v0 ? tip : 0)},${y - 3} L${x0},${y} L${x0 + (p >= v0 ? tip : 0)},${y + 3} L${x1},${y + 3}Z`;
      out.push(`<path d="${d}" fill="${col}" opacity=".9" data-kind="read" data-id="${t.id}" style="cursor:pointer"/>`);
      if (rAll) out.push(`<text x="${Math.max(x0, left - 30)}" y="${y - 7}" font-size="${efz * 0.92}" fill="${col}" data-kind="read" data-id="${t.id}" style="cursor:pointer">${xmlEsc(t.name)}${a.sure ? ` · ${a.sure} diff.` : ''}</text>`);
      a.diffs.forEach(df => { if (!df.sure) return; const off = mod(df.pos - a.start, n); const xx = X(p + off + 0.5); if (xx >= x0 - 1 && xx <= x1 + 1) out.push(`<line x1="${xx}" x2="${xx}" y1="${y - 6}" y2="${y + 6}" stroke="${diffRed()}" stroke-width="1.8" pointer-events="none"/>`); });
    });
  });
  // hover / caret
  const cursorLine = (p, w, dash) => `<line x1="${X(p)}" x2="${X(p)}" y1="${yAxis - rulerH + 2}" y2="${yEnd}" stroke="${THEME.accent}" stroke-width="${w}" ${dash ? 'stroke-dasharray="3 3"' : ''} pointer-events="none"/>`;
  if (state.hoverPos != null && state.hoverSrc === 'map' && !opts.export) { const hp = state.hoverRaw != null && circ ? state.hoverRaw : near(state.hoverPos); out.push(cursorLine(hp, 1.2, true)); out.push(posBadge(X(hp), Math.max(14, yTop - 12), fmt(state.hoverPos + 1))); }
  if (sel && sel.len === 0 && !opts.export) out.push(cursorLine(near(sel.start), 1.8));
  // overview bar
  const oy = H - 42;
  if (!opts.export && !compact) {
    out.push(`<rect x="${left}" y="${oy}" width="${pw}" height="10" rx="5" fill="${THEME.surface3}" data-kind="overview" data-id="track" style="cursor:crosshair"><title>Drag to choose the region to show · double-click to fit</title></rect>`);
    if (sel && sel.len) rangeParts(sel, n).forEach(([a, b]) => out.push(`<rect x="${left + a / n * pw}" y="${oy - 1}" width="${Math.max(1.5, (b - a) / n * pw)}" height="12" fill="${THEME.sel}" pointer-events="none"/>`));
    doc.features.filter(f => f.visible !== false).forEach(f => rangeParts(f, n).forEach(([a, b]) => out.push(`<rect x="${left + a / n * pw}" y="${oy + 2.5}" width="${Math.max(1.5, (b - a) / n * pw)}" height="5" fill="${featColor(f)}" pointer-events="none"/>`)));
    const win = (a, b, grips) => { const x0 = left + a / n * pw, w = Math.max(8, (b - a) / n * pw); out.push(`<rect x="${x0}" y="${oy - 3}" width="${w}" height="16" rx="6" fill="${THEME.accent}" fill-opacity=".08" stroke="${THEME.accent}" stroke-width="1.5" data-kind="overview" data-id="win" style="cursor:grab"/>`);
      if (grips) for (const [gx, id] of [[x0, 'L'], [x0 + w, 'R']]) out.push(`<rect x="${gx - 1.5}" y="${oy - 1}" width="3" height="12" rx="1.5" fill="${THEME.accent}" pointer-events="none"/><rect x="${gx - 5}" y="${oy - 5}" width="10" height="20" fill="transparent" data-kind="overview" data-id="${id}" style="cursor:ew-resize"><title>Drag to zoom</title></rect>`); };
    if (!circ) win(clamp(v0, 0, n), clamp(v1, 0, n), true);
    else { const a = mod(v0, n), b = a + span; if (b <= n + 0.5) win(a, Math.min(b, n), true); else { win(a, n); win(0, b - n); } }
    const s1 = circ ? mod(Math.round(v0), n) + 1 : clamp(Math.round(v0) + 1, 1, n), s2 = circ ? mod(Math.round(v1) - 1, n) + 1 : clamp(Math.round(v1), 1, n);
    out.push(`<text x="${W - right}" y="${oy - 8}" font-size="10" fill="${THEME.faint}" text-anchor="end">${xmlEsc(doc.name)} · ${fmt(n)} bp · showing ${fmt(s1)}–${fmt(s2)}${circ && s2 < s1 ? ' (across the origin)' : ''}</text>`);
  }
  if (mini) { const vr = seqVisibleRange(doc); if (vr && vr.len < n) visParts(vr).forEach(([a, b]) => { const x0 = X(Math.max(a, v0)); out.push(`<rect x="${x0}" y="${yAxis - rulerH + 2}" width="${Math.max(2, X(Math.min(b, v1)) - x0)}" height="${yEnd - yAxis + rulerH}" fill="${THEME.accent}" fill-opacity=".14" stroke="${THEME.accent}" stroke-width="1.2" pointer-events="none"/>`); }); }
  MAPGEO = { type: 'linear', mini, circ, left, pw, v0, v1, n, oy: compact ? H + 100 : oy, yAxis, rulerH, axisH, yEnd, contentH: contentH + 4 };
  return out.join('');
}

/* ---------------- map interaction ---------------- */
function clampLin(a, span, n) { const slack = span * 0.45; return clamp(a, -slack, Math.max(-slack, n - span + slack)); }
function linClamp(doc, a, span) { return doc.circular ? a : clampLin(a, span, doc.seq.length); } // circular sequences scroll endlessly
function linEnsureVisible(doc, start, len) {
  const v = mapView(doc), n = doc.seq.length, span = v.lin[1] - v.lin[0]; let s = start;
  if (doc.circular) s = start + n * Math.round(((v.lin[0] + v.lin[1]) / 2 - start - len / 2) / n);
  if (s < v.lin[0] || s + Math.min(len, span) > v.lin[1]) { const a = linClamp(doc, s - span * 0.2, span); v.lin = [a, a + span]; }
}
function mapPos(e) { // base-boundary position under the mouse
  const svg = $('#mapSvg'); const rc = svg.getBoundingClientRect(); const x = e.clientX - rc.left, y = e.clientY - rc.top; const g = MAPGEO; if (!g) return null;
  if (g.type === 'circular') {
    const a = mod(Math.atan2(y - g.cy, x - g.cx) + Math.PI / 2 - g.rot, 2 * Math.PI); const r = Math.hypot(x - g.cx, y - g.cy);
    return { pos: Math.round(a / (2 * Math.PI) * g.n) % g.n, raw: a / (2 * Math.PI) * g.n, onRing: r > g.ringIn && r < g.ringOut, x, y };
  }
  const raw = g.v0 + (x - g.left) / g.pw * (g.v1 - g.v0); const rp = g.circ ? Math.round(raw) : clamp(Math.round(raw), 0, g.n);
  return { pos: g.circ ? mod(rp, g.n) : rp, rawPos: rp, raw, onRing: y >= g.yAxis - g.rulerH && y <= g.yAxis + g.axisH + 6, onOverview: y >= g.oy - 6 && y <= g.oy + 16, x, y };
}
function initMapEvents() {
  const svg = $('#mapSvg'); let drag = null;
  svg.addEventListener('wheel', e => {
    const doc = activeDoc(); if (!doc || !MAPGEO) return; e.preventDefault(); if (MAPGEO.mini) return; const v = mapView(doc); const g = MAPGEO;
    if (v.mapType === 'circular') {
      if (e.shiftKey) { v.rot = mod((v.rot || 0) + Math.sign(e.deltaY || e.deltaX) * 4, 360); renderMap(); return; }
      const rc = svg.getBoundingClientRect();
      mapZoom(Math.exp(-e.deltaY * 0.0015), { x: e.clientX - rc.left, y: e.clientY - rc.top }); return;
    } else {
      const n = doc.seq.length; const [a, b] = v.lin; const span = b - a;
      if (e.shiftKey || Math.abs(e.deltaX) > Math.abs(e.deltaY)) { const na = linClamp(doc, a + (e.deltaX || e.deltaY) / g.pw * span, span); v.lin = [na, na + span]; }
      else { const p = mapPos(e).raw; const ns = clamp(span * Math.exp(e.deltaY * 0.0018), Math.min(20, n), n); const na = linClamp(doc, p - (p - a) * (ns / span), ns); v.lin = [na, na + ns]; }
    }
    renderMap();
  }, { passive: false });
  svg.addEventListener('pointerdown', e => {
    const doc = activeDoc(); if (!doc || e.button !== 0 || !MAPGEO) return; const mp = mapPos(e); const v = mapView(doc);
    const el = e.target.closest('[data-kind]'); const kind = el?.dataset.kind;
    svg.setPointerCapture(e.pointerId);
    const pan = { x: e.clientX, y: e.clientY, px: v.panX, py: v.panY, lin: [...v.lin] };
    if (kind === 'overview') { // the overview bar under a linear map: move the window, drag its edges to zoom, or drag along the bar to choose a region
      const id = el.dataset.id, n = doc.seq.length, bp = (mp.x - MAPGEO.left) / MAPGEO.pw * n;
      if (id === 'L' || id === 'R') { const a = doc.circular ? mod(v.lin[0], n) : v.lin[0]; drag = { mode: 'ovresize', side: id, x: e.clientX, a, b: a + (v.lin[1] - v.lin[0]) }; return; }
      if (id === 'track' || (v.lin[1] - v.lin[0]) / n > 0.9 || e.shiftKey) { drag = { mode: 'ovbrush', x: e.clientX, y: e.clientY, a: clamp(bp, 0, n), lin: [...v.lin] }; return; } // on the bar, or inside a window that shows (almost) everything: choose a region
      drag = { mode: 'overview', x: e.clientX, lin: [...v.lin] }; return; }
    if (['feature', 'primer', 'enzyme', 'comment', 'orf', 'read', 'coverage'].includes(kind)) { drag = { mode: 'click', el, pos: mp.pos, ra: mp.rawPos, onRing: mp.onRing || e.shiftKey, ...pan }; return; }
    if (mp.onRing || e.shiftKey) { const a = e.shiftKey && doc._sel ? doc._sel.start : mp.pos; const ra = e.shiftKey && doc._sel && v.mapType === 'linear' ? doc._sel.start + (doc.circular ? doc.seq.length * Math.round((mp.rawPos - doc._sel.start) / doc.seq.length) : 0) : mp.rawPos; drag = { mode: 'select', a, ra, last: mp.pos, acc: 0 }; setSel(doc, { start: a, len: 0 }, 'map'); return; }
    drag = { mode: 'pan', ...pan }; svg.style.cursor = 'grabbing';
  });
  svg.addEventListener('pointermove', e => {
    const doc = activeDoc(); if (!doc || !MAPGEO) return; const mp = mapPos(e); if (!mp) return;
    state.hoverPos = mp.pos < doc.seq.length && mp.pos >= 0 ? mp.pos : null; state.hoverRaw = mp.rawPos != null ? mp.rawPos : null; state.hoverSrc = 'map';
    const el = e.target.closest('[data-kind]'); showHoverInfo(doc, mp.pos, el, e);
    setMapHL(el && el.dataset.id && !drag ? el.dataset.kind + '|' + el.dataset.id : null);
    if (!drag) { svg.style.cursor = el && el.dataset.kind !== 'bg' && el.dataset.kind !== 'ring' ? '' : mp.onRing ? 'text' : 'grab'; scheduleMapRender(); return; }
    const v = mapView(doc); const n = doc.seq.length;
    if (drag.mode === 'click' && Math.hypot(e.clientX - drag.x, e.clientY - drag.y) > 6) {
      drag = drag.onRing ? { mode: 'select', a: drag.pos, ra: drag.ra, last: drag.pos, acc: 0 } : { ...drag, mode: 'pan' };
      if (drag.mode === 'pan') svg.style.cursor = 'grabbing';
    }
    if (drag.mode === 'select') {
      let d = mp.pos - drag.last; if (v.mapType === 'circular') { if (d > n / 2) d -= n; if (d < -n / 2) d += n; }
      drag.acc += d; drag.last = mp.pos;
      if (v.mapType === 'circular') { if (drag.acc >= 0) setSel(doc, { start: drag.a, len: Math.min(drag.acc, n) }, 'map'); else setSel(doc, { start: mod(drag.a + drag.acc, n), len: Math.min(-drag.acc, n) }, 'map'); }
      else { const a = Math.min(drag.ra, mp.rawPos), b = Math.max(drag.ra, mp.rawPos); setSel(doc, { start: doc.circular ? mod(a, n) : a, len: Math.min(b - a, n) }, 'map'); }
    } else if (drag.mode === 'pan') {
      if (v.mapType === 'circular') { v.panX = drag.px + e.clientX - drag.x; v.panY = drag.py + e.clientY - drag.y; }
      else { const span = drag.lin[1] - drag.lin[0]; const a = linClamp(doc, drag.lin[0] - (e.clientX - drag.x) / MAPGEO.pw * span, span); v.lin = [a, a + span]; }
      scheduleMapRender();
    } else if (drag.mode === 'ovresize') {
      const dbp = (e.clientX - drag.x) / MAPGEO.pw * n, minS = Math.min(20, n); let a = drag.a, b = drag.b;
      if (drag.side === 'L') a = clamp(drag.a + dbp, 0, b - minS); else b = clamp(drag.b + dbp, a + minS, n);
      v.lin = [a, b]; scheduleMapRender();
    } else if (drag.mode === 'ovbrush') {
      if (Math.abs(e.clientX - drag.x) < 4) return; const b = clamp((mp.x - MAPGEO.left) / MAPGEO.pw * n, 0, n); let lo = Math.min(drag.a, b), hi = Math.max(drag.a, b);
      if (hi - lo < Math.min(20, n)) { const m = (lo + hi) / 2; lo = Math.max(0, m - 10); hi = Math.min(n, lo + 20); }
      v.lin = [lo, hi]; drag.moved = true; scheduleMapRender();
    } else if (drag.mode === 'overview') {
      const span = drag.lin[1] - drag.lin[0]; const a = linClamp(doc, drag.lin[0] + (e.clientX - drag.x) / MAPGEO.pw * n, span); v.lin = [a, a + span]; scheduleMapRender();
    }
  });
  svg.addEventListener('pointerup', e => {
    const doc = activeDoc(); const d = drag; drag = null; svg.style.cursor = ''; if (!doc || !d) return;
    const still = d.x == null || Math.hypot(e.clientX - d.x, e.clientY - d.y) < 4;
    if (d.mode === 'click' && still) clickMapObject(doc, d.el, e);
    if (d.mode === 'ovbrush' && !d.moved) { const v = mapView(doc), n = doc.seq.length, span = d.lin[1] - d.lin[0]; const a = linClamp(doc, d.a - span / 2, span); v.lin = [a, a + span]; renderMap(); } // a click on the bar centres the view there
    if (d.mode === 'pan' && still) setSel(doc, { start: mapPos(e).pos, len: 0 }, 'map');
  });
  // the pointer is captured by the map while pressed, so the double-click arrives on the map itself: look up what is under it
  svg.addEventListener('dblclick', e => { const doc = activeDoc(); const el = (document.elementFromPoint(e.clientX, e.clientY) || e.target).closest('[data-kind]'); if (!doc) return; if (!el || ['bg', 'gc', 'heat'].includes(el.dataset.kind) || el.dataset.kind === 'overview') { fitMap(); return; } /* empty space: back to the whole, centred map */ if (el.dataset.kind === 'feature') editFeatureDialog(doc, doc.features.find(f => f.id === el.dataset.id)); if (el.dataset.kind === 'primer') editPrimerDialog(doc, doc.primers.find(p => p.id === el.dataset.id)); if (el.dataset.kind === 'comment') editCommentDialog(doc, doc.comments.find(c => c.id === el.dataset.id)); if (el.dataset.kind === 'read') { const t = (doc.traces || []).find(x => x.id === el.dataset.id); if (t) openTraceViewer(doc, t); } });
  svg.addEventListener('pointerleave', () => { setMapHL(null); state.hoverPos = null; hideTip(); scheduleMapRender(); updateStatus(); });
  svg.addEventListener('contextmenu', e => { e.preventDefault(); const doc = activeDoc(); if (!doc || !MAPGEO) return; const el = e.target.closest('[data-kind]'); showContextMenu(e, doc, mapPos(e).pos, el); });
}
function clickMapObject(doc, el) {
  const k = el.dataset.kind, id = el.dataset.id;
  if (k === 'feature') { const f = doc.features.find(x => x.id === id); if (f) { setSel(doc, { start: f.start, len: f.len }, 'map'); state.mapFeat = f.id; focusItem('features', f.id); } }
  else if (k === 'primer') { const p = doc.primers.find(x => x.id === id); if (p) { const ss = primerSites(doc, p.seq); const s = ss.find(x => `${x.start}:${x.strand}` === el.dataset.site) || ss[0]; if (s) setSel(doc, { start: s.start, len: s.len }, 'map'); focusItem('primers', p.id); } }
  else if (k === 'enzyme') { const [nm, pos] = id.split(':'); const e2 = ENZ_BY_NAME[nm]; setSel(doc, { start: +pos, len: e2.site.length }, 'map'); }
  else if (k === 'comment') { const c = doc.comments.find(x => x.id === id); if (c) setSel(doc, { start: c.pos, len: 1 }, 'map'); }
  else if (k === 'read') { const t = (doc.traces || []).find(x => x.id === id); if (t) { const a = alignTrace(doc, t); if (!a.fail) setSel(doc, traceSpan(a), 'map'); state.focus.traces = t.id; if (state.settings.panel) switchTab('traces'); } }
  else if (k === 'coverage') { const sum = traceSummary(doc); const g = id === 'sum' ? null : sum.segs[+id]; if (g) setSel(doc, { start: g.start, len: g.len }, 'map'); if (state.settings.panel) switchTab('traces'); }
  else if (k === 'orf') { const o = findORFs(doc, state.settings.orfMin)[+el.dataset.i]; if (o) setSel(doc, { start: o.start, len: o.len }, 'map'); }
}
/* ---------------- zoom ---------------- */
const MAXZ = 1500; // far enough in that the bases themselves are readable on a circular map
function mapZoom(f, at) { // f > 1 zooms in; at: {x,y} in the map, or the middle of the view
  const d = activeDoc(); if (!d || !MAPGEO) return; const v = mapView(d), n = d.seq.length;
  if (v.mapType === 'circular') {
    // Zooming keeps one point of the map under the same pixel. Once the circle is larger than the window that point
    // must be on the ring itself, otherwise the ring would slide out of view and leave an empty screen.
    const svg = $('#mapSvg'), W = svg.clientWidth, H = svg.clientHeight, g = MAPGEO, R = Math.max(1, g.R);
    let ax, ay;
    if (!at && R + 30 < Math.min(W, H) / 2) { ax = g.cx; ay = g.cy; } // the whole circle is in view: keep it centred
    else {
      const px = at ? at.x : W / 2, py = at ? at.y : H / 2, dx = px - g.cx, dy = py - g.cy, dist = Math.hypot(dx, dy) || 1;
      if (Math.abs(dist - R) > Math.min(W, H) * 0.3) { ax = g.cx + R * dx / dist; ay = g.cy + R * dy / dist; } // far from the ring: hold the nearest point of it
      else { ax = px; ay = py; }
    }
    const nz = clamp(v.zoom * f, 0.4, MAXZ), mx = ax - W / 2 - (g.ox || 0), my = ay - H / 2;
    v.panX = mx - (mx - v.panX) * (nz / v.zoom); v.panY = my - (my - v.panY) * (nz / v.zoom); v.zoom = nz;
  } else {
    const [a, b] = v.lin, span = b - a, p = at && MAPGEO.pw ? MAPGEO.v0 + (at.x - MAPGEO.left) / MAPGEO.pw * span : (a + b) / 2;
    const ns = clamp(span / f, Math.min(12, n), n); const na = linClamp(d, p - (p - a) * (ns / span), ns); v.lin = [na, na + ns];
  }
  renderMap();
}
function zoomPct(d) { const v = mapView(d); return v.mapType === 'circular' ? v.zoom : d.seq.length / Math.max(1e-9, v.lin[1] - v.lin[0]); }
function updateZoomBar(doc) {
  const el = $('#zoomLvl'); if (!el) return; const z = zoomPct(doc);
  el.textContent = z >= 9.95 ? Math.round(z) + '×' : z >= 1 ? z.toFixed(1).replace(/\.0$/, '') + '×' : Math.round(z * 100) + '%';
  const v = mapView(doc); $('#btnZoomIn').disabled = v.mapType === 'circular' ? v.zoom >= MAXZ * 0.999 : v.lin[1] - v.lin[0] <= Math.min(12, doc.seq.length) + 1e-6;
  $('#btnZoomOut').disabled = v.mapType === 'circular' ? v.zoom <= 0.41 : v.lin[1] - v.lin[0] >= doc.seq.length - 1e-6;
}
let _mapRaf = 0; function scheduleMapRender() { if (_mapRaf) return; _mapRaf = requestAnimationFrame(() => { _mapRaf = 0; renderMap(); }); }
function fitMap() { const d = activeDoc(); if (!d) return; Object.assign(mapView(d), { zoom: 1, panX: 0, panY: 0, lin: [0, d.seq.length] }); renderMap(); }

/* ---------------- export ---------------- */
// Exports the whole map (independent of zoom and pan) unless current=true.
function exportMapSVG(white, current) {
  const doc = activeDoc(); if (!doc) return null; readTheme();
  const keep = { hover: state.hoverPos, sel: doc._sel, hits: doc._hits, theme: THEME };
  state.hoverPos = null; doc._sel = null; doc._hits = null;
  if (white) THEME = { ...THEME, ...LIGHT_EXPORT_THEME };
  const vv = mapView(doc); const svgEl = $('#mapSvg'); let W, H, body;
  const o = { white, export: !current };
  if (current) { W = svgEl.clientWidth; H = svgEl.clientHeight; body = vv.mapType === 'circular' ? circularSVG(doc, W, H, vv, o) : linearSVG(doc, W, H, vv, o); }
  else if (vv.mapType === 'circular') { W = 1500; H = 1150; body = circularSVG(doc, W, H, { ...vv, zoom: 1, panX: 0, panY: 0 }, o); }
  else { W = 1700; linearSVG(doc, W, 200, vv, { ...o, full: true }); H = Math.ceil(MAPGEO.contentH + 44 + 16 + 8); body = linearSVG(doc, W, H, vv, { ...o, full: true }); }
  THEME = keep.theme; state.hoverPos = keep.hover; doc._sel = keep.sel; doc._hits = keep.hits; renderMap();
  return { svg: `<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="Segoe UI, Arial, sans-serif">${body.replace(/<textPath href=/g, '<textPath xlink:href=')}</svg>`, W, H };
}
