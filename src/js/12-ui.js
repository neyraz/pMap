/* ============================================================
   UI: map style popover, selection strip, undo history, layout per file,
   resizable panels, context menus, drop veil, shortcut sheet, export / print
   ============================================================ */

/* ---------- context menu helper: items are [label, fn, {disabled, hint}] or '-' or {head} ---------- */
function openCtx(e, items, at) {
  const m = $('#ctxmenu'); m.innerHTML = ''; hideMenus();
  items = items.filter((it, i, a) => !(it === '-' && (i === 0 || a[i - 1] === '-' || i === a.length - 1)));
  for (const it of items) {
    if (it === '-') { m.appendChild(document.createElement('hr')); continue; }
    if (it.head) { const d = document.createElement('div'); d.className = 'mlabel'; d.textContent = it.head; m.appendChild(d); continue; }
    const b = document.createElement('button'); b.appendChild(document.createTextNode(it[0]));
    if (it[2]?.key) { const k = document.createElement('kbd'); k.className = 'mk'; k.textContent = it[2].key; b.appendChild(k); }
    if (it[2]?.disabled) b.disabled = true; if (it[2]?.hint) b.title = it[2].hint;
    b.onclick = ev => { ev.stopPropagation(); m.hidden = true; it[1](); }; m.appendChild(b);
  }
  m.hidden = false; const w = m.offsetWidth, hh = m.offsetHeight; const x = at ? at.x : e.clientX, y = at ? at.y : e.clientY;
  m.style.left = Math.max(4, Math.min(x, innerWidth - w - 6)) + 'px'; m.style.top = Math.max(4, Math.min(y, innerHeight - hh - 6)) + 'px';
  e && e.preventDefault && e.preventDefault(); e && e.stopPropagation && e.stopPropagation();
}

/* ---------- map style popover ---------- */
function toggleStylePop(on) {
  const p = $('#stylePop'); on = on == null ? p.hidden : on; p.hidden = !on; $('#btnStyle').classList.toggle('on', on);
  if (on) { hideMenus(); renderStylePop(); }
}
function renderStylePop() {
  const S = state.settings, p = $('#stylePop'); if (p.hidden) return;
  const seg = (key, opts, cur) => `<div class="seg" data-seg="${key}">${opts.map(([k, l, t]) => `<button data-v="${k}" class="${cur === k ? 'on' : ''}" ${t ? `title="${t}"` : ''}>${l}</button>`).join('')}</div>`;
  const tg = (key, label, on, hint) => `<label class="tg" ${hint ? `title="${hint}"` : ''}><input type="checkbox" data-tg="${key}" ${on ? 'checked' : ''}> ${label}</label>`;
  p.innerHTML = `<div class="shd"><span>Map style</span><button class="mapnote-x" id="spX" aria-label="Close">×</button></div>
  <h5>Feature labels</h5>${seg('labelStyle', [['auto', 'Auto', 'Inside the arrow when it fits, otherwise outside'], ['inside', 'Inside'], ['outside', 'Outside'], ['off', 'Hidden']], S.labelStyle || 'auto')}
  <h5>Labels around a circular map</h5>${seg('labLayout', [['columns', 'Columns', 'Stacked in two columns beside the map, in site order (like SnapGene)'], ['around', 'Around the map', 'Each label next to its site']], S.labLayout === 'around' ? 'around' : 'columns')}
  <h5>Features</h5>${seg('featPos', [['on', 'On the line'], ['off', 'Off the line']], S.featPos === 'off' ? 'off' : 'on')}
  <div style="margin-top:6px">${seg('featStyle', [['shaded', 'Shaded arrows'], ['flat', 'Flat']], S.featStyle === 'flat' ? 'flat' : 'shaded')}</div>
  ${tg('thickByType', 'Thickness by feature type', S.thickByType, 'Coding sequences and genes thick; promoters, terminators and small elements thinner')}
  <div class="srow"><span>Thickness</span><input type="range" min="8" max="32" step="1" data-rg="featThick" value="${S.featThick}"></div>
  <div class="srow"><span>Label size</span><input type="range" min="8" max="15" step="0.5" data-rg="mapFont" value="${S.mapFont}"></div>
  <h5>Restriction sites</h5>${tg('show.enzymes', 'Show restriction sites', S.show.enzymes !== false)}
  ${seg('enzFilter', [['unique6', 'Unique 6+'], ['unique', 'Unique'], ['two', '1–2 cutters'], ['all', 'All'], ['chosen', 'Ticked']], S.enzFilter)}
  <h5>Extra tracks</h5>
  ${tg('gcRing', 'GC content', S.gcRing, 'A ring (circular map) or track (linear map) showing GC-rich (outward/up) and AT-rich (inward/down) regions')}
  ${tg('heatStrip', 'Unique-cutter density', S.heatStrip, 'Orange where many unique cutters sit close together: good places to clone into. Hover the strip to list them.')}
  ${tg('show.orfs', 'Open reading frames', S.show.orfs)}
  <h5>Colors</h5>
  <div class="srow"><span>Strength</span><input type="range" min="1" max="2" step="0.05" data-rg="satBoost" value="${S.satBoost}" title="Lifts the saturation of pale colors saved in the file so features stand out. 1× leaves them exactly as saved."></div>
  <div class="srow"><span>Scheme</span><select data-sel="colorScheme">${Object.entries(SCHEMES).map(([k, v]) => `<option value="${k}" ${S.colorScheme === k ? 'selected' : ''}>${v.name}</option>`).join('')}<option value="custom" ${S.colorScheme === 'custom' ? 'selected' : ''}>Custom</option></select></div>
  ${seg('colorMode', [['file', 'Each feature’s own color'], ['type', 'By feature type']], S.colorMode === 'type' ? 'type' : 'file')}
  ${tg('cbSafe', 'Colour-blind-safe mode', S.cbSafe, 'Okabe–Ito colors for features, coverage, differences and trace bases')}
  <div class="row" style="margin-top:10px;justify-content:space-between"><button class="linkbtn" id="spMore">More in Settings…</button><button class="btn sm" id="spReset" title="Labels auto, columns, shaded arrows, no extra tracks">Reset style</button></div>`;
  const live = () => { saveSettings(); applySettings(); syncShowMenu(); SV.key = ''; renderViews(); if (activeDoc()) renderSide(); renderStylePop(); };
  p.querySelectorAll('[data-seg]').forEach(g => g.onclick = e => { const b = e.target.closest('button'); if (!b) return; const k = g.dataset.seg; S[k] = b.dataset.v; if (k === 'colorScheme') S.colorScheme = b.dataset.v; live(); });
  p.querySelectorAll('[data-tg]').forEach(c => c.onchange = () => { const k = c.dataset.tg; if (k.startsWith('show.')) S.show[k.slice(5)] = c.checked; else S[k] = c.checked; if (k === 'cbSafe' && c.checked && S.colorScheme === 'soft') { S.colorScheme = 'okabe'; } live(); });
  p.querySelectorAll('[data-rg]').forEach(r => r.oninput = () => { S[r.dataset.rg] = +r.value; saveSettings(); SV.key = ''; renderViews(); if (r.dataset.rg === 'satBoost') renderSide(); });
  p.querySelectorAll('[data-sel]').forEach(sl => sl.onchange = () => { if (sl.value === 'custom' && !Object.keys(S.customColors || {}).length) S.customColors = { ...schemeColors() }; S[sl.dataset.sel] = sl.value; live(); });
  $('#spX', p).onclick = () => toggleStylePop(false);
  $('#spMore', p).onclick = () => { toggleStylePop(false); settingsDialog('map'); };
  $('#spReset', p).onclick = () => { Object.assign(S, { labelStyle: 'auto', labLayout: 'columns', featPos: 'on', featStyle: 'shaded', thickByType: false, gcRing: false, heatStrip: false, featThick: DEFAULT_SETTINGS.featThick, mapFont: DEFAULT_SETTINGS.mapFont, satBoost: DEFAULT_SETTINGS.satBoost }); live(); };
}

/* ---------- "What's selected" strip under the map ---------- */
let _selKey = '';
function updateSelBar() {
  const el = $('#selInfo'); if (!el) return; const doc = activeDoc();
  if (!doc || !doc.seq.length) { if (_selKey !== 'none') { el.innerHTML = '<span class="maphint" id="mapHint"></span>'; _selKey = 'none'; $('#selBar').classList.remove('hassel'); } return; }
  const s = doc._sel, n = doc.seq.length, v = mapView(doc);
  const key = [doc.id, doc._ver, doc._mod, s ? s.start + ':' + s.len : '-', v.mapType, state.settings.colorMode, state.settings.colorScheme, JSON.stringify(state.settings.tm)].join('|');
  if (key === _selKey) return; _selKey = key; $('#selBar').classList.toggle('hassel', !!(s && s.len));
  const hint = v.mapType === 'circular' ? 'Scroll to zoom · drag the ring to select · drag elsewhere to move · Shift+scroll to rotate · right-click for options' : 'Scroll to zoom · drag the ruler to select · drag the bar below to choose a region · right-click for options';
  if (!s || !s.len) { el.innerHTML = `${s ? `<span>Cursor after <b>${fmt(s.start)}</b></span><span class="sep"></span>` : ''}<span class="maphint" id="mapHint">${hint}</span>`; return; }
  const sq = subseq(doc, s.start, Math.min(s.len, 200000));
  const f = doc.features.find(x => x.start === s.start && x.len === s.len && x.type !== 'source') || null;
  const ps = !f ? primerSitesAll(doc).find(x => x.site.start === s.start && x.site.len === s.len) : null;
  const inside = doc.features.filter(x => x.type !== 'source' && x !== f && mod(x.start - s.start, n) + x.len <= s.len).length;
  const sites = findEnzymeSites(doc); const cutsIn = ENZYMES.filter(e => sites[e.name].length === 1 && mod(sites[e.name][0].cut - s.start, n) < s.len).length;
  let what = '';
  if (f) { what = `<span class="what"><span class="sw" style="background:${featColor(f)}"></span><b>${esc(f.name)}</b> ${esc(f.type)}${f.strand === 1 ? ' →' : f.strand === -1 ? ' ←' : ''}`; if ((f.type === 'CDS' || f.translate) && f.len >= 6) { const pr = proteinOf(doc, f); what += ` · ${fmt(pr.prot.length)} aa · ${(proteinStats(pr.prot).mw / 1000).toFixed(1)} kDa`; } what += '</span>'; }
  else if (ps) what = `<span class="what"><span class="sw" style="background:${ps.p.color || THEME.primer}"></span><b>${esc(ps.p.name)}</b> primer ${ps.site.strand === 1 ? '→' : '←'}</span>`;
  else if (inside) what = `<span class="what">${inside} feature${inside > 1 ? 's' : ''} inside</span>`;
  const tm = s.len >= 8 && s.len <= 60 ? ` · Tm <b>${tmNN(sq, state.settings.tm).toFixed(1)}</b> °C` : '';
  const isCds = f && (f.type === 'CDS' || f.translate);
  el.innerHTML = `<span><b>${fmtRange(s, n)}</b> · ${fmt(s.len)} bp · GC ${gcPct(sq).toFixed(1)}%${tm}</span>${what ? '<span class="sep"></span>' + what : ''}<span class="small cut" title="Enzymes that cut once in the whole sequence and cut inside the selection">${cutsIn} unique cutter${cutsIn === 1 ? '' : 's'} inside</span><span class="grow"></span>
  <span class="acts"><button class="btn xs" data-sa="copy" title="Copy the selected bases (Ctrl+C)">Copy</button>${s.len >= 3 ? `<button class="btn xs ${isCds ? '' : 'opt'}" data-sa="prot" title="Protein view of the selection">${isCds ? 'Protein' : 'Translate'}</button>` : ''}${f ? '' : '<button class="btn xs opt" data-sa="feat" title="Add a feature for these bases">+ Feature</button>'}<button class="btn xs opt" data-sa="primers" title="Design PCR primers for the selection in Primer Forge">Primers…</button><button class="btn xs" data-sa="clear" title="Clear the selection (Esc)" aria-label="Clear the selection">×</button></span>`;
  el.onclick = e => { const b = e.target.closest('[data-sa]'); if (!b) return; const d = activeDoc(); if (!d) return; const a = b.dataset.sa;
    if (a === 'copy') copySel(false); else if (a === 'prot') showTranslation(d, f && isCds ? f : { ...d._sel, strand: 1, name: 'Selection' }); else if (a === 'feat') editFeatureDialog(d, null); else if (a === 'primers') pfOpen('pcr', { load: true }); else if (a === 'clear') setSel(d, { start: d._sel.start, len: 0 }, 'map'); };
}

/* ---------- undo history ---------- */
function agoShort(t) { if (!t) return ''; const s = Math.round((Date.now() - t) / 1000); return s < 50 ? 'just now' : s < 3600 ? Math.round(s / 60) + ' min ago' : Math.round(s / 3600) + ' h ago'; }
function renderHistory() {
  const doc = activeDoc(); const m = $('#menuHist'); if (!doc) { m.innerHTML = ''; return; }
  const U = doc._undo, Rd = doc._redo, MAX = 40;
  const redo = Rd.slice(-MAX).map((u, i, a) => ({ u, k: a.length - i })); // farthest first
  const undo = U.slice().reverse().slice(0, MAX).map((u, i) => ({ u, k: i + 1 }));
  m.innerHTML = (redo.length ? `<div class="mlabel">Redo</div>${redo.map(({ u, k }) => `<button class="redo" data-redo="${k}"><span class="hrow"><span>${esc(u.label)}</span><small>${k === 1 ? 'next' : k + ' steps'}</small></span></button>`).join('')}` : '')
    + `<div class="hcur">● Current state</div>`
    + (undo.length ? `<div class="mlabel">Undo to before…</div>${undo.map(({ u, k }) => `<button data-undo="${k}"><span class="hrow"><span>${esc(u.label)}</span><small>${agoShort(u.t)}</small></span></button>`).join('')}` : '<div class="small" style="padding:4px 10px 8px">Nothing to undo yet.</div>')
    + (U.length > MAX ? `<div class="small" style="padding:4px 10px">${U.length - MAX} older step(s) not listed</div>` : '');
  m.querySelectorAll('[data-undo]').forEach(b => b.onclick = () => { m.hidden = true; stepHistory(doc, -(+b.dataset.undo)); });
  m.querySelectorAll('[data-redo]').forEach(b => b.onclick = () => { m.hidden = true; stepHistory(doc, +b.dataset.redo); });
}
function stepHistory(doc, k) { // k < 0: undo |k| steps, k > 0: redo k steps (one render at the end)
  let done = 0; const f = k < 0 ? undo : redo; for (let i = 0; i < Math.abs(k); i++) { if (!f(doc)) break; done++; }
  if (!done) return; doc.dirty = true; afterEdit(k < 0 ? `Undid ${done} step${done > 1 ? 's' : ''}` : `Redid ${done} step${done > 1 ? 's' : ''}`);
}

/* ---------- layout per file: view, split, side tab, scroll position and map view are kept for each file ---------- */
const layoutKey = d => (d.file || d.name) + '|' + d.seq.length;
const MAP_KEYS = ['mapType', 'zoom', 'panX', 'panY', 'rot', 'lin'];
function saveLayout(d) {
  if (!d || !d.seq) return; const sc = $('#seqScroll');
  const L = { view: state.view, split: state.settings.split, tab: state.tab, scroll: d.id === state.activeId ? svTop() : (d._scroll || 0) };
  d.view = d.view || {}; d.view.layout = L; d._scroll = L.scroll;
  const all = LS.get('pmap.layouts', {}); const map = {}; MAP_KEYS.forEach(k => { if (d.view[k] != null) map[k] = d.view[k]; });
  all[layoutKey(d)] = { ...L, map, t: Date.now() };
  const keys = Object.keys(all); if (keys.length > 80) keys.sort((a, b) => (all[a].t || 0) - (all[b].t || 0)).slice(0, keys.length - 80).forEach(k => delete all[k]);
  LS.set('pmap.layouts', all);
}
function restoreLayout(d) {
  if (!d) return; let L = d.view && d.view.layout;
  if (!L) { const r = LS.get('pmap.layouts', {})[layoutKey(d)]; if (r) { L = r; if (r.map && d.view && d.view.zoom == null) Object.assign(d.view, clone(r.map)); } }
  if (!L) return;
  if (['map', 'seq', 'split'].includes(L.view)) state.view = L.view;
  if (typeof L.split === 'number') state.settings.split = clamp(L.split, 0.2, 0.8);
  if (L.tab && L.tab !== state.tab) { state.tab = L.tab; $$('#sidetabs button').forEach(b => b.classList.toggle('on', b.dataset.tab === L.tab)); }
  if (typeof L.scroll === 'number') d._scroll = L.scroll;
}

/* ---------- drop veil ---------- */
function showDropVeil(e) {
  const n = e.dataTransfer?.items?.length || 0, doc = activeDoc();
  $('#dropTitle').textContent = n > 1 ? `Drop ${n} files to open them` : 'Drop the file to open it';
  $('#dropSub').textContent = doc ? `Sequences open in new tabs. Sanger traces (.ab1) are aligned to ${doc.name}.` : 'SnapGene .dna, GenBank, FASTA, EMBL, Sanger .ab1 traces or a pMap session';
  $('#dropCmp').hidden = !doc; $('#dropCmpSub').textContent = doc ? `Open the dropped sequence and compare it with ${doc.name}, base by base.` : '';
  $$('#dropveil .dropzone').forEach(z => z.classList.toggle('on', z.dataset.drop === 'open'));
  $('#dropveil').hidden = false;
}

/* ---------- keyboard cheat sheet (?) ---------- */
function cheatSheet() {
  const K = (...k) => k.map(x => `<kbd>${x}</kbd>`).join('+');
  const G = [
    ['Files', [[K('Ctrl', 'O'), 'Open files'], [K('Ctrl', 'S'), 'Save (over the opened file where the browser allows it)'], [K('Ctrl', 'Shift', 'S'), 'Save session'], ['Drop files', 'Open, add traces, or compare']]],
    ['Editing', [[K('Ctrl', 'Z'), 'Undo'], [K('Ctrl', 'Y'), 'Redo'], ['Undo ▾', 'Undo history: go back several steps'], [K('Ctrl', 'C') + ' ' + K('Ctrl', 'X') + ' ' + K('Ctrl', 'V'), 'Copy, cut, paste — in the sequence and on the map'], ['A C G T', 'Type bases at the cursor'], [K('Delete'), 'Delete the selection (feature, sequence or both)'], [K('F2'), 'Rename the file']]],
    ['Selecting', [[K('Ctrl', 'A'), 'Select everything'], [K('Shift') + '+click', 'Extend the selection'], [K('Shift') + '+arrows', 'Extend in the sequence view'], [K('Esc'), 'Clear the selection'], [K('Ctrl', 'G'), 'Go to a position']]],
    ['Finding', [[K('Ctrl', 'F'), 'Quick find: DNA, protein or name'], [K('Enter'), 'Next match'], [K('Shift', 'Enter'), 'Previous match']]],
    ['Map', [['Scroll', 'Zoom'], [K('+') + ' / ' + K('−'), 'Zoom in and out (also the buttons under Fit)'], [K('Shift') + '+scroll', 'Rotate (circular) or move (linear)'], ['Drag', 'Select on the ring or ruler, move elsewhere'], [K('F'), 'Fit the whole map'], ['Double-click', 'Edit a feature, primer or comment'], ['Right-click', 'Options for what is under the mouse'], ['Style', 'Labels, colors, GC and cutter tracks']]],
    ['Window', [[K('Ctrl', 'B'), 'Show or hide the side panel'], [K('Ctrl', 'M'), 'Small map floating over the sequence'], [K('Ctrl', 'K'), 'Command palette: type to find any command, feature, enzyme or position'], ['Splitter ◂ ▸', 'Hide the map or the sequence'], ['Drag the panel edge', 'Resize the side panel'], [K('?'), 'This sheet']]],
    ['Trace viewer', [[K('←') + ' ' + K('→'), 'Previous / next difference'], [K('Ctrl') + '+scroll', 'Zoom']]],
    ['Primer Forge', [[K('P'), 'Open Primer Forge: PCR and sequencing primers for the selection, Oligo Check'], [K('Esc'), 'Close it (when you are working in it)'], ['Title bar', 'Drag to move · double-click to fill the screen']]],
  ];
  openModal({ title: 'Keyboard shortcuts', cls: 'cheat', body: `<input type="search" id="cheatQ" placeholder="Search shortcuts, e.g. undo or rotate" aria-label="Search shortcuts">
    <div class="cheatgrid">${G.map(([g, rows]) => `<div class="cheatgrp"><h4>${g}</h4>${rows.map(([k, d]) => `<div class="cheatrow"><span>${k}</span><span>${d}</span></div>`).join('')}</div>`).join('')}</div>`,
    buttons: [{ label: 'Full help…', action: () => { closeModal(null); helpDialog(); return false; } }, { label: 'Close', primary: true, value: null }],
    onOpen: m => { const q = $('#cheatQ', m); q.oninput = () => { const t = q.value.toLowerCase().trim(); m.querySelectorAll('.cheatgrp').forEach(gp => { let any = false; gp.querySelectorAll('.cheatrow').forEach(r => { const hit = !t || r.textContent.toLowerCase().includes(t) || gp.querySelector('h4').textContent.toLowerCase().includes(t); r.classList.toggle('hide', !hit); any = any || hit; }); gp.hidden = !any; }); }; } });
}

/* ---------- export / print with a title block, legend and scale bar ---------- */
function composeExport(o) {
  const doc = activeDoc(); if (!doc) return null;
  const white = o.bg !== 'theme'; const r = exportMapSVG(white, o.what === 'view'); if (!r) return null;
  const ink = white ? '#1e2834' : THEME.ink, muted = white ? '#5f6b7d' : THEME.muted, bgc = o.bg === 'theme' ? THEME.bg : o.bg === 'white' ? '#ffffff' : 'none';
  let inner = r.svg.replace(/^<svg /, `<svg x="0" y="__Y__" `); if (o.bg === 'transparent') inner = inner.replace(/(<rect [^>]*?)fill="[^"]*"([^>]*data-kind="bg")/, '$1fill="none"$2');
  const W = r.W, pad = 24, n = doc.seq.length; let head = '', foot = '', headH = 0, footH = 0;
  if (o.title) {
    headH = o.subtitle ? 64 : 46;
    head = `<text x="${pad}" y="30" font-size="20" font-weight="700" fill="${ink}">${xmlEsc(doc.name)}</text><text x="${W - pad}" y="30" font-size="13" fill="${muted}" text-anchor="end">${fmt(n)} bp · ${doc.circular ? 'circular' : 'linear'}${o.date ? ' · ' + xmlEsc(new Date().toLocaleDateString()) : ''}</text>${o.subtitle ? `<text x="${pad}" y="52" font-size="13" fill="${muted}">${xmlEsc(o.subtitle)}</text>` : ''}`;
  }
  const items = [];
  if (o.legend) { // one entry per color; when a type comes in several colors, the entry names its features
    const fs = doc.features.filter(f => f.visible !== false && f.type !== 'source'), byCol = new Map(), colsOfType = {};
    fs.forEach(f => { const c = featColor(f); (byCol.get(c) || byCol.set(c, []).get(c)).push(f); (colsOfType[f.type] = colsOfType[f.type] || new Set()).add(c); });
    byCol.forEach((list, c) => { const types = [...new Set(list.map(f => f.type))]; const t = types.length === 1 && colsOfType[types[0]].size === 1 ? types[0] : `${types.join(', ')}: ${list.slice(0, 2).map(f => f.name).join(', ')}${list.length > 2 ? '…' : ''}`; items.push({ c, t }); });
    items.sort((a, b) => a.t.localeCompare(b.t)); }
  let x = pad, rowsY = [], lw = [];
  if (items.length) { footH = 26; let cx = pad, row = 0; items.slice(0, 24).forEach(it => { const w = 20 + textW(it.t, 12) + 18; if (cx + w > W - pad - 160) { cx = pad; row++; } lw.push({ ...it, x: cx, row }); cx += w; }); footH = 14 + (row + 1) * 20; }
  const v = mapView(doc), lin = v.mapType === 'linear';
  if (o.scale && lin) footH = Math.max(footH, 40);
  const H = headH + r.H + footH + (footH ? 6 : 0);
  if (lw.length) foot += lw.map(it => `<rect x="${it.x}" y="${headH + r.H + 10 + it.row * 20}" width="14" height="10" rx="2.5" fill="${it.c}" stroke="rgba(0,0,0,.25)" stroke-width=".6"/><text x="${it.x + 20}" y="${headH + r.H + 19 + it.row * 20}" font-size="12" fill="${muted}">${xmlEsc(it.t)}</text>`).join('');
  if (o.scale && lin) { // scale bar: bases per pixel of the exported linear map
    const span = o.what === 'view' ? v.lin[1] - v.lin[0] : n, pw = o.what === 'view' ? W - 72 - 44 : W - 88; const bpPx = span / pw; let L = niceStep(span * 0.12); const px = L / bpPx; const sx = W - pad - px, sy = headH + r.H + 18;
    foot += `<path d="M${sx},${sy - 4} V${sy + 4} M${sx},${sy} H${sx + px} M${sx + px},${sy - 4} V${sy + 4}" stroke="${ink}" stroke-width="1.4" fill="none"/><text x="${sx + px / 2}" y="${sy + 17}" font-size="12" fill="${muted}" text-anchor="middle">${L >= 1000 ? fmt(L / 1000) + ' kb' : fmt(L) + ' bp'}</text>`;
  }
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="Segoe UI, Arial, sans-serif">${bgc !== 'none' ? `<rect width="${W}" height="${H}" fill="${bgc}"/>` : ''}${head}${inner.replace('__Y__', headH)}${foot}</svg>`;
  return { svg, W, H };
}
function exportDialog() {
  const doc = activeDoc(); if (!doc) return toast('Open a sequence first.'); hideMenus();
  const o = state.expOpts || (state.expOpts = { what: 'whole', bg: 'white', title: true, subtitle: '', legend: true, scale: true, date: true, scaleX: 2 });
  const lin = mapView(doc).mapType === 'linear';
  const body = `<div class="expgrid"><div class="expprev" id="exPrev"><span class="small">Preparing preview…</span></div><div>
    <label class="field"><span>What to export</span><select id="exWhat"><option value="whole" ${o.what === 'whole' ? 'selected' : ''}>The whole map</option><option value="view" ${o.what === 'view' ? 'selected' : ''}>The current view (as zoomed)</option></select></label>
    <label class="field"><span>Background</span><select id="exBg"><option value="white" ${o.bg === 'white' ? 'selected' : ''}>White</option><option value="transparent" ${o.bg === 'transparent' ? 'selected' : ''}>Transparent (for slides and figures)</option><option value="theme" ${o.bg === 'theme' ? 'selected' : ''}>As on screen (${isDark() ? 'dark' : 'light'} theme)</option></select></label>
    <label class="row"><input type="checkbox" id="exTitle" ${o.title ? 'checked' : ''}> Title block (name, length, topology)</label>
    <label class="field" style="margin-top:4px"><span>Subtitle (optional)</span><input type="text" id="exSub" value="${esc(o.subtitle)}" placeholder="e.g. Figure 2 · lab name · construct notes"></label>
    <label class="row"><input type="checkbox" id="exDate" ${o.date ? 'checked' : ''}> Date in the title block</label>
    <label class="row"><input type="checkbox" id="exLeg" ${o.legend ? 'checked' : ''}> Legend of feature types</label>
    <label class="row" ${lin ? '' : 'title="A scale bar is drawn for linear maps"'}><input type="checkbox" id="exScale" ${o.scale ? 'checked' : ''} ${lin ? '' : 'disabled'}> Scale bar${lin ? '' : ' (linear maps)'}</label>
    <label class="field" style="margin-top:6px"><span>PNG resolution</span><select id="exRes">${[1, 2, 3, 4].map(k => `<option value="${k}" ${o.scaleX === k ? 'selected' : ''}>${k}× ${k === 2 ? '(screen, slides)' : k >= 3 ? '(print, posters)' : ''}</option>`).join('')}</select></label>
    <p class="small" id="exSize"></p></div></div>`;
  let cur = null; const refresh = m => { cur = composeExport(o); if (!cur) return; $('#exPrev', m).innerHTML = `<img alt="Preview of the exported map" src="data:image/svg+xml;charset=utf-8,${encodeURIComponent(cur.svg)}">`; $('#exSize', m).textContent = `${fmt(cur.W)} × ${fmt(cur.H)} px (PNG ${fmt(cur.W * o.scaleX)} × ${fmt(cur.H * o.scaleX)} px)`; };
  const base = safeName(doc.name) + (o.what === 'view' ? '_view' : '_map');
  openModal({ title: 'Export or print the map', wide: true, body,
    buttons: [{ label: 'Cancel', value: null }, { label: 'Print…', action: () => { printSVG(cur); return false; } }, { label: 'Save SVG', action: () => { download(safeName(doc.name) + (o.what === 'view' ? '_view' : '_map') + '.svg', cur.svg, 'image/svg+xml'); toast('Saved the map as SVG'); } }, { label: 'Save PNG', primary: true, action: () => { savePNG(cur, o.scaleX, safeName(doc.name) + (o.what === 'view' ? '_view' : '_map') + '.png'); } }],
    onOpen: m => {
      const bind = (id, k, f = x => x.value) => { const el = $('#' + id, m); el.oninput = el.onchange = () => { o[k] = f(el); refresh(m); }; };
      bind('exWhat', 'what'); bind('exBg', 'bg'); bind('exSub', 'subtitle'); bind('exRes', 'scaleX', x => +x.value);
      [['exTitle', 'title'], ['exDate', 'date'], ['exLeg', 'legend'], ['exScale', 'scale']].forEach(([id, k]) => bind(id, k, x => x.checked));
      refresh(m);
    } });
}
function savePNG(r, sc, name) {
  if (!r) return; const img = new Image();
  img.onload = () => { const c = document.createElement('canvas'); c.width = Math.round(r.W * sc); c.height = Math.round(r.H * sc); const cx = c.getContext('2d'); cx.scale(sc, sc); cx.drawImage(img, 0, 0); c.toBlob(b => { download(name, b); toast(`Saved ${name}`); }, 'image/png'); };
  img.onerror = () => toast('PNG export failed; try SVG.', true); img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(r.svg);
}
function printSVG(r) {
  if (!r) return; const f = document.createElement('iframe'); f.style.cssText = 'position:fixed;right:0;bottom:0;width:0;height:0;border:0'; document.body.appendChild(f);
  const d = f.contentDocument; d.open(); d.write(`<!doctype html><html><head><meta charset="utf-8"><title>${esc(activeDoc()?.name || 'pMap')}</title><style>@page{margin:12mm}html,body{margin:0}svg{width:100%;height:auto;max-height:95vh;display:block}</style></head><body>${r.svg}</body></html>`); d.close();
  setTimeout(() => { try { f.contentWindow.focus(); f.contentWindow.print(); } catch (e) { toast('Printing is blocked in this browser. Save as PDF from the PNG or SVG instead.', true); } setTimeout(() => f.remove(), 60000); }, 250);
}

/* ---------- empty states with actions ---------- */
function emptyHTML(icon, title, text, buttons = []) {
  return `<div class="empty act"><span class="eico">${icon}</span><b>${title}</b><span>${text}</span>${buttons.length ? `<div class="row">${buttons.map(([id, l, pri]) => `<button class="btn sm ${pri ? 'primary' : ''}" data-ea="${id}">${l}</button>`).join('')}</div>` : ''}</div>`;
}
const EICO = {
  feat: '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"><path d="M3 7h13l5 5-5 5H3z"/></svg>',
  primer: '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"><path d="M3 8h15l-3-3M21 16H6l3 3"/></svg>',
  find: '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="1.8"><circle cx="10.5" cy="10.5" r="6"/><path d="M15 15l5 5"/></svg>',
  note: '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"><path d="M4 20h4L19 9l-4-4L4 16z"/></svg>',
  file: '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"><path d="M6 3h8l4 4v14H6z"/><path d="M14 3v4h4"/></svg>',
  enz: '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round"><path d="M5 9v5h7v5h7"/></svg>',
  orf: '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"><path d="M3 12h15M15 8l4 4-4 4"/></svg>',
};

/* ---------- init ---------- */
function initUI() {
  $('#btnStyle').addEventListener('click', e => { e.stopPropagation(); toggleStylePop(); });
  document.addEventListener('pointerdown', e => { const p = $('#stylePop'); if (!p.hidden && !e.target.closest('#stylePop,#btnStyle')) toggleStylePop(false); });
  $('#btnGibson').onclick = () => assemblyDialog();
  $('#btnPalette').onclick = () => commandPalette();
  $('#btnCloning').onclick = () => cloningDialog();
  $('#btnPF').onclick = () => pfOpen();
  initMini();
  $('#btnZoomIn').onclick = () => mapZoom(1.35); $('#btnZoomOut').onclick = () => mapZoom(1 / 1.35);
  $('#zoomLvl').onclick = fitMap; $('#zoomLvl').title = 'Zoom level · click to fit the whole map (F)';
  // side panel width: drag its left edge; double-click hides it
  const grip = $('#sideGrip');
  grip.addEventListener('pointerdown', e => { if (e.button !== 0) return; grip.setPointerCapture(e.pointerId); grip.classList.add('drag'); document.body.classList.add('resizing');
    const mv = ev => { const w = clamp(innerWidth - ev.clientX, 260, Math.max(280, Math.min(760, innerWidth * 0.55))); state.settings.sideW = Math.round(w); document.documentElement.style.setProperty('--sidew', w + 'px'); SV.key = ''; renderViews(); };
    const up = () => { grip.removeEventListener('pointermove', mv); grip.removeEventListener('pointerup', up); grip.classList.remove('drag'); document.body.classList.remove('resizing'); saveSettings(); renderSide(); };
    grip.addEventListener('pointermove', mv); grip.addEventListener('pointerup', up); });
  grip.addEventListener('dblclick', () => togglePanel());
  // right-click on a file tab
  $('#doctabs').addEventListener('contextmenu', e => {
    const t = e.target.closest('.doctab[data-id]'); if (!t) return; const d = state.docs.find(x => x.id === t.dataset.id); if (!d) return;
    if (d.id !== state.activeId) setActive(d.id);
    openCtx(e, [['Rename…', () => menuAction('rename'), { key: 'F2' }], ['Duplicate', () => { const c = deserializeDoc(serializeDoc(d)); c.name = d.name + ' copy'; c.view = {}; addDocs([c]); }], '-', ['Save as SnapGene (.dna)', () => menuAction('saveDNA')], ['Save as GenBank', () => menuAction('saveGB'), { key: 'Ctrl+S' }], ['Save as FASTA', () => menuAction('saveFASTA')], '-',
      ['Compare with…', () => compareDialog(d)], ['Plan an assembly into this vector…', () => assemblyDialog()], '-', ['Close', () => closeDoc(d.id)], ['Close other files', async () => { for (const o of state.docs.filter(x => x !== d)) await closeDoc(o.id); }, { disabled: state.docs.length < 2 }]]);
  });
  // right-click in the side panel lists
  $('#sidebody').addEventListener('contextmenu', e => {
    const doc = activeDoc(); if (!doc) return; const it = e.target.closest('[data-item],[data-trace],label.item');
    if (!it) return;
    if (state.tab === 'features' && it.dataset.item) { const f = doc.features.find(x => x.id === it.dataset.item); if (!f) return; const cds = f.type === 'CDS' || f.translate;
      openCtx(e, [{ head: f.name }, ['Select on the map', () => setSel(doc, { start: f.start, len: f.len }, 'panel')], ['Edit feature…', () => editFeatureDialog(doc, f)], [cds ? 'Protein view…' : 'Translate', () => showTranslation(doc, f)], ['Copy sequence', () => copyText(featSeq(doc, f), 'Copied feature sequence')], ['Design primers to amplify it…', () => pfOpen('pcr', { load: true, sel: { start: f.start, len: f.len } })], ['Sequencing primers for it…', () => pfOpen('seq', { load: true, sel: { start: f.start, len: f.len } })], ['Change color…', () => quickColor(e, f.color, col => { pushUndo(doc, 'Feature color'); f.color = col; afterEdit(); })],
        [f.visible === false ? 'Show on the map' : 'Hide on the map', () => { f.visible = f.visible === false; if (f.visible) f.userShown = true; SV.key = ''; doc.dirty = true; renderAll(); }], ['Add to the feature library', () => { importLibraryEntries([{ name: f.name, type: f.type, seq: featSeq(doc, f), color: f.color, notes: f.notes }]); toast(`Added ${f.name} to the library`); }], '-', ['Delete feature or its DNA…', () => { setSel(doc, { start: f.start, len: f.len }, 'panel'); deleteDialog(doc, f); }]]); return; }
    if (state.tab === 'primers' && it.dataset.item) { const p = doc.primers.find(x => x.id === it.dataset.item); if (!p) return; const s0 = primerSites(doc, p.seq)[0];
      openCtx(e, [{ head: p.name }, ['Select binding site', () => s0 && setSel(doc, { start: s0.start, len: s0.len }, 'panel'), { disabled: !s0 }], ['Edit primer…', () => editPrimerDialog(doc, p)], ['Copy sequence', () => copyText(p.seq, 'Primer sequence copied')], ['Copy as FASTA', () => copyText(`>${p.name}\n${p.seq}\n`, 'Primer copied as FASTA')], '-', ['Delete primer', () => { pushUndo(doc, 'Delete primer'); doc.primers = doc.primers.filter(x => x !== p); afterEdit(`Deleted primer ${p.name}`); }]]); return; }
    if (state.tab === 'traces' && it.dataset.trace) { const t = (doc.traces || []).find(x => x.id === it.dataset.trace); if (!t) return;
      openCtx(e, [{ head: t.name }, ['View trace', () => openTraceViewer(doc, t)], ['Mutations and differences…', () => variantsDialog(doc)], ['Open read as a new sequence', () => addDocs([docFromTrace({ ...clone(t), id: uid() })])], ['Save read as FASTQ', () => saveRead(t, 'fastq')], '-', ['Remove trace', () => removeTrace(doc, t)]]); return; }
    if (state.tab === 'enzymes') { const c = it.querySelector('[data-enz]'); if (!c) return; const nm = c.dataset.enz, z = ENZ_BY_NAME[nm], k = findEnzymeSites(doc)[nm].length;
      openCtx(e, [{ head: `${nm} · ${z.site}` }, [`Show only ${nm} on the map`, () => { doc.enzymes = [nm]; state.settings.enzFilter = 'chosen'; state.settings.show.enzymes = true; saveSettings(); syncShowMenu(); SV.key = ''; renderAll(); }, { disabled: !k }], [`Select the first ${nm} site`, () => { const s = findEnzymeSites(doc)[nm][0]; setSel(doc, { start: s.pos, len: z.site.length }, 'panel'); }, { disabled: !k }], ['Copy recognition site', () => copyText(z.site, `Copied ${z.site}`)]]); return; }
  });
  // right-click on the toolbar: icons, labels or both
  const tbMenu = e => { if (e.target.closest('input,select,textarea,.menu')) return; const S = state.settings, cur = S.toolbarStyle || 'auto', set = v => { S.toolbarStyle = v; saveSettings(); applySettings(); };
    openCtx(e, [{ head: 'Toolbar buttons' }, ...[['auto', 'Auto (labels when there is room)'], ['both', 'Icons and labels'], ['icons', 'Icons only'], ['labels', 'Labels only']].map(([k, l]) => [(cur === k ? '● ' : '○ ') + l, () => set(k)]), '-', ['More in Settings…', () => settingsDialog('appearance')]]); };
  $('#toolbar').addEventListener('contextmenu', tbMenu); $('.topactions').addEventListener('contextmenu', tbMenu);
  window.addEventListener('resize', () => { document.documentElement.style.setProperty('--sidew', clamp(+state.settings.sideW || 360, 260, Math.max(280, innerWidth * 0.5)) + 'px'); });
}

/* ---------- the small map: a map that floats over the sequence ---------- */
let MINIGEO = null, _miniRaf = 0;
const miniOn = () => !!state.settings.miniMap;
function scheduleMiniRender() { if (_miniRaf) return; _miniRaf = requestAnimationFrame(() => { _miniRaf = 0; renderMini(); }); }
function renderMini() {
  const box = $('#miniMap'), doc = activeDoc(), on = miniOn() && doc && doc.seq.length > 0;
  $('#btnMini').setAttribute('aria-pressed', String(!!miniOn())); $('#btnMini').classList.toggle('on', !!miniOn());
  box.hidden = !on; if (!on) return;
  placeMini();
  const svg = $('#miniSvg'), W = Math.max(60, svg.clientWidth), H = Math.max(60, svg.clientHeight);
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.setAttribute('width', W); svg.setAttribute('height', H);
  readTheme();
  const v = mapView(doc), keep = MAPGEO;
  const shape = doc.circular && state.settings.miniShape !== 'linear' ? 'circular' : 'linear';
  svg.innerHTML = shape === 'circular' ? circularSVG(doc, W, H, { ...v, mapType: 'circular', zoom: 1, panX: 0, panY: 0 }, { mini: true })
    : linearSVG(doc, W, H, { ...v, lin: [0, doc.seq.length] }, { mini: true, full: true });
  MINIGEO = MAPGEO; MAPGEO = keep;
  $('#miniTitle').textContent = doc.name;
  const sh = $('#miniShape'); sh.textContent = shape === 'circular' ? '◯' : '▭'; sh.disabled = !doc.circular;
  sh.title = doc.circular ? (shape === 'circular' ? 'Show the small map as a line' : 'Show the small map as a circle') : 'Linear sequences are drawn as a line';
}
function placeMini() {
  const box = $('#miniMap'), vw = $('#views').getBoundingClientRect(); if (!vw.width) return;
  const S = state.settings, w = clamp(S.miniW || 280, 170, Math.max(170, vw.width - 20)), h = clamp(S.miniH || 280, 150, Math.max(150, vw.height - 20));
  box.style.width = w + 'px'; box.style.height = h + 'px';
  const p = S.miniPos || { x: vw.width - w - 26, y: 12 };
  box.style.left = clamp(p.x, 0, Math.max(0, vw.width - w)) + 'px'; box.style.top = clamp(p.y, 0, Math.max(0, vw.height - h)) + 'px'; box.style.right = 'auto';
}
function toggleMini(on) {
  state.settings.miniMap = on == null ? !state.settings.miniMap : on; saveSettings(); renderMini();
  if (state.settings.miniMap) toast('Small map shown. Drag its title bar to move it, the corner to resize it, × to close it.');
}
function miniBaseAt(e) {
  const g = MINIGEO; if (!g) return null; const rc = $('#miniSvg').getBoundingClientRect(); const x = e.clientX - rc.left, y = e.clientY - rc.top;
  if (g.type === 'circular') { const a = mod(Math.atan2(y - g.cy, x - g.cx) + Math.PI / 2 - g.rot, 2 * Math.PI); return mod(Math.round(a / (2 * Math.PI) * g.n), g.n); }
  return clamp(Math.round(g.v0 + (x - g.left) / g.pw * (g.v1 - g.v0)), 0, g.n - 1);
}
function initMini() {
  $('#btnMini').onclick = () => toggleMini();
  $('#miniClose').onclick = () => toggleMini(false);
  $('#miniShape').onclick = () => { state.settings.miniShape = state.settings.miniShape === 'linear' ? 'circular' : 'linear'; saveSettings(); renderMini(); };
  $('#miniBig').onclick = () => { const d = activeDoc(); if (!d) return; const shape = d.circular && state.settings.miniShape !== 'linear' ? 'circular' : 'linear'; mapView(d).mapType = shape; if (state.view === 'seq') state.view = 'split'; renderAll(); };
  // click or drag inside the small map: go there in the sequence and in the main map
  const svg = $('#miniSvg'); let jump = false;
  const go = e => { const d = activeDoc(), p = miniBaseAt(e); if (!d || p == null) return; setSel(d, { start: p, len: 0 }, 'panel'); };
  svg.addEventListener('pointerdown', e => { if (e.button) return; jump = true; try { svg.setPointerCapture(e.pointerId); } catch (err) { } go(e); });
  svg.addEventListener('pointermove', e => { if (jump) go(e); });
  svg.addEventListener('pointerup', () => { jump = false; });
  svg.addEventListener('dblclick', () => $('#miniBig').click());
  // move it by its title bar, resize it by the corner
  const drag = (el, onMove, cls) => el.addEventListener('pointerdown', e => {
    if (e.button || e.target.closest('.minibtn')) return; e.preventDefault(); try { el.setPointerCapture(e.pointerId); } catch (err) { } el.classList.add(cls); document.body.classList.add('minidrag');
    const box = $('#miniMap'), st = { x: e.clientX, y: e.clientY, l: box.offsetLeft, t: box.offsetTop, w: box.offsetWidth, h: box.offsetHeight };
    const mv = ev => onMove(ev, st); const up = () => { el.removeEventListener('pointermove', mv); el.removeEventListener('pointerup', up); el.classList.remove(cls); document.body.classList.remove('minidrag'); saveSettings(); renderMini(); };
    el.addEventListener('pointermove', mv); el.addEventListener('pointerup', up);
  });
  drag($('#miniHd'), (ev, st) => { state.settings.miniPos = { x: st.l + ev.clientX - st.x, y: st.t + ev.clientY - st.y }; placeMini(); }, 'drag');
  drag($('#miniGrip'), (ev, st) => { state.settings.miniW = st.w + ev.clientX - st.x; state.settings.miniH = st.h + ev.clientY - st.y; placeMini(); scheduleMiniRender(); }, 'drag');
  new ResizeObserver(() => { if (miniOn()) { placeMini(); scheduleMiniRender(); } }).observe($('#views'));
}
