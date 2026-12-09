/* ============================================================
   APP: state, documents, selection, editing actions, files,
   sessions, menus, modal, toasts, keyboard, theme
   ============================================================ */
const LS = { get(k, d) { try { const v = localStorage.getItem(k); return v == null ? d : JSON.parse(v); } catch (e) { return d; } }, set(k, v) { try { localStorage.setItem(k, JSON.stringify(v)); return true; } catch (e) { return false; } }, del(k) { try { localStorage.removeItem(k); } catch (e) { } } };
(function migrateStorage() { // keep settings, library and autosave from the earlier "Vectra" name
  for (const k of ['settings', 'theme', 'autosave', 'library']) { try { if (localStorage.getItem('pmap.' + k) == null && localStorage.getItem('vectra.' + k) != null) localStorage.setItem('pmap.' + k, localStorage.getItem('vectra.' + k)); } catch (e) { } }
})();
const DEFAULT_SETTINGS = { show: { features: true, primers: true, enzymes: true, orfs: false, comments: true, traces: true }, comp: true, trans: true, frames: false, aa3: false, group: true, enzFilter: 'unique6', minAnneal: 15, orfMin: 100, tm: { ...TM_DEFAULTS }, lock: false, split: 0.5,
  theme: 'system', uiFont: 13, seqFont: 13, mapFont: 10.5, featThick: 18, minFeat: 8, enzPos: true, boldUnique: true, bpr: 0, panel: true,
  labelStyle: 'auto', autoDetect: true, colorScheme: 'soft', colorMode: 'file', customColors: {}, chrom: true, traceH: 46, trimQ: 'yellow', readLabels: 'hover', readMap: 'both', featPos: 'on',
  labLayout: 'columns', featStyle: 'shaded', thickByType: false, gcRing: false, heatStrip: false, cbSafe: false, sideW: 360,
  lineGap: 0, satBoost: 1.35, toolbarStyle: 'auto', miniMap: false, miniShape: 'circular', miniW: 280, miniH: 280, miniPos: null };
const state = {
  docs: [], activeId: null, view: 'split', tab: 'features',
  settings: Object.assign(clone(DEFAULT_SETTINGS), LS.get('pmap.settings', {})),
  hoverPos: null, hoverSrc: null, clip: null, library: [], focus: {}, checked: { features: new Set(), primers: new Set() },
  digest: { lanes: [], ladder: '1 kb Plus' }, find: { q: '', mode: 'dna', mm: 0, indels: false, res: [] }
};
state.settings.show = Object.assign({}, DEFAULT_SETTINGS.show, state.settings.show);
state.settings.tm = Object.assign({}, TM_DEFAULTS, state.settings.tm);
if (!LS.get('pmap.settings', null) && LS.get('pmap.theme', null)) state.settings.theme = LS.get('pmap.theme', 'system');
const saveSettings = () => LS.set('pmap.settings', state.settings);
const activeDoc = () => state.docs.find(d => d.id === state.activeId) || null;
const isLocked = () => state.settings.lock;
const lockedMsg = () => toast('The sequence is locked. Untick "Lock sequence" in the toolbar to edit.');

/* ---------- documents ---------- */
function addDocs(docs, quiet) {
  if (docs.length && activeDoc()) saveLayout(activeDoc());
  docs.forEach(d => { d.view = d.view || {}; state.docs.push(d); });
  if (docs.length) { state.activeId = docs[docs.length - 1].id; activeDoc()._sel = activeDoc()._sel || { start: 0, len: 0 }; restoreLayout(activeDoc()); }
  SV.key = ''; renderAll(); scheduleAutosave();
  docs.forEach(d => setTimeout(() => rememberDoc(d), 40)); // keep a copy for "Recent files"
  docs.forEach(d => setTimeout(() => autoDetectOnOpen(d), 200)); // common features, found in a background worker
  if (!quiet && docs.length) toast(docs.length === 1 ? `Opened ${docs[0].name} (${fmt(docs[0].seq.length)} bp)` : `Opened ${docs.length} sequences`);
}
function setActive(id) { const prev = activeDoc(); if (prev && prev.id !== id) { prev._scroll = svTop(); saveLayout(prev); } state.activeId = id; state.checked.features.clear(); state.checked.primers.clear(); restoreLayout(activeDoc()); SV.key = ''; renderAll(); svSetTop(activeDoc()?._scroll || 0); renderSeq(); }
async function closeDoc(id) {
  const d = state.docs.find(x => x.id === id); if (!d) return;
  if (d.dirty) { const ok = await confirmBox(`Close “${esc(d.name)}”? Unsaved changes will be lost (they are kept in the autosave until you close all files).`, 'Close file'); if (!ok) return; }
  if ((d._mod || 0) !== d._rmod) rememberDoc(d);
  const i = state.docs.indexOf(d); state.docs.splice(i, 1);
  if (state.activeId === id) state.activeId = state.docs[Math.min(i, state.docs.length - 1)]?.id || null;
  SV.key = ''; renderAll(); scheduleAutosave();
}
function renderTabs() {
  const el = $('#doctabs');
  el.innerHTML = state.docs.map(d => `<div class="doctab ${d.id === state.activeId ? 'on' : ''}" data-id="${d.id}" title="${esc(d.name)} · ${fmt(d.seq.length)} bp · ${d.circular ? 'circular' : 'linear'}">${d.dirty ? '<span class="dot" title="Unsaved changes"></span>' : ''}<span class="nm">${esc(d.name)}</span><button class="x" data-close="${d.id}" aria-label="Close ${esc(d.name)}">×</button></div>`).join('')
    + (!activeDoc() && state.docs.length ? `<div class="doctab on hometab" title="Home screen: open, import or create a sequence"><span class="nm">New tab</span><button class="x" data-closehome="1" aria-label="Close the new tab">×</button></div>` : '')
    + (state.docs.length ? `<button class="newtab" id="btnNewTab" title="New tab: open, import or create a sequence" aria-label="New tab">+</button>` : '');
}
function openHomeTab() { if (activeDoc()) { state.prevActive = state.activeId; const d = activeDoc(); d._scroll = svTop(); saveLayout(d); } state.activeId = null; SV.key = ''; renderAll(); }
function closeHomeTab() { const d = state.docs.find(x => x.id === state.prevActive) || state.docs[state.docs.length - 1]; if (d) setActive(d.id); }
function renderAll() {
  const doc = activeDoc();
  renderTabs();
  document.body.classList.toggle('is-home', !doc); document.body.classList.toggle('nodocs', !state.docs.length);
  $('#welcome').hidden = !!doc; if (!doc) renderRecent();
  $('#main').classList.toggle('noside', !state.settings.panel);
  $('#btnPanel').setAttribute('aria-pressed', String(!!state.settings.panel));
  $('#views').className = 'views v-' + state.view;
  $$('#viewSeg button').forEach(b => b.classList.toggle('on', b.dataset.view === state.view));
  $('#edgeL').hidden = !doc || state.view !== 'seq'; $('#edgeR').hidden = !doc || state.view !== 'map';
  document.documentElement.style.setProperty('--sidew', clamp(+state.settings.sideW || 360, 260, Math.max(280, innerWidth * 0.5)) + 'px');
  $('#optLock').checked = !!state.settings.lock;
  applySplit();
  renderMap(); renderSeq(); renderSide(); updateStatus(); renderMini();
  $('#btnUndo').disabled = !doc || !doc._undo.length; $('#btnRedo').disabled = !doc || !doc._redo.length; $('#btnHist').disabled = !doc || !(doc._undo.length || doc._redo.length);
  pfAfterRender();
}
let _rafAll = 0;
function renderViews() { if (_rafAll) return; _rafAll = requestAnimationFrame(() => { _rafAll = 0; renderMap(); renderSeq(); }); }

/* ---------- selection ---------- */
function setSel(doc, sel, src) {
  const n = doc.seq.length; sel.start = n ? mod(sel.start, n + (sel.len === 0 ? 1 : 0)) : 0; if (sel.len === 0 && sel.start > n) sel.start = n;
  doc._sel = sel; renderViews(); updateStatus(); pfAfterRender();
  if (src === 'map' || src === 'panel') scrollSeqTo(sel.start);
  if (src === 'panel') { const v = mapView(doc); if (v.mapType === 'linear' && n) linEnsureVisible(doc, sel.start, Math.max(1, sel.len)); }
}
function selOrAll(doc) { return doc._sel && doc._sel.len ? doc._sel : { start: 0, len: doc.seq.length }; }

/* ---------- editing ---------- */
function afterEdit(label) {
  const doc = activeDoc(); if (doc) { doc.dirty = true; doc._mod = (doc._mod || 0) + 1; } SV.key = ''; doc && (doc._hits = null);
  renderAll(); scheduleAutosave(); if (label) toast(label);
}
function insertAtSelection(text, label = 'Insert', ann) {
  const doc = activeDoc(); if (!doc) return; if (isLocked()) return lockedMsg();
  const s = cleanSeq(text); if (!s) return;
  let p = doc._sel ? doc._sel.start : 0;
  const lt = doc._lastType; const merge = label === 'Type' && lt && Date.now() - lt.t < 2000 && lt.pos === p && !(doc._sel && doc._sel.len) && doc._undo.length && doc._undo[doc._undo.length - 1].label === 'Type';
  if (!merge) pushUndo(doc, label); else doc._redo = [];
  if (doc._sel && doc._sel.len) p = applyDelete(doc, doc._sel);
  applyInsert(doc, p, s, ann);
  doc._lastType = label === 'Type' ? { t: Date.now(), pos: p + s.length } : null;
  setSel(doc, { start: p + s.length, len: 0 }, 'seq'); afterEdit(); scrollSeqTo(p + s.length, false);
}
function deleteSelection() {
  const doc = activeDoc(); if (!doc || !doc._sel || !doc._sel.len) return; if (isLocked()) return lockedMsg();
  const L = doc._sel.len; pushUndo(doc, 'Delete'); const p = applyDelete(doc, doc._sel); setSel(doc, { start: p, len: 0 }, 'seq'); afterEdit(`Deleted ${fmt(L)} bp`);
}
function pasteText(t) {
  const doc = activeDoc(); if (!doc) return;
  const raw = t.trim();
  if (/^(LOCUS|>|ID\s)/.test(raw)) { try { const r = parseText(raw, 'pasted'); if (r.docs) { addDocs(r.docs); return; } } catch (e) { } }
  const s = cleanSeq(raw); const letters = raw.replace(/[\s\d\/]/g, '').length;
  if (!s || s.length < letters * 0.9) return toast('The clipboard text is not a DNA sequence.', true);
  const ann = state.clip && state.clip.text === s ? state.clip.ann : null;
  insertAtSelection(s, 'Paste', ann);
  toast(`Pasted ${fmt(s.length)} bp${ann && ann.features.length ? ` with ${ann.features.length} feature(s)` : ''}`);
}
function doUndo() { const d = activeDoc(); if (!d) return; const l = undo(d); if (l) { d.dirty = true; afterEdit('Undid: ' + l); } }
function doRedo() { const d = activeDoc(); if (!d) return; const l = redo(d); if (l) { d.dirty = true; afterEdit('Redid: ' + l); } }

/* ---------- status, hover, tooltip ---------- */
function featuresAt(doc, pos) { return doc.features.filter(f => f.visible !== false && inRange(pos, f, doc.seq.length)); }
function updateStatus() {
  const doc = activeDoc(); updateSelBar();
  if (!doc) { $('#stDoc').textContent = 'No file open'; $('#stHover').textContent = ''; $('#stSel').textContent = ''; return; }
  const n = doc.seq.length;
  $('#stDoc').innerHTML = `<b>${esc(doc.name)}</b> · ${fmt(n)} bp · ${doc.circular ? 'circular' : 'linear'}`;
  if (state.hoverPos != null && state.hoverPos < n) {
    const p = state.hoverPos; const fs = featuresAt(doc, p).map(f => f.name).slice(0, 3).join(', ');
    $('#stHover').innerHTML = `Position <b>${fmt(p + 1)}</b> · ${doc.seq[p]}${fs ? ' · ' + esc(fs) : ''}`;
  } else $('#stHover').textContent = '';
  const s = doc._sel;
  if (s && s.len) { const sq = subseq(doc, s.start, Math.min(s.len, 200000)); $('#stSel').innerHTML = `Selected <b>${fmtRange(s, n)}</b> (${fmt(s.len)} bp) · GC ${gcPct(sq).toFixed(1)}%${s.len <= 60 && s.len >= 8 ? ` · Tm ${tmNN(sq, state.settings.tm).toFixed(1)} °C` : ''}`; }
  else if (s) $('#stSel').innerHTML = `Cursor after <b>${fmt(s.start)}</b>`; else $('#stSel').textContent = '';
}
function showHoverInfo(doc, pos, el, e, h) {
  updateStatus(); let tip = '';
  const n = doc.seq.length;
  const kind = el?.dataset.kind || h?.kind; const id = el?.dataset.id;
  if (kind === 'feature') { const f = h?.item || doc.features.find(x => x.id === id); if (f) tip = `${f.name}\n${f.type} · ${fmtRange(f, n)} · ${fmt(f.len)} bp${f.strand === 1 ? ' · forward' : f.strand === -1 ? ' · reverse' : ''}${f.type === 'CDS' && f.len >= 6 ? ` · ${(() => { const ps = proteinOf(doc, f); return `${fmt(ps.prot.length)} aa · ${(proteinStats(ps.prot).mw / 1000).toFixed(1)} kDa`; })()}` : ''}${f.notes ? '\n' + f.notes.slice(0, 160) : ''}`; }
  else if (kind === 'primer') { const p = h?.item || doc.primers.find(x => x.id === id); if (p) { const st = primerStats(p.seq, state.settings.tm); tip = `${p.name} (${p.seq.length} nt)\n${p.seq}\nTm ${st.tm.toFixed(1)} °C · GC ${st.gc.toFixed(0)}%`; } }
  else if (kind === 'enzyme') { const nm = h ? h.item.enz : id.split(':')[0]; const s = h ? h.item : null; const z = ENZ_BY_NAME[nm]; const k = findEnzymeSites(doc)[nm].length; tip = `${nm}  ${z.site}\n${k === 1 ? 'Unique cutter' : k + ' sites'}${s ? ' · cuts after ' + fmt(s.cut) : ''} · ${z.overhang === 0 ? 'blunt' : z.overhang > 0 ? z.overhang + '-nt 3′ overhang' : -z.overhang + '-nt 5′ overhang'}`; }
  else if (kind === 'comment') { const c = h?.item || doc.comments.find(x => x.id === id); if (c) tip = `Comment at ${fmt(c.pos + 1)}\n${c.text}`; }
  else if (kind === 'trans' && h) { const f = h.item, cp = cdsPhase(f); const d = (f.strand === -1 ? mod(f.start + f.len - 1 - h.idx, n) : mod(h.idx - f.start, n)) - cp; if (d >= 0) { const k = Math.floor(d / 3); let c = subseq(doc, f.strand === -1 ? f.start + f.len - cp - 3 * k - 3 : f.start + cp + 3 * k, 3); if (f.strand === -1) c = revcomp(c); const aa = codonAA(c); tip = `${f.name}: ${AA3[aa] || aa}${k + 1} (codon ${c})`; } }
  else if (kind === 'read') {
    const t = h ? h.item.t : (doc.traces || []).find(x => x.id === id); const a = t && alignTrace(doc, t);
    if (t && a && !a.fail) {
      tip = `${t.name} · ${a.strand === 1 ? 'forward' : 'reverse'} read\nAligned ${fmtRange(a, n)} · ${(a.identity * 100).toFixed(1)}% identity · ${a.sure ? a.sure + ' difference(s)' : 'no differences'}`;
      if (h) { const o = mod(pos - a.start, n), b = a.refRead[o]; const D = trData(t); tip += b >= 0 ? `\nRead base ${fmt(b + 1)}: ${a.strand === 1 ? t.seq[b] : COMP[t.seq[b]]} · QV ${D.qual[b]} · reference ${fmt(pos + 1)}: ${doc.seq[pos]}` : `\nReference base ${doc.seq[pos]} at ${fmt(pos + 1)} is missing from the read`; tip += '\nDouble-click to open the trace'; }
    }
  }
  else if (kind === 'coverage' || kind === 'cons') {
    const S = traceSummary(doc);
    if (id === 'sum') tip = `${S.reads.length} read(s) · both strands ${(100 * S.cnt[COV.BOTH] / n).toFixed(0)}% · one strand ${(100 * S.cnt[COV.ONE] / n).toFixed(0)}% · not covered ${(100 * S.cnt[COV.NONE] / n).toFixed(0)}%\n${S.sure ? S.sure + ' confirmed difference(s)' : 'No confirmed differences'}\nClick to open the Traces panel`;
    else { tip = covHover(doc, pos); if (kind === 'coverage') tip += '\nClick to select this stretch'; else tip += '\nDouble-click to open the best trace here'; }
  }
  else if (kind === 'heat') tip = heatTip(doc, pos) + '\nOrange: many unique cutters close together';
  else if (kind === 'gc') { const w = gcWin(n); tip = `GC ${(gcIn(doc, pos - w / 2, pos + w / 2) * 100).toFixed(1)}% in ${fmt(w)} bp around ${fmt(pos + 1)} · average ${(gcIn(doc, 0, n) * 100).toFixed(1)}%`; }
  else if (kind === 'orf') { const o = findORFs(doc, state.settings.orfMin)[+el.dataset.i]; if (o) tip = `ORF ${fmtRange(o, n)} · ${fmt(o.len / 3 - 1)} aa · ${o.strand === 1 ? 'forward' : 'reverse'}`; }
  if (tip) showTip(tip, e.clientX, e.clientY); else hideTip();
}
function showTip(t, x, y) { const el = $('#tooltip'); el.textContent = t; el.hidden = false; const w = el.offsetWidth, h = el.offsetHeight; el.style.left = Math.min(x + 14, innerWidth - w - 8) + 'px'; el.style.top = Math.min(y + 16, innerHeight - h - 8) + 'px'; }
function hideTip() { $('#tooltip').hidden = true; }
function toast(msg, err, action) { // action: { label, fn } adds a button (for example Undo)
  const el = document.createElement('div'); el.className = 'toast' + (err ? ' err' : '') + (action ? ' act' : '');
  const sp = document.createElement('span'); sp.textContent = msg; el.appendChild(sp);
  if (action) { const b = document.createElement('button'); b.className = 'toastbtn'; b.textContent = action.label; b.onclick = () => { el.remove(); action.fn(); }; el.appendChild(b); }
  $('#toasts').appendChild(el); setTimeout(() => el.remove(), action ? 8000 : err ? 5200 : 2600); $('#stMsg').textContent = msg;
}

/* ---------- modal ---------- */
let _modalResolve = null;
function openModal({ title, body, buttons = [{ label: 'Close', value: null }], wide, onOpen, cls }) {
  const m = $('#modal'); m.className = 'modal' + (wide ? ' wide' : '') + (cls ? ' ' + cls : '');
  m.innerHTML = `<header>${title}</header><div class="mbody">${body}</div><footer>${buttons.map((b, i) => `<button class="btn ${b.primary ? 'primary' : ''} ${b.danger ? 'danger' : ''}" data-i="${i}">${b.label}</button>`).join('')}</footer>`;
  $('#modalback').hidden = false;
  return new Promise(res => {
    _modalResolve = res;
    m.querySelectorAll('footer button').forEach(btn => btn.onclick = async () => {
      const b = buttons[+btn.dataset.i]; if (b.action) { const r = await b.action(m); if (r === false) return; }
      closeModal(b.value === undefined ? true : b.value);
    });
    onOpen && onOpen(m);
    const first = m.querySelector('input:not([type=checkbox]):not([type=color]),textarea,select'); if (first) setTimeout(() => first.focus(), 30);
  });
}
function closeModal(v) { $('#modalback').hidden = true; $('#modal').innerHTML = ''; const r = _modalResolve; _modalResolve = null; r && r(v); }
function confirmBox(msg, okLabel = 'OK') { return openModal({ title: 'Please confirm', body: `<p>${msg}</p>`, buttons: [{ label: 'Cancel', value: false }, { label: okLabel, primary: true, value: true }] }); }

/* ---------- deleting a feature or a region from the map ---------- */
const fInside = (f, r, n) => mod(f.start - r.start, n) + f.len <= r.len;
const fOverlaps = (f, r, n) => rangeParts(f, n).some(([a, b]) => rangeParts(r, n).some(([c, d]) => a < d && c < b));
async function deleteDialog(doc, feat) {
  const n = doc.seq.length, sel = doc._sel;
  if (!feat && (!sel || !sel.len)) return toast('Click a feature or drag over a region on the map first, then press Delete.');
  if (!feat && sel) feat = doc.features.find(f => f.start === sel.start && f.len === sel.len && state.mapFeat === f.id) || null;
  const r = feat ? { start: feat.start, len: feat.len } : { start: sel.start, len: sel.len };
  const inside = doc.features.filter(f => f !== feat && f.type !== 'source' && fInside(f, r, n));
  const partly = doc.features.filter(f => f !== feat && f.type !== 'source' && !fInside(f, r, n) && fOverlaps(f, r, n));
  const where = `${fmt(r.len)} bp (${fmtRange(r, n)})`, lock = isLocked();
  const names = list => list.slice(0, 4).map(f => `<b>${esc(f.name)}</b>`).join(', ') + (list.length > 4 ? ` and ${list.length - 4} more` : '');
  const opt = (k, title, text, dis) => `<button class="delopt" data-del="${k}" ${dis ? 'disabled' : ''}><span class="dt">${title}</span><span class="dd">${text}</span></button>`;
  const featOnly = feat ? opt('feat', 'Feature only', `Remove the annotation <b>${esc(feat.name)}</b>. The DNA stays as it is.`) : opt('feat', 'Features only', inside.length ? `Remove ${inside.length} feature annotation${inside.length > 1 ? 's' : ''} inside the region (${names(inside)}). The DNA stays.` : 'There are no features entirely inside this region.', !inside.length);
  const seqOnly = opt('seq', 'Sequence only', `Delete the ${where}.${feat ? ` The annotation goes with it, because its bases are removed.` : inside.length ? ` Features entirely inside go with it.` : ''}${partly.length ? ` Features that extend past it are shortened and kept (${names(partly)}).` : ''}${lock ? '<br><i>Untick “Lock sequence” to delete DNA.</i>' : ''}`, lock);
  const both = opt('both', feat ? 'Feature and sequence' : 'Sequence and features', `Delete the ${where}${feat ? ` and <b>${esc(feat.name)}</b>` : ''}${partly.length ? `, and remove every feature that touches it (${names(partly)})` : ''}.${lock ? '<br><i>Untick “Lock sequence” to delete DNA.</i>' : ''}`, lock);
  let choice = null;
  await openModal({ title: feat ? `Delete “${esc(feat.name)}”?` : `Delete ${where}?`, body: `<p class="small" style="margin-top:0">Choose what to delete. You can undo this with <kbd>Ctrl</kbd>+<kbd>Z</kbd>.</p><div class="delopts">${featOnly}${seqOnly}${both}</div>`, buttons: [{ label: 'Cancel', value: null }],
    onOpen: m => m.querySelectorAll('[data-del]').forEach(b => b.onclick = () => { choice = b.dataset.del; closeModal(choice); }) });
  if (!choice) return;
  if (choice === 'feat') { const gone = feat ? [feat] : inside; pushUndo(doc, gone.length > 1 ? 'Delete features' : 'Delete feature'); doc.features = doc.features.filter(f => !gone.includes(f)); state.mapFeat = null; afterEdit(gone.length > 1 ? `Deleted ${gone.length} features` : `Deleted the feature ${gone[0].name}`); return; }
  if (isLocked()) return lockedMsg();
  pushUndo(doc, choice === 'both' ? 'Delete sequence and features' : 'Delete sequence');
  if (choice === 'both') { const gone = new Set([feat, ...inside, ...partly].filter(Boolean)); doc.features = doc.features.filter(f => !gone.has(f)); }
  const p = applyDelete(doc, r); state.mapFeat = null; setSel(doc, { start: Math.min(p, doc.seq.length), len: 0 }, 'map');
  afterEdit(`Deleted ${fmt(r.len)} bp${choice === 'both' ? ' and the features on it' : ''}`);
}

/* ---------- context menu ---------- */
function showContextMenu(e, doc, pos, el, h) {
  const m = $('#ctxmenu'); const sel = doc._sel; const has = sel && sel.len > 0;
  const kind = el?.dataset.kind || h?.kind; const fid = el?.dataset.id || (h?.kind === 'feature' ? h.item.id : null);
  const items = [];
  if (kind === 'feature' && fid) { items.push(['Edit feature…', () => editFeatureDialog(doc, doc.features.find(f => f.id === fid))], ['Copy feature sequence', () => copyText(featSeq(doc, doc.features.find(f => f.id === fid)), 'Copied feature sequence')], [(() => { const f = doc.features.find(x => x.id === fid); return f && (f.type === 'CDS' || f.translate) ? 'Protein view…' : 'Translate feature'; })(), () => showTranslation(doc, doc.features.find(f => f.id === fid))], ['Delete feature or its DNA…', () => { const f = doc.features.find(x => x.id === fid); setSel(doc, { start: f.start, len: f.len }, el ? 'map' : 'seq'); deleteDialog(doc, f); }], '-'); }
  if (kind === 'primer') { const pid = el?.dataset.id || h.item.id; const pr = doc.primers.find(p => p.id === pid); if (pr) items.push(['Edit primer…', () => editPrimerDialog(doc, pr)], ['Copy primer sequence', () => copyText(pr.seq, 'Primer sequence copied')], ['Delete primer', () => { pushUndo(doc, 'Delete primer'); doc.primers = doc.primers.filter(x => x !== pr); afterEdit(`Deleted primer ${pr.name}`); }], '-'); }
  if (kind === 'enzyme') { const eid = el?.dataset.id || (h?.item ? h.item.enz + ':' + h.item.pos : ''); const nm = eid.split(':')[0]; const z = ENZ_BY_NAME[nm]; if (z) { const ticked = (doc.enzymes || []).includes(nm); items.push([`Select the ${nm} site`, () => { const [, p0] = eid.split(':'); setSel(doc, { start: +p0, len: z.site.length }, 'map'); }], [ticked ? `Untick ${nm}` : `Tick ${nm} for a digest`, () => { const st = new Set(doc.enzymes || []); ticked ? st.delete(nm) : st.add(nm); doc.enzymes = [...st]; doc.dirty = true; SV.key = ''; renderAll(); }], [`Show only ${nm} on the map`, () => { doc.enzymes = [nm]; state.settings.enzFilter = 'chosen'; state.settings.show.enzymes = true; saveSettings(); syncShowMenu(); SV.key = ''; renderAll(); }], [`Digest with ${nm}…`, () => { const st = new Set(doc.enzymes || []); st.add(nm); doc.enzymes = [...st]; if (!state.settings.panel) togglePanel(); switchTab('enzymes'); setTimeout(() => $('#eDigest')?.click(), 30); }], ['Copy recognition site', () => copyText(z.site, `Copied ${nm} site ${z.site}`)], '-'); } }
  if (kind === 'comment') { const c = doc.comments.find(x => x.id === (el?.dataset.id || h?.item?.id)); if (c) items.push(['Edit comment…', () => editCommentDialog(doc, c)], ['Delete comment', () => { pushUndo(doc, 'Delete comment'); doc.comments = doc.comments.filter(x => x !== c); afterEdit('Comment deleted'); }], '-'); }
  if (kind === 'read') { const t = (doc.traces || []).find(x => x.id === (el?.dataset.id || h?.item?.t?.id)); if (t) items.push(['Open trace viewer', () => openTraceViewer(doc, t)], ['Select the aligned region', () => { const a = alignTrace(doc, t); if (!a.fail) setSel(doc, traceSpan(a), 'map'); }], ['Show mutations and differences…', () => variantsDialog(doc)], ['Hide this read', () => { t.visible = false; SV.key = ''; renderAll(); scheduleAutosave(); }], ['Remove trace', () => removeTrace(doc, t)], '-'); }
  if (has) items.push(['Add feature from selection…', () => editFeatureDialog(doc, null)], ['Add forward primer from selection', () => primerFromSel(doc, 1)], ['Add reverse primer from selection', () => primerFromSel(doc, -1)], ['PCR primers for the selection…', () => pfOpen('pcr', { load: true }), { hint: 'Opens Primer Forge with the selection as the PCR target' }], ['Sequencing primers for the selection…', () => pfOpen('seq', { load: true })], '-', ['Copy', () => copySel(false), { key: 'Ctrl+C' }], ['Copy reverse complement', () => copySel(true)], ['Translate selection', () => showTranslation(doc, { ...sel, strand: 1, name: 'Selection' })], ['Find this sequence', () => { state.find.q = subseq(doc, sel.start, Math.min(sel.len, 500)); state.find.mode = 'dna'; switchTab('find'); runFind(); }, { key: 'Ctrl+F' }], ['Color selected bases…', () => colorSelDialog(doc)], '-', ['Reverse-complement selection', () => menuAction('rcSel')], el ? ['Delete…', () => deleteDialog(doc), { key: 'Del' }] : ['Delete selection', () => deleteSelection(), { key: 'Del' }]);
  else items.push(['Paste here', () => { setSel(doc, { start: pos, len: 0 }, 'seq'); navigator.clipboard?.readText?.().then(pasteText).catch(() => toast('Press Ctrl+V to paste.')); }, { key: 'Ctrl+V' }], ['Insert sequence here…', () => { setSel(doc, { start: pos, len: 0 }, 'seq'); menuAction('insertSeq'); }]);
  items.push('-', ['Add comment here…', () => editCommentDialog(doc, null, Math.min(pos, doc.seq.length - 1))], ['Go to position…', () => menuAction('gotoPos'), { key: 'Ctrl+G' }]);
  if (doc.circular) items.push(['Set origin here', () => { setSel(doc, { start: pos, len: 0 }, 'seq'); menuAction('setOrigin'); }]);
  if (el) { const v = mapView(doc); items.push('-', ['Fit map', fitMap, { key: 'F' }], ['Zoom in', () => mapZoom(1.35, mapPos(e)), { key: '+' }], ['Zoom out', () => mapZoom(1 / 1.35, mapPos(e)), { key: '−' }]); if (doc.circular) items.push([v.mapType === 'circular' ? 'Show as linear map' : 'Show as circular map', () => { v.mapType = v.mapType === 'circular' ? 'linear' : 'circular'; renderMap(); }]); items.push(['Map style…', () => toggleStylePop(true)], [state.settings.miniMap ? 'Hide the small map' : 'Show the small map', () => toggleMini(), { key: 'Ctrl+M' }], ['Export or print the map…', exportDialog]); }
  openCtx(e, items);
}
function copyText(t, msg) { (navigator.clipboard?.writeText(t) || Promise.reject()).then(() => toast(msg || 'Copied'), () => { const ta = document.createElement('textarea'); ta.value = t; document.body.appendChild(ta); ta.select(); try { document.execCommand('copy'); toast(msg || 'Copied'); } catch (e) { toast('Copy failed', true); } ta.remove(); }); }
function copySel(rc) { const doc = activeDoc(); if (!doc || !doc._sel?.len) return; let s = subseq(doc, doc._sel.start, doc._sel.len); if (rc) s = revcomp(s); else state.clip = { text: s, ann: annotationsInRange(doc, doc._sel) }; copyText(s, `Copied ${fmt(s.length)} bp${rc ? ' (reverse complement)' : ''}`); }

/* ---------- files ---------- */
function download(name, data, type = 'text/plain') {
  const blob = data instanceof Blob ? data : new Blob([data], { type });
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.appendChild(a); a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1500);
}
const safeName = s => s.replace(/[\\/:*?"<>|]+/g, '_').trim() || 'sequence';
async function handleFiles(files, target) {
  const newDocs = [], traces = [];
  for (const f of files) {
    try {
      const r = await parseFile(f);
      if (r.trace) { if (target === 'features') { toast(`${f.name} is a sequencing trace; open it with Ctrl+O or drop it on the window instead.`, true); continue; } traces.push(r.trace); }
      else if (r.docs) { if (target === 'features') return r.docs; r.docs.forEach(d => { d.file = d.file || f.name; }); if (f._handle && r.docs.length === 1) { r.docs[0]._fh = f._handle; r.docs[0]._fhMod = f.lastModified; } newDocs.push(...r.docs); }
      else if (r.session) loadSession(r.session);
      else if (r.library) { importLibraryEntries(r.library); toast(`Added ${r.library.length} entries to the feature library`); }
      else if (r.table) { const d = activeDoc(); if (!d) { toast('Open a sequence first, then import the feature table.', true); continue; } applyFeatureTable(d, r.table, f.name); }
    } catch (e) { console.error(e); toast(`${f.name}: ${e.message}`, true); }
  }
  if (newDocs.length) addDocs(newDocs, !!traces.length);
  if (traces.length) attachTraces(traces, newDocs);
  return newDocs;
}
function openFilePicker(accept, cb) { // accept: file types for this picker only (the default list is restored next time)
  const inp = $('#fileInput'); inp.value = ''; if (inp.dataset.accept == null) inp.dataset.accept = inp.getAttribute('accept') || '';
  inp.setAttribute('accept', accept || inp.dataset.accept);
  inp.onchange = () => { const fl = [...inp.files]; if (fl.length) (cb || handleFiles)(fl); }; inp.click();
}

/* ---------- sessions & autosave ---------- */
function sessionJSON() { return { app: 'pMap', version: 1, saved: new Date().toISOString(), activeIndex: state.docs.findIndex(d => d.id === state.activeId), settings: state.settings, docs: state.docs.map(serializeDoc) }; }
function loadSession(j, replace) {
  if (replace) state.docs = [];
  const docs = (j.docs || []).map(deserializeDoc);
  // Sessions restore files only; display settings (Show menu, theme, sizes) stay as the user has them in this browser.
  addDocs(docs, true);
  if (j.activeIndex >= 0 && docs[j.activeIndex]) setActive(docs[j.activeIndex].id);
  toast(`Session loaded: ${docs.length} file(s)`);
}
let _autoT = 0;
function scheduleAutosave() { clearTimeout(_autoT); _autoT = setTimeout(autosaveNow, 1200); }
function autosaveNow() {
  if (!state.docs.length) { LS.del('pmap.autosave'); LS.del('vectra.autosave'); return; }
  state.docs.forEach(d => { if ((d._mod || 0) !== d._rmod) rememberDoc(d); }); // refresh the copies behind "Recent files"
  if (activeDoc()) saveLayout(activeDoc());
  const j = sessionJSON(); if (LS.set('pmap.autosave', j)) return;
  j.docs.forEach(d => delete d.traces); LS.set('pmap.autosave', j); // traces are large: keep the sequences at least
  if (!state._traceWarned && state.docs.some(d => (d.traces || []).length)) { state._traceWarned = true; toast('Sequencing traces are too large for the browser autosave. Use Save → Save session to keep them.', true); }
}

/* ---------- feature library ---------- */
function loadLibrary() {
  const saved = LS.get('pmap.library', null);
  state.library = Array.isArray(saved) ? saved : seedLibrary();
}
function saveLibrary() { if (!LS.set('pmap.library', state.library)) toast('The library could not be saved in this browser (storage full or blocked). Export it as a file instead.', true); }
function seedLibrary() { return []; }   // the common parts are built in (see COMMON_FEATURES); this library holds only your own parts
function importLibraryEntries(arr) { arr.forEach(e => { const seq = cleanSeq(e.seq || e.sequence); if (seq.length >= 6) state.library.push({ id: uid(), name: e.name || e.label || 'feature', type: e.type || 'misc_feature', seq, color: toHex(e.color) || defaultColor(e.type), notes: e.notes || e.note || '' }); }); saveLibrary(); renderSide(); }
function libraryFromDocs(docs) { const out = []; docs.forEach(d => d.features.forEach(f => { if (f.len >= 8 && f.len <= 20000) out.push({ name: f.name, type: f.type, seq: featSeq(d, f), color: f.color, notes: f.notes }); })); return out; }

/* ---------- annotation transfer ---------- */
function transferFeatures(src, dst, feats) {
  let added = 0, missing = []; const same = src.seq === dst.seq;
  for (const f of feats) {
    if (same) { dst.features.push(mkFeature({ ...clone(f), id: uid() })); added++; continue; }
    const top = subseq(src, f.start, f.len);
    if (top.length < 8) { missing.push(f.name); continue; }
    const hits = findExact(dst, top, 20);
    if (!hits.length) { missing.push(f.name); continue; }
    for (const h of hits) {
      if (dst.features.some(x => x.start === h.start && x.len === h.len && x.name === f.name)) continue;
      dst.features.push(mkFeature({ ...clone(f), id: uid(), start: h.start, len: h.len, strand: f.strand * h.strand })); added++;
    }
  }
  return { added, missing };
}
function transferPrimers(src, dst, prims) {
  let added = 0, binding = 0;
  for (const p of prims) { if (dst.primers.some(x => x.seq === p.seq)) continue; dst.primers.push(mkPrimer({ ...clone(p), id: uid() })); added++; if (primerSites(dst, p.seq).length) binding++; }
  return { added, binding };
}
function applyFeatureTable(doc, items, fname) {
  pushUndo(doc, 'Import feature table'); let added = 0, missing = 0; const n = doc.seq.length;
  for (const it of items) {
    if (it.seq && it.seq.length >= 8) { const h = findExact(doc, it.seq, 5); if (h.length) { h.forEach(x => doc.features.push(mkFeature({ name: it.name, type: it.type, start: x.start, len: x.len, strand: x.strand === -1 ? -1 : it.strand || 1, notes: it.notes, color: it.color || defaultColor(it.type) }))); added += h.length; continue; } }
    if (it.start != null && it.end != null && !isNaN(it.start) && !isNaN(it.end)) {
      const a = Math.min(it.start, it.end), b = Math.max(it.start, it.end); const s = Math.max(0, a - 1);
      if (s < n) { doc.features.push(mkFeature({ name: it.name, type: it.type, start: s, len: Math.min(b, n) - s, strand: it.strand, notes: it.notes, color: it.color || defaultColor(it.type) })); added++; continue; }
    }
    missing++;
  }
  afterEdit(); toast(`${fname}: added ${added} feature(s)${missing ? `, ${missing} could not be placed` : ''}`);
}

/* ---------- menu actions ---------- */
async function menuAction(act) {
  const doc = activeDoc(); hideMenus();
  const needDoc = !['loadSession', 'saveSession'].includes(act);
  if (needDoc && !doc) return toast('Open or create a sequence first.');
  const n = doc?.seq.length || 0;
  switch (act) {
    case 'save': saveDoc(doc, false); break;
    case 'saveAs': saveDoc(doc, true); break;
    case 'saveDNA': try { download(safeName(doc.name) + '.dna', new Blob([toSnapGene(doc)], { type: 'application/octet-stream' })); doc.dirty = false; renderTabs(); toast('Saved SnapGene .dna file'); } catch (e) { console.error(e); toast('Could not write the .dna file: ' + e.message, true); } break;
    case 'saveGB': download(safeName(doc.name) + '.gb', toGenBank(doc)); doc.dirty = false; renderTabs(); toast('Saved GenBank file'); break;
    case 'saveFASTA': download(safeName(doc.name) + '.fasta', toFasta(doc.name, doc.seq, `${doc.circular ? 'circular' : 'linear'} ${doc.notes.description || ''}`)); break;
    case 'saveFASTAall': download('sequences.fasta', state.docs.map(d => toFasta(d.name, d.seq, d.circular ? 'circular' : 'linear')).join('')); break;
    case 'saveSel': { const s = selOrAll(doc); download(safeName(doc.name) + `_${s.start + 1}-${mod(s.start + s.len - 1, n) + 1}.fasta`, toFasta(`${doc.name}_${s.start + 1}-${mod(s.start + s.len - 1, n) + 1}`, subseq(doc, s.start, s.len))); break; }
    case 'saveSession': if (!state.docs.length) return toast('Nothing to save yet.'); download(`pmap-session-${new Date().toISOString().slice(0, 10)}.pmap.json`, JSON.stringify(sessionJSON()), 'application/json'); state.docs.forEach(d => d.dirty = false); renderTabs(); toast('Session saved'); break;
    case 'loadSession': openFilePicker('.json', handleFiles); break;
    case 'saveFeatCSV': download(safeName(doc.name) + '_features.csv', 'name,type,start,end,strand,length,color,note\n' + doc.features.map(f => [f.name, f.type, f.start + 1, mod(f.start + f.len - 1, n) + 1, f.strand, f.len, f.color, f.notes].map(csvCell).join(',')).join('\n')); break;
    case 'savePrimerCSV': download(safeName(doc.name) + '_primers.csv', 'name,sequence,length,Tm,GC,sites,note\n' + doc.primers.map(p => { const st = primerStats(p.seq, state.settings.tm); return [p.name, p.seq, p.seq.length, st.tm.toFixed(1), st.gc.toFixed(1), primerSites(doc, p.seq).length, p.notes].map(csvCell).join(','); }).join('\n')); break;
    case 'insertSeq': insertDialog(); break;
    case 'replaceSel': if (!doc._sel?.len) return toast('Select a region first.'); insertDialog(); break;
    case 'rcSel': { if (isLocked()) return lockedMsg(); const s = doc._sel; if (!s?.len) return toast('Select a region first.'); const ann = annotationsInRange(doc, s); const L = s.len; ann.features.forEach(f => { f.start = L - f.start - f.len; f.strand = -f.strand || 0; flipSegments(f); }); ann.colorRanges.forEach(c => c.start = L - c.start - c.len); const rc = revcomp(subseq(doc, s.start, L)); pushUndo(doc, 'Reverse-complement selection'); const p = applyDelete(doc, s); applyInsert(doc, p, rc); ann.features.forEach(f => doc.features.push(mkFeature({ ...f, id: uid(), start: f.start + p }))); ann.colorRanges.forEach(c => doc.colorRanges.push({ ...c, start: c.start + p })); setSel(doc, { start: p, len: L }, 'seq'); afterEdit('Reverse-complemented selection'); break; }
    case 'rcAll': if (isLocked()) return lockedMsg(); pushUndo(doc, 'Reverse-complement sequence'); reverseComplementAll(doc); afterEdit('Reverse-complemented the whole sequence'); break;
    case 'setOrigin': { if (!doc.circular) return toast('Only circular sequences have an origin to move.'); if (isLocked()) return lockedMsg(); const p = doc._sel?.start || 0; if (!p) return toast('Place the cursor where the new origin should be.'); pushUndo(doc, 'Set origin'); setOrigin(doc, p); doc._sel = { start: 0, len: 0 }; afterEdit(`Origin moved: base ${fmt(p + 1)} is now position 1`); break; }
    case 'toggleTopo': {
      pushUndo(doc, 'Change topology'); doc.circular = !doc.circular; doc.view.mapType = doc.circular ? 'circular' : 'linear'; let split = 0;
      if (!doc.circular && n) { // a linear molecule has no origin to cross: features and base colors that cross it are split in two
        const cut = (r, mk) => { const b = r.start + r.len - n; const tail = mk({ ...clone(r), start: 0, len: b }); r.len = n - r.start; return [r, tail]; };
        doc.features = doc.features.flatMap(f => {
          if (f.len >= n) { f.start = 0; f.len = n; return [f]; } if (f.start + f.len <= n) return [f];
          split++; delete f.segments; const nm = f.name; f.name = nm + ' (part 1)';
          return cut(f, o => mkFeature({ ...o, id: uid(), name: nm + ' (part 2)' }));
        });
        doc.colorRanges = doc.colorRanges.flatMap(c => c.start + c.len <= n ? [c] : cut(c, o => o));
      }
      bump(doc); afterEdit(doc.circular ? 'Sequence is now circular' : `Sequence is now linear${split ? `. ${split} feature${split > 1 ? 's' : ''} crossing the origin ${split > 1 ? 'were' : 'was'} split in two` : ''}`); break;
    }
    case 'colorSel': colorSelDialog(doc); break;
    case 'clearColors': if (!doc.colorRanges.length) return; pushUndo(doc, 'Clear base colors'); doc.colorRanges = []; afterEdit('Base colors cleared'); break;
    case 'gotoPos': { const r = await openModal({ title: 'Go to position', body: `<label class="field"><span>Position (1–${fmt(n)})</span><input type="number" id="gPos" min="1" max="${n}" style="width:140px"></label>`, buttons: [{ label: 'Cancel', value: null }, { label: 'Go', primary: true, action: m => { m._p = +$('#gPos', m).value; state._goto = m._p; } }] }); if (r && state._goto) { const p = clamp(state._goto - 1, 0, n); setSel(doc, { start: p, len: 0 }, 'panel'); } break; }
    case 'selRange': { let A = 0, B = 0; const r = await openModal({ title: 'Select range', body: `<div class="grid2"><label class="field"><span>From</span><input type="number" id="rA" value="${(doc._sel?.start || 0) + 1}"></label><label class="field"><span>To</span><input type="number" id="rB" value="${doc._sel?.len ? mod(doc._sel.start + doc._sel.len - 1, n) + 1 : n}"></label></div><p class="small">If “To” is smaller than “From” on a circular sequence, the selection crosses the origin.</p>`, buttons: [{ label: 'Cancel', value: null }, { label: 'Select', primary: true, action: m => { A = +$('#rA', m).value; B = +$('#rB', m).value; } }] }); if (r && A && B) { const s = clamp(A, 1, n) - 1, e = clamp(B, 1, n); const len = e > s ? e - s : doc.circular ? n - s + e : 0; setSel(doc, { start: s, len }, 'panel'); } break; }
    case 'rename': { let nm = doc.name; const r = await openModal({ title: 'Rename', body: `<label class="field"><span>Name</span><input type="text" id="rnm" value="${esc(doc.name)}"></label>`, buttons: [{ label: 'Cancel', value: null }, { label: 'Rename', primary: true, action: m => { nm = $('#rnm', m).value.trim() || doc.name; } }] }); if (r) { pushUndo(doc, 'Rename'); doc.name = nm; afterEdit(); } break; }
    case 'exportDlg': exportDialog(); break;
    case 'mapSVG': { const r = exportMapSVG(false); if (r) download(safeName(doc.name) + '_map.svg', r.svg, 'image/svg+xml'); toast('Exported the whole map as SVG'); break; }
    case 'mapPNG': case 'mapPNGw': case 'mapPNGview': { const r = exportMapSVG(act === 'mapPNGw', act === 'mapPNGview'); if (!r) break; const img = new Image(); img.onload = () => { const sc = act === 'mapPNGview' ? 2 : 2.5; const c = document.createElement('canvas'); c.width = r.W * sc; c.height = r.H * sc; const cx = c.getContext('2d'); cx.scale(sc, sc); cx.drawImage(img, 0, 0); c.toBlob(b => { download(safeName(doc.name) + (act === 'mapPNGview' ? '_view.png' : '_map.png'), b); toast(act === 'mapPNGview' ? 'Exported the current view as PNG' : 'Exported the whole map as PNG'); }, 'image/png'); }; img.onerror = () => toast('PNG export failed; try SVG.', true); img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(r.svg); break; }
  }
}
// insert dialog needs its values: patch openModal flow with a small helper
async function insertDialog() {
  const doc = activeDoc(); if (!doc) return; if (isLocked()) return lockedMsg(); let v = null;
  await openModal({ title: doc._sel?.len ? 'Replace selection' : 'Insert sequence', body: `<label class="field"><span>Bases ${doc._sel?.len ? `to replace ${fmt(doc._sel.len)} selected bp` : `to insert after position ${fmt(doc._sel?.start || 0)}`}</span><textarea id="insSeq" class="seqin" rows="5" spellcheck="false" placeholder="ACGT…"></textarea></label><label class="row"><input type="checkbox" id="insRc"> Insert as reverse complement</label>`, buttons: [{ label: 'Cancel', value: null }, { label: doc._sel?.len ? 'Replace' : 'Insert', primary: true, action: m => { v = { s: cleanSeq($('#insSeq', m).value), rc: $('#insRc', m).checked }; if (!v.s) { toast('Enter some bases (A, C, G, T or IUPAC codes).', true); return false; } } }] });
  if (v) insertAtSelection(v.rc ? revcomp(v.s) : v.s, doc._sel?.len ? 'Replace' : 'Insert');
}

/* ---------- menus ---------- */
function hideMenus() { $$('.menu').forEach(m => { if (m.id !== 'modal') m.hidden = true; }); }
function bindMenu(btnId, menuId) { $(btnId).addEventListener('click', e => { e.stopPropagation(); const m = $(menuId); const was = m.hidden; hideMenus(); m.hidden = !was; }); }

/* ---------- theme & split ---------- */
const SHOW_OPTS = { optFeatures: ['show', 'features'], optPrimers: ['show', 'primers'], optEnzymes: ['show', 'enzymes'], optORFs: ['show', 'orfs'], optComments: ['show', 'comments'], optTraces: ['show', 'traces'], optChrom: ['chrom'], optComp: ['comp'], optTrans: ['trans'], optFrames: ['frames'], optAA3: ['aa3'], optGroup: ['group'] };
const MAP_TOOLS = ['enzymes', 'features', 'primers', 'traces'];
function syncShowMenu() { const S = state.settings; $$('#mapTools button[data-show]').forEach(b => { const on = S.show[b.dataset.show] !== false; b.classList.toggle('on', on); b.setAttribute('aria-pressed', String(on)); }); for (const [id, path] of Object.entries(SHOW_OPTS)) { const el = $('#' + id); if (el) el.checked = (path.length === 2 ? S[path[0]][path[1]] : S[path[0]]) !== false; } const ls = $('#optLabels'); if (ls) ls.value = S.labelStyle || 'auto'; }
function applySettings() { // theme, interface text size and menu state
  const S = state.settings, root = document.documentElement;
  root.style.fontSize = clamp(+S.uiFont || 13, 10, 18) + 'px';
  if (S.theme === 'light' || S.theme === 'dark') root.dataset.theme = S.theme; else delete root.dataset.theme;
  if (S.cbSafe) root.dataset.cb = '1'; else delete root.dataset.cb;
  document.body.dataset.tb = ['both', 'icons', 'labels'].includes(S.toolbarStyle) ? S.toolbarStyle : 'auto'; // toolbar: icons, labels or both
  syncShowMenu(); SV.key = ''; pfTheme(); syncThemeBtn();
}
/* one click: light ⇄ dark (Settings → Appearance also offers “Match system”) */
function isDarkTheme() { const t = state.settings.theme; return t === 'dark' || (t !== 'light' && matchMedia('(prefers-color-scheme: dark)').matches); }
function toggleTheme() { state.settings.theme = isDarkTheme() ? 'light' : 'dark'; saveSettings(); applySettings(); SV.key = ''; renderAll(); }
function syncThemeBtn() { const b = $('#btnTheme'); if (!b) return; const dark = isDarkTheme(); b.innerHTML = dark ? PF_ICON.sun : PF_ICON.moon; b.title = dark ? 'Switch to the light theme' : 'Switch to the dark theme'; b.setAttribute('aria-label', b.title); }
function togglePanel() { state.settings.panel = !state.settings.panel; saveSettings(); $('#main').classList.toggle('noside', !state.settings.panel); $('#btnPanel').setAttribute('aria-pressed', String(state.settings.panel)); SV.key = ''; renderViews(); if (state.settings.panel) renderSide(); }
function applySplit() { if (state.view !== 'split' || innerWidth <= 900) { $('#mapPane').style.flex = ''; $('#seqPane').style.flex = ''; return; } const f = clamp(state.settings.split, 0.2, 0.8); $('#mapPane').style.flex = `${f} 1 0`; $('#seqPane').style.flex = `${1 - f} 1 0`; }

/* ---------- example ---------- */
function exampleDoc() { const bin = atob(EXAMPLE_B64); const u = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i); const d = parseSnapGene(u.buffer, EXAMPLE_NAME)[0]; d._sel = { start: 0, len: 0 }; return d; }

/* ---------- init ---------- */
function init() {
  applySettings(); installFavicon();
  $('#brandLogo').innerHTML = logoSVG('lgTop', 38); $('#heroLogo').innerHTML = logoSVG('lgHero', 92); $('#heroArt').innerHTML = heroSVG(); $('#pfHomeMark').innerHTML = pfMarkSVG(); $('#enzCount').textContent = ENZYMES.length;
  $('#brand').addEventListener('click', e => { e.preventDefault(); pfClose(); if (activeDoc()) openHomeTab(); }); // home screen; open files stay open
  loadLibrary();
  initMapEvents(); initSeqEvents();
  bindMenu('#btnSave', '#menuSave'); bindMenu('#btnShow', '#menuShow'); bindMenu('#btnEdit', '#menuEdit'); bindMenu('#btnExportMap', '#menuExport');
  $('#btnHist').addEventListener('click', e => { e.stopPropagation(); const m = $('#menuHist'); const was = m.hidden; hideMenus(); if (was) { renderHistory(); m.hidden = false; } });
  initUI(); pfEngine(); // Primer Forge: pMap's Tm and folding engine, and the primer workspace
  document.addEventListener('click', e => { if (!e.target.closest('.menu') && !e.target.closest('.menuwrap > button')) hideMenus(); if (!e.target.closest('#ctxmenu')) $('#ctxmenu').hidden = true; });
  $$('.menu button[data-act]').forEach(b => b.addEventListener('click', () => { const a = b.dataset.act; if (a === 'insertSeq' || a === 'replaceSel') { hideMenus(); if (a === 'replaceSel' && !activeDoc()?._sel?.len) return toast('Select a region first.'); return insertDialog(); } menuAction(a); }));
  // show options
  // always read state.settings at event time: it can be replaced while the app is running
  for (const [id, path] of Object.entries(SHOW_OPTS)) { const el = $('#' + id); el.addEventListener('change', () => { const S = state.settings; if (path.length === 2) S[path[0]][path[1]] = el.checked; else S[path[0]] = el.checked; saveSettings(); SV.key = ''; renderViews(); renderSide(); }); }
  $('#optLabels').addEventListener('change', e => { state.settings.labelStyle = e.target.value; saveSettings(); renderViews(); });
  syncShowMenu();
  $('#optLock').addEventListener('change', e => { state.settings.lock = e.target.checked; saveSettings(); toast(state.settings.lock ? 'Sequence locked' : 'Sequence unlocked for editing'); });
  // drag a tab sideways to reorder the open files
  (() => {
    const bar = $('#doctabs'); let dr = null;
    bar.addEventListener('pointerdown', e => { const tab = e.target.closest('.doctab'); if (!tab || !tab.dataset.id || e.button !== 0 || e.target.closest('.x')) return; dr = { id: tab.dataset.id, x: e.clientX, tab, moved: false, idx: null }; });
    window.addEventListener('pointermove', e => {
      if (!dr) return; const dx = e.clientX - dr.x; if (!dr.moved && Math.abs(dx) < 6) return;
      if (!dr.moved) { dr.moved = true; dr.tab.classList.add('dragging'); bar.classList.add('tabdrag'); }
      dr.tab.style.transform = `translateX(${dx}px)`;
      const others = $$('.doctab[data-id]', bar).filter(t => t !== dr.tab); let idx = others.length;
      for (let i = 0; i < others.length; i++) { const r = others[i].getBoundingClientRect(); if (e.clientX < r.left + r.width / 2) { idx = i; break; } }
      dr.idx = idx; others.forEach((t, i) => { t.classList.toggle('dropbefore', i === idx); t.classList.toggle('dropafter', idx === others.length && i === others.length - 1); });
    });
    window.addEventListener('pointerup', () => {
      if (!dr) return; const d = dr; dr = null; if (!d.moved) return;
      state._tabDragged = true; setTimeout(() => { state._tabDragged = false; }, 0); bar.classList.remove('tabdrag');
      const doc = state.docs.find(x => x.id === d.id); const rest = state.docs.filter(x => x !== doc); rest.splice(d.idx ?? rest.length, 0, doc); state.docs = rest;
      if (state.activeId !== doc.id) setActive(doc.id); else renderTabs(); scheduleAutosave();
    });
  })();
  $('#doctabs').addEventListener('click', e => { if (state._tabDragged) return; if (e.target.closest('#btnNewTab')) { openHomeTab(); return; } if (e.target.closest('[data-closehome]')) { e.stopPropagation(); closeHomeTab(); return; } const x = e.target.closest('[data-close]'); if (x) { e.stopPropagation(); closeDoc(x.dataset.close); return; } const t = e.target.closest('.doctab'); if (t && t.dataset.id) { const d = activeDoc(); if (d) d._scroll = svTop(); setActive(t.dataset.id); } });
  $('#doctabs').addEventListener('dblclick', e => { if (e.target.closest('.doctab:not(.hometab)')) menuAction('rename'); });
  $('#viewSeg').addEventListener('click', e => {
    const b = e.target.closest('button'); if (!b) return;
    state.view = b.dataset.view; SV.key = ''; renderAll();
    // bring the current selection (a dragged region or a clicked feature) into view in the sequence
    const d = activeDoc(); if (d && d._sel && state.view !== 'map') requestAnimationFrame(() => { scrollSeqTo(d._sel.start); renderSeq(); });
  });
  $('#mapSeg').addEventListener('click', e => { const b = e.target.closest('button'); const d = activeDoc(); if (!b || !d || b.disabled) return; mapView(d).mapType = b.dataset.map; renderMap(); });
  $('#btnFit').onclick = fitMap;
  $('#rotate').addEventListener('input', e => { const d = activeDoc(); if (!d) return; mapView(d).rot = +e.target.value; renderMap(); });
  $('#btnUndo').onclick = doUndo; $('#btnRedo').onclick = doRedo;
  $('#wNew').onclick = newDocDialog;
  $('#wPF').onclick = () => pfOpen(null, { standalone: true }); $('#wPFtab').onclick = pfOpenTab;
  $('#wOpen').onclick = () => openFiles();
  $('#mapTools').addEventListener('click', e => { const b = e.target.closest('button[data-show]'); if (!b) return; const k = b.dataset.show; state.settings.show[k] = state.settings.show[k] === false; saveSettings(); syncShowMenu(); SV.key = ''; renderViews(); renderSide(); });
  $('#btnImport').onclick = $('#wImport').onclick = importDialog;
  $('#wExample').onclick = () => addDocs([exampleDoc()]);
  $('#btnSettings').onclick = settingsDialog; $('#btnHelp').onclick = helpDialog; $('#btnCompare').onclick = compareDialog;
  $('#btnPanel').onclick = togglePanel; $('#sideClose').onclick = togglePanel;
  $('#sidetabs').addEventListener('click', e => { const b = e.target.closest('button[data-tab]'); if (b) switchTab(b.dataset.tab); });
  $('#quickFind').addEventListener('keydown', e => { if (e.key === 'Enter') quickFind(e.target.value, e.shiftKey); });
  // drag & drop: the veil says what will happen; with a file open, a second zone opens the dropped file and compares it with that file
  let dragDepth = 0;
  window.addEventListener('dragenter', e => { if (e.dataTransfer?.types?.includes('Files')) { dragDepth++; if ($('#dropveil').hidden) showDropVeil(e); } });
  window.addEventListener('dragleave', () => { dragDepth = Math.max(0, dragDepth - 1); if (!dragDepth) $('#dropveil').hidden = true; });
  window.addEventListener('dragover', e => { e.preventDefault(); const z = e.target.closest?.('.dropzone'); $$('#dropveil .dropzone').forEach(x => x.classList.toggle('on', x === z || (!z && x.dataset.drop === 'open'))); });
  window.addEventListener('drop', async e => { e.preventDefault(); dragDepth = 0; const z = e.target.closest?.('.dropzone'); const cmp = z && z.dataset.drop === 'compare' && !$('#dropCmp').hidden; $('#dropveil').hidden = true; const fl = await dropFiles(e.dataTransfer); if (!fl.length) return; const base = activeDoc(); const nd = await handleFiles(fl); if (cmp && base && nd && nd.length) compareDialog(base, nd[nd.length - 1]); });
  // splitter
  const sp = $('#splitter'); sp.addEventListener('dblclick', e => { if (e.target.closest('.spbtn')) return; state.settings.split = 0.5; saveSettings(); applySplit(); SV.key = ''; renderViews(); });
  sp.addEventListener('click', e => { const b = e.target.closest('.spbtn'); if (!b) return; state.view = b.dataset.collapse === 'map' ? 'seq' : 'map'; SV.key = ''; renderAll(); toast(b.dataset.collapse === 'map' ? 'Map hidden. Click “Map” at the left edge to bring it back.' : 'Sequence hidden. Click “Sequence” at the right edge to bring it back.'); });
  $('#edgeL').onclick = $('#edgeR').onclick = () => { state.view = 'split'; SV.key = ''; renderAll(); };
  sp.addEventListener('pointerdown', e => { if (e.target.closest('.spbtn')) return; sp.setPointerCapture(e.pointerId); const rc = $('#views').getBoundingClientRect(); const mv = ev => { state.settings.split = clamp((ev.clientX - rc.left) / rc.width, 0.2, 0.8); applySplit(); SV.key = ''; renderViews(); }; const up = () => { sp.removeEventListener('pointermove', mv); sp.removeEventListener('pointerup', up); saveSettings(); }; sp.addEventListener('pointermove', mv); sp.addEventListener('pointerup', up); });
  // keyboard
  window.addEventListener('keydown', e => {
    const ctrl = e.ctrlKey || e.metaKey; const inField = e.target.matches('input,textarea,select');
    if (e.key === 'Escape') { if (!$('#modalback').hidden) closeModal(null); hideMenus(); $('#ctxmenu').hidden = true; }
    if (!$('#modalback').hidden) return;
    if (pfOwns(e)) { if (ctrl && e.key.toLowerCase() === 's') { e.preventDefault(); menuAction(e.shiftKey ? 'saveSession' : 'save'); } return; } // keys pressed inside Primer Forge are its own (Esc closes it: pfint.js)
    if (ctrl && !e.shiftKey && !e.altKey && e.key.toLowerCase() === 'k') { e.preventDefault(); commandPalette(); return; } // works from any field, as in code editors
    if (ctrl && !inField) {
      const k = e.key.toLowerCase();
      if (k === 'z' && !e.shiftKey) { e.preventDefault(); doUndo(); } else if (k === 'y' || (k === 'z' && e.shiftKey)) { e.preventDefault(); doRedo(); }
      else if (k === 's') { e.preventDefault(); menuAction(e.shiftKey ? 'saveSession' : 'save'); }
      else if (k === 'o') { e.preventDefault(); openFiles(); }
      else if (k === 'f') { e.preventDefault(); $('#quickFind').focus(); $('#quickFind').select(); }
      else if (k === 'g') { e.preventDefault(); menuAction('gotoPos'); }
      else if (k === 'b') { e.preventDefault(); if (activeDoc()) togglePanel(); }
      else if (k === 'm') { e.preventDefault(); if (activeDoc()) toggleMini(); }
      else if (k === 'c' || k === 'x') { const d = activeDoc(); if (!d || !d._sel?.len) return; e.preventDefault(); copySel(false); if (k === 'x') { if (isLocked()) return lockedMsg(); deleteSelection(); } } // the sequence view handles its own copy and cut
      else if (k === 'v') { const d = activeDoc(); if (!d) return; e.preventDefault(); navigator.clipboard?.readText?.().then(pasteText).catch(() => toast('Click in the sequence first, then press Ctrl+V.')); }
      else if (k === 'a' && !e.target.closest('#seqScroll')) { const d = activeDoc(); if (d) { e.preventDefault(); setSel(d, { start: 0, len: d.seq.length }, 'map'); toast(`Selected the whole sequence (${fmt(d.seq.length)} bp)`); } } // the sequence view handles its own Ctrl+A
    } else if (ctrl && e.key.toLowerCase() === 's') { e.preventDefault(); menuAction('save'); }
    else if (!ctrl && !e.altKey && !inField && !e.target.closest('#seqScroll')) {
      if (e.key === '?') { e.preventDefault(); cheatSheet(); }
      else if ((e.key === 'Delete' || e.key === 'Backspace') && activeDoc()?._sel?.len) { e.preventDefault(); deleteDialog(activeDoc()); }
      else if (e.key === 'Escape') { const d = activeDoc(); if (d && d._sel && d._sel.len) setSel(d, { start: d._sel.start, len: 0 }, 'map'); }
      else if ((e.key === 'f' || e.key === 'F') && activeDoc() && state.view !== 'seq') { e.preventDefault(); fitMap(); }
      else if ((e.key === '+' || e.key === '=') && activeDoc() && state.view !== 'seq') { e.preventDefault(); mapZoom(1.35); }
      else if ((e.key === '-' || e.key === '_') && activeDoc() && state.view !== 'seq') { e.preventDefault(); mapZoom(1 / 1.35); }
      else if (e.key === 'F2' && activeDoc()) { e.preventDefault(); menuAction('rename'); }
      else if ((e.key === 'p' || e.key === 'P') && activeDoc()) { e.preventDefault(); pfOpen(); }
    }
  });
  window.addEventListener('beforeunload', e => { if (state.docs.some(d => d.dirty)) autosaveNow(); });
  new ResizeObserver(() => { SV.key = ''; renderViews(); }).observe($('#views'));
  matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { SV.key = ''; renderViews(); syncThemeBtn(); pfTheme(); });
  $('#btnTheme').onclick = toggleTheme;
  // restore
  const auto = LS.get('pmap.autosave', null);
  if (auto && auto.docs && auto.docs.length) {
    const box = $('#restoreBox'); box.hidden = false;
    box.innerHTML = `<span>Restore your last session (${auto.docs.length} file${auto.docs.length > 1 ? 's' : ''}, ${esc(new Date(auto.saved).toLocaleString())})?</span><button class="btn primary sm" id="rsYes">Restore</button><button class="btn sm" id="rsNo">Discard</button>`;
    $('#rsYes').onclick = () => { box.hidden = true; loadSession(auto); }; $('#rsNo').onclick = () => { LS.del('pmap.autosave'); LS.del('vectra.autosave'); box.hidden = true; };
  }
  renderAll();
}
function switchTab(t) { state.tab = t; $$('#sidetabs button').forEach(b => b.classList.toggle('on', b.dataset.tab === t)); renderSide(); }
function focusItem(tab, id) { state.focus[tab] = id; if (state.tab === tab) { renderSide(); const el = document.querySelector(`[data-item="${id}"]`); el && el.scrollIntoView({ block: 'nearest' }); } }
