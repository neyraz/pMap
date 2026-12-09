/* ============================================================
   COMMAND PALETTE (Ctrl+K)
   One box to reach every command, open file, feature, enzyme site and position.
   The commands call the functions the menus and toolbar already use, so nothing is done twice.
   ============================================================ */
function paletteCommands() {
  const d = activeDoc(), sel = !!(d && d._sel && d._sel.len), C = [];
  const add = (group, title, run, o = {}) => { if (o.when === false) return; C.push({ id: group + ':' + title, group, title, run, keys: o.keys || '', words: o.words || '' }); };
  const needs = { when: !!d }, act = a => () => menuAction(a), tab = t => () => { if (!state.settings.panel) togglePanel(); switchTab(t); };
  const view = v => () => { state.view = v; SV.key = ''; renderAll(); };
  const mtype = t => () => { const x = activeDoc(); if (!x) return; if (t === 'circular' && !x.circular) return toast('This sequence is linear. Use “Switch circular / linear” first.'); mapView(x).mapType = t; SV.key = ''; renderAll(); };
  // files
  add('File', 'Open files…', () => openFiles(), { keys: 'Ctrl+O', words: 'import load genbank fasta snapgene' });
  add('File', 'New tab (home screen)', () => openHomeTab(), { words: 'new create' });
  add('File', 'Save', act('save'), { keys: 'Ctrl+S', when: !!d });
  add('File', 'Save as…', act('saveAs'), { when: !!d });
  add('File', 'Save session', act('saveSession'), { keys: 'Ctrl+Shift+S', when: state.docs.length > 0 });
  add('File', 'Load session…', act('loadSession'));
  add('File', 'Download GenBank (.gb)', act('saveGB'), { ...needs, words: 'export' });
  add('File', 'Download SnapGene (.dna)', act('saveDNA'), { ...needs, words: 'export' });
  add('File', 'Download FASTA (this file)', act('saveFASTA'), { ...needs, words: 'export' });
  add('File', 'Download FASTA (all open files)', act('saveFASTAall'), { when: state.docs.length > 1, words: 'export' });
  add('File', 'Download FASTA (selection)', act('saveSel'), { when: sel, words: 'export' });
  add('File', 'Export features table (.csv)', act('saveFeatCSV'), needs);
  add('File', 'Export primer list (.csv)', act('savePrimerCSV'), needs);
  add('File', 'Export the map as SVG', act('mapSVG'), { ...needs, words: 'figure image vector' });
  add('File', 'Export the map as PNG', act('mapPNG'), { ...needs, words: 'figure image picture' });
  add('File', 'Export or print with title block…', act('exportDlg'), { ...needs, words: 'figure pdf' });
  state.docs.forEach(x => { if (x.id !== state.activeId) add('File', `Switch to ${x.name}`, () => setActive(x.id), { words: 'tab open file ' + x.seq.length + ' bp' }); });
  // editing
  add('Edit', 'Undo', () => doUndo(), { keys: 'Ctrl+Z', ...needs });
  add('Edit', 'Redo', () => doRedo(), { keys: 'Ctrl+Y', ...needs });
  add('Edit', 'Insert sequence…', act('insertSeq'), { ...needs, words: 'paste add type' });
  add('Edit', 'Replace selection…', act('replaceSel'), { when: sel });
  add('Edit', 'Reverse-complement selection', act('rcSel'), { when: sel });
  add('Edit', 'Reverse-complement the whole sequence', act('rcAll'), { ...needs, words: 'flip invert' });
  add('Edit', 'Set origin at the cursor', act('setOrigin'), { when: !!(d && d.circular), words: 'rotate start' });
  add('Edit', 'Switch circular / linear', act('toggleTopo'), { ...needs, words: 'topology plasmid' });
  add('Edit', 'Color selected bases…', act('colorSel'), { when: sel, words: 'colour highlight' });
  add('Edit', 'Clear base colors', act('clearColors'), { when: !!(d && d.colorRanges.length) });
  add('Edit', 'Rename file…', act('rename'), { keys: 'F2', ...needs });
  add('Edit', 'Delete selection…', () => deleteDialog(activeDoc()), { keys: 'Delete', when: sel });
  add('Edit', 'Copy selection', () => copySel(false), { keys: 'Ctrl+C', when: sel });
  add('Edit', 'Copy selection as reverse complement', () => copySel(true), { when: sel });
  add('Select', 'Select everything', () => setSel(d, { start: 0, len: d.seq.length }, 'map'), { keys: 'Ctrl+A', ...needs });
  add('Select', 'Go to position…', act('gotoPos'), { keys: 'Ctrl+G', ...needs });
  add('Select', 'Select range…', act('selRange'), { ...needs, words: 'from to' });
  add('Select', 'Add a feature from the selection…', () => editFeatureDialog(activeDoc(), null), { when: sel, words: 'annotate new' });
  // view
  add('View', 'Map only', view('map'), needs); add('View', 'Sequence only', view('seq'), needs); add('View', 'Map and sequence side by side', view('split'), { ...needs, words: 'split' });
  add('View', 'Circular map', mtype('circular'), { when: !!(d && d.circular) }); add('View', 'Linear map', mtype('linear'), needs);
  add('View', 'Fit the whole map', () => fitMap(), { keys: 'F', ...needs, words: 'zoom reset' });
  add('View', 'Zoom in', () => mapZoom(1.35), { keys: '+', ...needs }); add('View', 'Zoom out', () => mapZoom(1 / 1.35), { keys: '−', ...needs });
  add('View', 'Show or hide the side panel', () => togglePanel(), { keys: 'Ctrl+B' });
  add('View', 'Small map over the sequence', () => toggleMini(), { keys: 'Ctrl+M', ...needs });
  add('View', isDarkTheme() ? 'Switch to the light theme' : 'Switch to the dark theme', () => toggleTheme(), { words: 'dark light mode appearance' });
  [['features', 'Features'], ['primers', 'Primers'], ['enzymes', 'Enzymes'], ['find', 'Find'], ['notes', 'Notes'], ['traces', 'Traces'], ['tools', 'Tools']].forEach(([t, n]) => add('Panel', `Open the ${n} panel`, tab(t), { ...needs, words: 'side tab' }));
  // tools
  add('Tools', 'Find common features (auto-annotate)…', () => autoAnnotateDialog(activeDoc()), { ...needs, words: 'library detect annotate tags promoters resistance' });
  add('Tools', 'Assembly: Gibson, In-Fusion, overlap PCR…', () => assemblyDialog(), { ...needs, words: 'primers overlap' });
  add('Tools', 'Cloning: restriction enzymes and ligation…', () => cloningDialog('rl'), { ...needs, words: 'digest ligate insert vector sticky' });
  add('Tools', 'Cloning: Golden Gate (BsaI, BsmBI, BbsI, SapI)…', () => cloningDialog('gg'), { ...needs, words: 'type iis overhang moclo' });
  add('Tools', 'Allelic exchange: deletion or replacement construct…', () => allelicDialog(), { when: state.docs.length > 0, words: 'knockout suicide vector pk18mobsacb arms homology sucrose' });
  add('Tools', 'Primer Forge: PCR and sequencing primers', () => pfOpen(), { keys: 'P', ...needs, words: 'oligo design tm' });
  add('Tools', 'Compare two sequences…', () => compareDialog(), { when: state.docs.length > 0, words: 'align diff parent derivative' });
  // help
  add('Help', 'Settings…', () => settingsDialog(), { words: 'preferences options' });
  add('Help', 'Keyboard shortcuts', () => cheatSheet(), { keys: '?' });
  add('Help', 'Help', () => helpDialog(), { words: 'about guide' });
  return C;
}
// things found by what is typed: a position, features, enzyme sites of the open file
function paletteLazy(q) {
  const d = activeDoc(), out = [], t = q.trim().toLowerCase(); if (!d || !t) return out;
  if (/^\d[\d,]*$/.test(t)) { const p = +t.replace(/,/g, ''); if (p >= 1 && p <= d.seq.length) out.push({ id: 'pos:' + p, group: 'Go to', title: `Go to base ${fmt(p)}`, run: () => setSel(d, { start: p - 1, len: 0 }, 'panel') }); }
  if (t.length < 2) return out;
  let k = 0;
  for (const f of d.features) {
    if (f.type === 'source' || !(f.name || '').toLowerCase().includes(t)) continue;
    out.push({ id: 'feat:' + f.id, group: 'Feature', title: f.name, sub: `${f.type} · ${fmt(f.start + 1)}..${fmt(mod(f.start + f.len - 1, d.seq.length) + 1)}`, run: () => { setSel(d, { start: f.start, len: f.len }, 'panel'); state.mapFeat = f.id; focusItem('features', f.id); } });
    if (++k >= 12) break;
  }
  const names = ENZYMES.filter(e => e.name.toLowerCase().includes(t)).slice(0, 6);
  if (names.length) { const sites = findEnzymeSites(d); names.forEach(e => { const s = sites[e.name] || []; if (s.length) out.push({ id: 'enz:' + e.name, group: 'Enzyme', title: `${e.name} · go to the ${s.length > 1 ? 'first of ' + s.length + ' sites' : 'site'}`, sub: e.site, run: () => setSel(d, { start: s[0].pos, len: s[0].len }, 'panel') }); }); }
  return out;
}
const paletteSub = (k, s) => { let i = 0; for (const c of s) if (c === k[i]) i++; return i === k.length; };       // are the letters of k found in s in order?
function paletteRank(list, q) {
  const toks = q.toLowerCase().split(/\s+/).filter(Boolean); if (!toks.length) return list;
  const out = [];
  for (const c of list) {
    const t = c.title.toLowerCase(), hay = `${t} ${c.group.toLowerCase()} ${(c.words || '').toLowerCase()} ${(c.sub || '').toLowerCase()}`; let s = 0, ok = true;
    for (const k of toks) { if (t.startsWith(k)) s += 0; else if (t.includes(' ' + k)) s += 1; else if (t.includes(k)) s += 2; else if (hay.includes(k)) s += 4; else if (k.length > 2 && paletteSub(k, t)) s += 7; else { ok = false; break; } }
    if (ok) out.push({ c, s });
  }
  return out.sort((a, b) => a.s - b.s).map(x => x.c);                    // the sort is stable: ties keep the order of the list
}
function paletteMark(title, q) {
  const t = title.toLowerCase(), iv = [];
  q.toLowerCase().split(/\s+/).filter(Boolean).forEach(k => { const i = t.indexOf(k); if (i >= 0) iv.push([i, i + k.length]); });
  iv.sort((a, b) => a[0] - b[0]); const m = []; iv.forEach(x => { const l = m[m.length - 1]; if (l && x[0] <= l[1]) l[1] = Math.max(l[1], x[1]); else m.push([...x]); });
  let o = '', p = 0; m.forEach(([a, b]) => { o += esc(title.slice(p, a)) + '<mark>' + esc(title.slice(a, b)) + '</mark>'; p = b; }); return o + esc(title.slice(p));
}
function commandPalette() {
  if (!$('#modalback').hidden) { if ($('#modal').classList.contains('palette')) closeModal(null); return; }
  const all = paletteCommands(), recent = LS.get('pmap.palette.recent', []);
  let shown = [], on = 0, q = '';
  const compute = () => {
    if (!q.trim()) { const byId = new Map(all.map(c => [c.id, c])), r = recent.map(id => byId.get(id)).filter(Boolean); return [...r.map(c => ({ ...c, recent: true })), ...all.filter(c => !r.includes(c))]; }
    return paletteRank([...paletteLazy(q), ...all], q).slice(0, 60);
  };
  openModal({ title: 'Command palette', cls: 'palette', buttons: [], body: `<input id="pkQ" type="text" placeholder="Type a command, a gene or feature, an enzyme, a position or a file…" autocomplete="off" spellcheck="false" aria-label="Command palette" aria-controls="pkList"><div class="pk-list" id="pkList" role="listbox"></div>`,
    onOpen: m => {
      const input = $('#pkQ', m), list = $('#pkList', m);
      const run = c => { if (!c) return; if (!String(c.id).startsWith('pos:') && !String(c.id).startsWith('feat:') && !String(c.id).startsWith('enz:')) { LS.set('pmap.palette.recent', [c.id, ...recent.filter(x => x !== c.id)].slice(0, 5)); } closeModal(null); setTimeout(() => { try { c.run(); } catch (e) { toast('That command failed: ' + e.message, true); } }, 40); };
      const draw = () => {
        shown = compute(); on = Math.min(on, Math.max(0, shown.length - 1));
        list.innerHTML = shown.length ? shown.map((c, i) => `<div class="pk-item ${i === on ? 'on' : ''}" role="option" id="pk${i}" aria-selected="${i === on}" data-i="${i}"><span class="pk-t">${paletteMark(c.title, q)}${c.sub ? ` <span class="pk-sub">${esc(c.sub)}</span>` : ''}</span>${c.keys ? `<span class="pk-keys">${c.keys.split('+').map(k => `<kbd>${esc(k)}</kbd>`).join('')}</span>` : ''}<span class="pk-g">${c.recent ? 'Recent' : esc(c.group)}</span></div>`).join('') : `<div class="pk-empty">Nothing matches “${esc(q)}”.</div>`;
        input.setAttribute('aria-activedescendant', shown.length ? 'pk' + on : '');
        list.querySelectorAll('.pk-item').forEach(el => { el.onmousemove = () => { if (+el.dataset.i !== on) { on = +el.dataset.i; list.querySelectorAll('.pk-item').forEach(x => { x.classList.toggle('on', +x.dataset.i === on); x.setAttribute('aria-selected', +x.dataset.i === on); }); } }; el.onclick = () => run(shown[+el.dataset.i]); });
      };
      const move = d => { if (!shown.length) return; on = (on + d + shown.length) % shown.length; list.querySelectorAll('.pk-item').forEach(x => { const a = +x.dataset.i === on; x.classList.toggle('on', a); x.setAttribute('aria-selected', a); if (a) x.scrollIntoView({ block: 'nearest' }); }); input.setAttribute('aria-activedescendant', 'pk' + on); };
      input.oninput = () => { q = input.value; on = 0; draw(); };
      input.onkeydown = e => {
        if (e.key === 'ArrowDown') { e.preventDefault(); move(1); } else if (e.key === 'ArrowUp') { e.preventDefault(); move(-1); }
        else if (e.key === 'Enter') { e.preventDefault(); run(shown[on]); }
        else if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'k') { e.preventDefault(); e.stopPropagation(); closeModal(null); } // stopPropagation: otherwise the global Ctrl+K handler sees a closed dialog and opens it again
        else if (e.key === 'PageDown') { e.preventDefault(); move(6); } else if (e.key === 'PageUp') { e.preventDefault(); move(-6); }
      };
      draw();
    } });
}
