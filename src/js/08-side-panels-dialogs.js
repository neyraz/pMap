/* ============================================================
   SIDE PANELS & DIALOGS
   ============================================================ */
function bindEmpty(el, acts) { el.querySelectorAll('[data-ea]').forEach(b => { if (acts[b.dataset.ea]) b.onclick = () => acts[b.dataset.ea](); }); }
function renderSide() {
  const body = $('#sidebody'); const doc = activeDoc();
  if (!doc) { body.innerHTML = emptyHTML(EICO.file, 'No file open', 'Open a file to see its features, primers and enzymes.', [['open', 'Open files…', 1]]); bindEmpty(body, { open: () => openFilePicker(null, handleFiles) }); return; }
  const keepScroll = body.scrollTop;
  const fn = { features: panelFeatures, primers: panelPrimers, enzymes: panelEnzymes, find: panelFind, notes: panelNotes, tools: panelTools, traces: panelTraces }[state.tab] || panelFeatures;
  body.innerHTML = ''; fn(body, doc); body.scrollTop = keepScroll;
  bindEmpty(body, { annotate: () => autoAnnotateDialog(doc), addfeat: () => editFeatureDialog(doc, null), importf: () => importFeaturesDialog(doc), design: () => pfOpen(doc._sel?.len ? 'pcr' : 'seq', { load: true }), check: () => pfOpen('check', { load: true, run: true, all: true }), newprimer: () => editPrimerDialog(doc, null), addcomment: () => editCommentDialog(doc, null, Math.min(doc._sel?.start || 0, Math.max(0, doc.seq.length - 1))), clearq: () => { state.enzQuery = ''; state.enzShowNon = false; renderSide(); }, showall: () => { state.settings.enzFilter = 'all'; saveSettings(); SV.key = ''; renderAll(); }, orf50: () => { state.settings.orfMin = 50; saveSettings(); renderSide(); renderViews(); }, mm2: () => { state.find.mm = 2; runFind(); }, ab1: () => openFilePicker('.ab1,.abi', handleFiles), clearff: () => { state.featFilter = ''; renderSide(); } });
  const hk = { features: 'feature', primers: 'primer' }[state.tab]; // hovering a list item outlines it on the map
  if (hk) body.querySelectorAll('[data-item]').forEach(it => { it.addEventListener('mouseenter', () => setMapHL(hk + '|' + it.dataset.item)); it.addEventListener('mouseleave', () => setMapHL(null)); });
}
const strandIcon = s => s === 1 ? '→' : s === -1 ? '←' : '·';
function otherDocsOptions(doc) { return state.docs.filter(d => d.id !== doc.id).map(d => `<option value="${d.id}">${esc(d.name)}</option>`).join(''); }

/* ---------------- Features ---------------- */
function panelFeatures(el, doc) {
  const n = doc.seq.length; const q = (state.featFilter || '').toLowerCase(); const chk = state.checked.features;
  const list = doc.features.map((f, i) => ({ f, i })).filter(({ f }) => !q || f.name.toLowerCase().includes(q) || f.type.toLowerCase().includes(q)).sort((a, b) => a.f.start - b.f.start);
  el.innerHTML = `
  <div class="sec"><div class="row between"><h3>Features (${doc.features.length})</h3><div class="row"><button class="btn sm primary" id="fAdd">+ Add</button><button class="btn sm" id="fImport">Import…</button></div></div>
  <div class="row" style="margin-bottom:8px"><input type="search" id="fFilter" placeholder="Filter by name or type" value="${esc(state.featFilter || '')}" style="flex:1"></div>
  ${list.length ? `<div class="list" id="fList">${list.map(({ f }) => `
    <div class="item ${state.focus.features === f.id ? 'on' : ''} ${f.visible === false ? 'hiddenf' : ''}" data-item="${f.id}" style="grid-template-columns:auto auto 1fr auto auto">
      <input type="checkbox" data-chk="${f.id}" ${chk.has(f.id) ? 'checked' : ''} aria-label="Select ${esc(f.name)}">
      <button class="swatch" data-color="${f.id}" style="background:${featColor(f)}" title="${state.settings.colorMode === 'type' ? 'Colors follow the feature type (Settings → Feature colors). Click to change this feature’s own color.' : 'Change color'}"></button>
      <div style="min-width:0"><div class="nm">${esc(f.name)}</div><div class="sub">${esc(f.type)} · ${fmtRange(f, n)} · ${fmt(f.len)} bp ${strandIcon(f.strand)}</div></div>
      <button class="eye" data-eye="${f.id}" title="${f.visible === false ? 'Show' : 'Hide'} on map">${f.visible === false ? '○' : '●'}</button>
      <button class="eye" data-edit="${f.id}" title="Edit">✎</button>
      ${f.type === 'CDS' || f.translate ? protStrip(doc, f) : ''}
    </div>`).join('')}</div>` : q && doc.features.length ? emptyHTML(EICO.find, 'No feature matches the filter', `Nothing is called or typed “${esc(state.featFilter)}”.`, [['clearff', 'Clear the filter']]) : emptyHTML(EICO.feat, 'No features yet', 'Find known parts (promoters, resistance genes, origins, tags) automatically, or select bases on the map and add your own.', [['annotate', 'Auto-annotate…', 1], ['addfeat', doc._sel?.len ? 'Add from selection' : '+ Add feature'], ['importf', 'Import…']])}
  </div>
  <div class="sec card" id="fBulk" ${chk.size ? '' : 'hidden'}>
    <div class="row between"><b>${chk.size} selected</b><button class="btn sm ghost" id="fNone">Clear</button></div>
    <div class="row" style="margin-top:8px">${state.docs.length > 1 ? `<select id="fDest">${otherDocsOptions(doc)}</select><button class="btn sm" id="fCopy">Copy to file</button>` : '<span class="small">Open another file to copy features into it.</span>'}</div>
    <div class="row" style="margin-top:6px"><button class="btn sm" id="fLib">Add to library</button><button class="btn sm" id="fShowAll">Show/hide</button><button class="btn sm danger" id="fDel">Delete</button></div>
  </div>
  <div class="row"><label class="small"><input type="checkbox" id="fAll"> Select all shown</label></div>`;
  $('#fFilter', el).addEventListener('input', e => { state.featFilter = e.target.value; const pos = e.target.selectionStart; renderSide(); const f = $('#fFilter'); f.focus(); f.setSelectionRange(pos, pos); });
  $('#fAdd', el).onclick = () => editFeatureDialog(doc, null);
  $('#fImport', el).onclick = () => importFeaturesDialog(doc);
  $('#fAll', el).onchange = e => { list.forEach(({ f }) => e.target.checked ? chk.add(f.id) : chk.delete(f.id)); renderSide(); };
  el.querySelectorAll('.item').forEach(it => it.addEventListener('click', e => {
    if (e.target.closest('input,button')) return; const f = doc.features.find(x => x.id === it.dataset.item); state.focus.features = f.id; state.mapFeat = f.id;
    setSel(doc, { start: f.start, len: f.len }, 'panel'); el.querySelectorAll('.item').forEach(x => x.classList.toggle('on', x === it));
  }));
  el.querySelectorAll('.item').forEach(it => it.addEventListener('dblclick', e => { if (!e.target.closest('input,button')) editFeatureDialog(doc, doc.features.find(x => x.id === it.dataset.item)); }));
  el.querySelectorAll('[data-chk]').forEach(c => c.onchange = () => { c.checked ? chk.add(c.dataset.chk) : chk.delete(c.dataset.chk); renderSide(); });
  el.querySelectorAll('[data-eye]').forEach(b => b.onclick = () => { const f = doc.features.find(x => x.id === b.dataset.eye); f.visible = f.visible === false; if (f.visible) f.userShown = true; SV.key = ''; doc.dirty = true; renderAll(); });
  el.querySelectorAll('[data-edit]').forEach(b => b.onclick = () => editFeatureDialog(doc, doc.features.find(x => x.id === b.dataset.edit)));
  el.querySelectorAll('[data-prot]').forEach(b => b.onclick = () => showTranslation(doc, doc.features.find(x => x.id === b.dataset.prot)));
  el.querySelectorAll('[data-color]').forEach(b => b.onclick = e => quickColor(e, doc.features.find(x => x.id === b.dataset.color)?.color, col => { const f = doc.features.find(x => x.id === b.dataset.color); pushUndo(doc, 'Feature color'); f.color = col; afterEdit(); }));
  const sel = () => doc.features.filter(f => chk.has(f.id));
  if (chk.size) {
    $('#fNone', el).onclick = () => { chk.clear(); renderSide(); };
    $('#fDel', el).onclick = async () => { if (!await confirmBox(`Delete ${chk.size} feature(s)?`, 'Delete')) return; pushUndo(doc, 'Delete features'); doc.features = doc.features.filter(f => !chk.has(f.id)); chk.clear(); afterEdit('Features deleted'); };
    $('#fShowAll', el).onclick = () => { const s = sel(); const vis = s.some(f => f.visible === false); s.forEach(f => f.visible = vis); SV.key = ''; renderAll(); };
    $('#fLib', el).onclick = () => { importLibraryEntries(sel().map(f => ({ name: f.name, type: f.type, seq: featSeq(doc, f), color: f.color, notes: f.notes }))); toast(`Added ${chk.size} feature(s) to the library`); };
    const cp = $('#fCopy', el); if (cp) cp.onclick = () => { const dst = state.docs.find(d => d.id === $('#fDest', el).value); pushUndo(dst, 'Copy features'); const r = transferFeatures(doc, dst, sel()); bump(dst); dst.dirty = true; renderTabs(); toast(`Copied ${r.added} feature(s) to ${dst.name}${r.missing.length ? `. Not found in target: ${r.missing.slice(0, 5).join(', ')}` : ''}`, !r.added); };
  }
}
function quickColor(e, cur, cb) {
  const m = $('#ctxmenu'); m.innerHTML = `<div class="mlabel">Color</div><div class="palette" style="padding:4px 8px 8px;max-width:200px">${SOFT_COLORS.map(c => `<button data-c="${c}" style="background:${c}" class="${c === cur ? 'on' : ''}" aria-label="${c}"></button>`).join('')}<input type="color" id="qcCustom" value="${toHex(cur) || '#8fb5de'}" title="Custom color" style="width:28px;height:22px;padding:0;border:0;background:none"></div>`;
  m.hidden = false; m.style.left = Math.min(e.clientX, innerWidth - 220) + 'px'; m.style.top = Math.min(e.clientY + 8, innerHeight - 120) + 'px';
  m.querySelectorAll('[data-c]').forEach(b => b.onclick = () => { m.hidden = true; cb(b.dataset.c); });
  $('#qcCustom', m).onchange = ev => { m.hidden = true; cb(ev.target.value); };
  e.stopPropagation();
}
function paletteHTML(id, cur) { return `<div class="palette" id="${id}">${SOFT_COLORS.map(c => `<button type="button" data-c="${c}" style="background:${c}" class="${c === cur ? 'on' : ''}" aria-label="${c}"></button>`).join('')}<input type="color" data-custom value="${toHex(cur) || '#8fb5de'}" title="Custom color" style="width:30px;height:22px;padding:0;border:0;background:none"></div>`; }
function bindPalette(m, id, onPick) { const p = $('#' + id, m); let val = null; p.querySelectorAll('[data-c]').forEach(b => b.onclick = () => { p.querySelectorAll('[data-c]').forEach(x => x.classList.remove('on')); b.classList.add('on'); val = b.dataset.c; onPick && onPick(val); }); $('[data-custom]', p).oninput = e => { p.querySelectorAll('[data-c]').forEach(x => x.classList.remove('on')); val = e.target.value; onPick && onPick(val); }; return () => val; }

async function editFeatureDialog(doc, f) {
  const n = doc.seq.length; const isNew = !f;
  if (isNew && !(doc._sel && doc._sel.len)) return toast('Select the bases for the new feature first (drag in the map or sequence).');
  const base = f || { name: 'New feature', type: 'misc_feature', start: doc._sel.start, len: doc._sel.len, strand: 1, color: null, notes: '', quals: {}, translate: false };
  let color = base.color || defaultColor(base.type);
  const end = mod(base.start + base.len - 1, n) + 1;
  const qtxt = Object.entries(base.quals || {}).map(([k, v]) => `${k}=${v}`).join('\n');
  let getColor;
  const res = await openModal({
    title: isNew ? 'Add feature' : 'Edit feature', body: `
    <div class="grid2"><label class="field"><span>Name</span><input type="text" id="feName" value="${esc(base.name)}"></label>
    <label class="field"><span>Type</span><select id="feType">${FEATURE_TYPES.concat(FEATURE_TYPES.includes(base.type) ? [] : [base.type]).map(t => `<option ${t === base.type ? 'selected' : ''}>${esc(t)}</option>`).join('')}</select></label></div>
    <div class="grid3"><label class="field"><span>Start</span><input type="number" id="feStart" min="1" max="${n}" value="${base.start + 1}"></label>
    <label class="field"><span>End</span><input type="number" id="feEnd" min="1" max="${n}" value="${end}"></label>
    <label class="field"><span>Direction</span><select id="feStrand"><option value="1" ${base.strand === 1 ? 'selected' : ''}>Forward →</option><option value="-1" ${base.strand === -1 ? 'selected' : ''}>Reverse ←</option><option value="0" ${!base.strand ? 'selected' : ''}>None</option></select></label></div>
    <div class="field"><span>Color</span>${paletteHTML('fePal', color)}</div>
    <label class="row" style="margin-bottom:8px"><input type="checkbox" id="feTrans" ${base.translate ? 'checked' : ''}> Show translation in sequence view</label>
    <label class="field"><span>Notes</span><textarea id="feNotes" rows="3">${esc(base.notes)}</textarea></label>
    <label class="field"><span>Other qualifiers (one per line, key=value)</span><textarea id="feQuals" rows="3" class="mono" style="font-size:12px">${esc(qtxt)}</textarea></label>
    ${!isNew ? `<div class="small">Length ${fmt(base.len)} bp${base.len % 3 === 0 && base.type === 'CDS' ? ` · ${fmt(base.len / 3 - 1)} aa` : ''}</div>` : ''}`,
    buttons: [...(!isNew ? [{ label: 'Delete', danger: true, value: 'delete' }] : []), { label: 'Cancel', value: null }, {
      label: isNew ? 'Add feature' : 'Save', primary: true, action: m => {
        const s = +$('#feStart', m).value, e = +$('#feEnd', m).value; if (!(s >= 1 && s <= n && e >= 1 && e <= n)) { toast(`Start and end must be between 1 and ${fmt(n)}.`, true); return false; }
        if (e < s && !doc.circular) { toast('End must be after start on a linear sequence.', true); return false; }
        const quals = {}; $('#feQuals', m).value.split('\n').forEach(l => { const i = l.indexOf('='); if (i > 0) quals[l.slice(0, i).trim()] = l.slice(i + 1).trim(); });
        state._fe = { name: $('#feName', m).value.trim() || 'feature', type: $('#feType', m).value, start: s - 1, len: e >= s ? e - s + 1 : n - s + 1 + e, strand: +$('#feStrand', m).value, color: getColor() || color, translate: $('#feTrans', m).checked, notes: $('#feNotes', m).value.trim(), quals };
      }
    }], onOpen: m => { getColor = bindPalette(m, 'fePal'); $('#feType', m).onchange = e => { if (!getColor()) { color = defaultColor(e.target.value); } }; }
  });
  if (res === 'delete') { pushUndo(doc, 'Delete feature'); doc.features = doc.features.filter(x => x !== f); afterEdit('Feature deleted'); return; }
  if (!res || !state._fe) return; const v = state._fe; state._fe = null;
  pushUndo(doc, isNew ? 'Add feature' : 'Edit feature');
  if (isNew) { const nf = mkFeature(v); doc.features.push(nf); state.focus.features = nf.id; } else Object.assign(f, v);
  afterEdit(isNew ? `Added feature “${v.name}”` : 'Feature updated');
}

async function importFeaturesDialog(doc) {
  const others = state.docs.filter(d => d.id !== doc.id);
  let src = others[0] || null; let mode = others.length ? 'doc' : 'file';
  const draw = (m) => {
    const b = $('#ifBody', m);
    if (!src) { b.innerHTML = `<div class="empty">Choose a source above.</div>`; return; }
    b.innerHTML = `<div class="small" style="margin-bottom:6px">Source: <b>${esc(src.name)}</b> (${fmt(src.seq.length)} bp). Features are placed where their exact sequence is found in <b>${esc(doc.name)}</b> (either strand).</div>
      <div class="row" style="margin-bottom:6px"><label class="small"><input type="checkbox" id="ifAll" checked> all</label></div>
      <div class="list" style="max-height:300px;overflow:auto">${src.features.map(f => `<label class="item" style="grid-template-columns:auto auto 1fr auto"><input type="checkbox" data-f="${f.id}" checked><span class="swatch" style="background:${f.color}"></span><span class="nm">${esc(f.name)} <span class="sub">${esc(f.type)} · ${fmt(f.len)} bp</span></span><span></span></label>`).join('') || '<div class="empty">No features in this source.</div>'}
      ${src.primers.length ? `<div class="item" style="grid-template-columns:auto 1fr"><input type="checkbox" id="ifPrimers" checked><span>Also copy ${src.primers.length} primer(s)</span></div>` : ''}</div>`;
    const all = $('#ifAll', m); all && (all.onchange = () => b.querySelectorAll('[data-f]').forEach(c => c.checked = all.checked));
  };
  const res = await openModal({
    title: 'Import features and primers', wide: true, body: `
    <div class="tabs2" id="ifTabs"><button data-m="doc" ${others.length ? '' : 'disabled'}>From an open file</button><button data-m="file">From a file (pLannotate, GenBank, .dna, CSV)</button></div>
    <div id="ifSrc"></div><div id="ifBody"></div>`,
    buttons: [{ label: 'Cancel', value: null }, { label: 'Import selected', primary: true, action: m => { if (!src) { toast('Choose a source first.', true); return false; } state._if = { ids: new Set([...m.querySelectorAll('[data-f]:checked')].map(c => c.dataset.f)), primers: $('#ifPrimers', m)?.checked }; } }],
    onOpen: m => {
      const setMode = md => {
        mode = md; m.querySelectorAll('#ifTabs button').forEach(b => b.classList.toggle('on', b.dataset.m === md));
        const s = $('#ifSrc', m);
        if (md === 'doc') { s.innerHTML = `<label class="field"><span>Open file</span><select id="ifDoc">${others.map(d => `<option value="${d.id}">${esc(d.name)}</option>`).join('')}</select></label>`; src = others[0]; $('#ifDoc', m).onchange = e => { src = others.find(d => d.id === e.target.value); draw(m); }; }
        else { src = null; s.innerHTML = `<p class="small">Run your plasmid on <b>pLannotate</b> (plannotate.barricklab.org), download the GenBank (.gbk) or CSV report, and choose it here. Any GenBank, SnapGene .dna or feature CSV (columns: name, type, start, end, strand or sequence) also works.</p><button class="btn" id="ifPick">Choose file…</button> <span class="small" id="ifName"></span>`;
          $('#ifPick', m).onclick = () => openFilePicker('.gb,.gbk,.genbank,.dna,.csv,.tsv,.txt,.embl', async fl => {
            const f = fl[0]; $('#ifName', m).textContent = f.name;
            try { const r = await parseFile(f); if (r.docs) { src = r.docs[0]; draw(m); } else if (r.table) { closeModal(null); applyFeatureTable(doc, r.table, f.name); } else toast('That file has no features.', true); } catch (e) { toast(e.message, true); }
          });
        }
        draw(m);
      };
      m.querySelectorAll('#ifTabs button').forEach(b => b.onclick = () => setMode(b.dataset.m)); setMode(mode);
    }
  });
  if (!res || !state._if || !src) return; const { ids, primers } = state._if; state._if = null;
  pushUndo(doc, 'Import features');
  const r = transferFeatures(src, doc, src.features.filter(f => ids.has(f.id)));
  let pr = { added: 0 }; if (primers) pr = transferPrimers(src, doc, src.primers);
  afterEdit(); toast(`Imported ${r.added} feature(s)${pr.added ? ` and ${pr.added} primer(s)` : ''}${r.missing.length ? `. Not found: ${r.missing.slice(0, 4).join(', ')}${r.missing.length > 4 ? '…' : ''}` : ''}`);
}

/* ---------------- Primers ---------------- */
function primerTailHTML(doc, p) {
  const sites = primerSites(doc, p.seq); const ann = sites.length ? Math.max(...sites.map(s => s.len)) : p.seq.length; const t = p.seq.length - ann;
  return `<span class="tail">${esc(p.seq.slice(0, t))}</span>${esc(p.seq.slice(t))}`;
}
function panelPrimers(el, doc) {
  const chk = state.checked.primers; const T = state.settings.tm;
  const rows = doc.primers.map(p => { const st = primerStats(p.seq, T); const sites = primerSites(doc, p.seq); return { p, st, sites }; });
  const foc = rows.find(r => r.p.id === state.focus.primers);
  el.innerHTML = `
  <div class="sec"><div class="row between"><h3>Primers (${doc.primers.length})</h3><div class="row"><button class="btn sm primary" id="pNew">+ New</button><button class="btn sm" id="pDesign" title="Design PCR or sequencing primers in Primer Forge (P)">Design…</button>${doc.primers.length ? '<button class="btn sm" id="pCheck" title="Score every primer of this file in Primer Forge’s Oligo Check: Tm, 3′ end, hairpins, dimers, pairs and other binding sites">Check all</button>' : ''}</div></div>
  <div class="row" style="margin-bottom:8px"><button class="btn sm" id="pFwd">Forward from selection</button><button class="btn sm" id="pRev">Reverse from selection</button></div>
  ${foc ? primerDetailHTML(doc, foc) : ''}
  ${rows.length ? `<div class="list">${rows.map(({ p, st, sites }) => `
    <div class="item ${state.focus.primers === p.id ? 'on' : ''}" data-item="${p.id}" style="grid-template-columns:auto auto 1fr auto">
      <input type="checkbox" data-chk="${p.id}" ${chk.has(p.id) ? 'checked' : ''} aria-label="Select ${esc(p.name)}">
      <button class="swatch" data-color="${p.id}" style="background:${p.color || THEME.primer || '#4e9a74'}" title="Change color"></button>
      <div style="min-width:0"><div class="nm">${esc(p.name)}</div><div class="sub mono">${primerTailHTML(doc, p)}</div></div>
      <div class="meta">${st.tm.toFixed(1)} °C<br>${p.seq.length} nt · ${sites.length ? sites.length + (sites.length === 1 ? ' site' : ' sites') : '<span style="color:var(--bad-ink)">no site</span>'}</div>
    </div>`).join('')}</div>` : emptyHTML(EICO.primer, 'No primers yet', doc._sel?.len ? 'Design PCR primers for the selected region, or add one from the selection with the buttons above.' : 'Select a region on the map to design PCR primers for it, or design sequencing primers along the whole construct.', [['design', 'Design primers…', 1], ['newprimer', '+ New primer']])}</div>
  <div class="sec card" ${chk.size ? '' : 'hidden'}>
    <div class="row between"><b>${chk.size} selected</b><button class="btn sm ghost" id="pNone">Clear</button></div>
    <div class="row" style="margin-top:8px"><button class="btn sm" id="pPCR" ${chk.size === 2 ? '' : 'disabled'} title="Select exactly two primers">Simulate PCR</button><button class="btn sm" id="pPair" ${chk.size === 2 ? '' : 'disabled'}>Check pair</button><button class="btn sm danger" id="pDel">Delete</button></div>
    ${state.docs.length > 1 ? `<div class="row" style="margin-top:6px"><select id="pDest">${otherDocsOptions(doc)}</select><button class="btn sm" id="pCopy">Copy to file</button></div>` : ''}
  </div>
  <div class="sec"><h3>Tm conditions</h3>
    <div class="grid2"><label class="field"><span>Na⁺ / K⁺ (mM)</span><input type="number" step="1" min="0" data-tm="na" value="${T.na}"></label><label class="field"><span>Mg²⁺ (mM)</span><input type="number" step="0.1" min="0" data-tm="mg" value="${T.mg}"></label>
    <label class="field" title="Concentration of EACH dNTP; all four together bind Mg²⁺"><span>dNTP, each (mM)</span><input type="number" step="0.05" min="0" data-tm="dntp" data-x4="1" value="${+(T.dntp / 4).toFixed(4)}"></label><label class="field"><span>Primer (nM)</span><input type="number" step="10" min="1" data-tm="oligo" value="${T.oligo}"></label>
    <label class="field"><span>DMSO (%)</span><input type="number" step="0.5" min="0" data-tm="dmso" value="${T.dmso || 0}"></label><label class="field"><span>Formamide (%)</span><input type="number" step="1" min="0" data-tm="fmd" value="${T.fmd || 0}"></label>
    <label class="field" style="grid-column:1/-1"><span>Salt correction</span><select data-tm="salt">${[['SL98', 'SantaLucia 1998 + von Ahsen Mg²⁺ (as Primer3)'], ['OW08', 'Owczarzy 2008 (best with Mg²⁺)'], ['OW04', 'Owczarzy 2004 (Na⁺ only)'], ['SCH', 'Schildkraut–Lifson 1965']].map(([v, l]) => `<option value="${v}"${(T.salt || 'SL98') === v ? ' selected' : ''}>${l}</option>`).join('')}</select></label>
    <label class="field"><span>Min. 3′ annealing (nt)</span><input type="number" min="8" max="40" id="pMinAnn" value="${state.settings.minAnneal}"></label></div>
    <p class="small">Tm and hairpin/dimer ΔG come from Primer Forge’s engine: SantaLucia (1998) nearest-neighbour values with the salt correction above, the same model and numbers as Primer3. These conditions are shared with Primer Forge. Defaults (50 mM Na⁺, no Mg²⁺) give values close to common primer tools; enter your PCR buffer’s Mg²⁺ and dNTPs for annealing estimates. Primer 5′ tails that do not anneal are shown in lowercase.</p></div>`;
  $('#pNew', el).onclick = () => editPrimerDialog(doc, null);
  $('#pDesign', el).onclick = () => pfOpen(doc._sel?.len ? 'pcr' : 'seq', { load: true }); const pc0 = $('#pCheck', el); pc0 && (pc0.onclick = () => pfOpen('check', { load: true, run: true, all: true }));
  $('#pFwd', el).onclick = () => primerFromSel(doc, 1); $('#pRev', el).onclick = () => primerFromSel(doc, -1);
  el.querySelectorAll('.item').forEach(it => it.addEventListener('click', e => { if (e.target.closest('input,button')) return; const p = doc.primers.find(x => x.id === it.dataset.item); state.focus.primers = p.id; const s = primerSites(doc, p.seq)[0]; if (s) setSel(doc, { start: s.start, len: s.len }, 'panel'); renderSide(); }));
  el.querySelectorAll('.item').forEach(it => it.addEventListener('dblclick', e => { if (!e.target.closest('input,button')) editPrimerDialog(doc, doc.primers.find(x => x.id === it.dataset.item)); }));
  el.querySelectorAll('[data-chk]').forEach(c => c.onchange = () => { c.checked ? chk.add(c.dataset.chk) : chk.delete(c.dataset.chk); renderSide(); });
  el.querySelectorAll('[data-color]').forEach(b => b.onclick = e => { const p = doc.primers.find(x => x.id === b.dataset.color); quickColor(e, p.color, col => { pushUndo(doc, 'Primer color'); p.color = col; afterEdit(); }); });
  el.querySelectorAll('[data-tm]').forEach(i => i.onchange = () => { const k = i.dataset.tm; state.settings.tm[k] = k === 'salt' ? i.value : Math.max(0, +i.value || 0) * (i.dataset.x4 ? 4 : 1); saveSettings(); pfPushBuffer(); SV.key = ''; renderSide(); updateStatus(); });
  $('#pMinAnn', el).onchange = e => { state.settings.minAnneal = clamp(+e.target.value, 8, 40); saveSettings(); state.docs.forEach(bump); SV.key = ''; renderAll(); };
  el.querySelectorAll('[data-site]').forEach(b => b.onclick = () => { const [s, l] = b.dataset.site.split(':').map(Number); setSel(doc, { start: s, len: l }, 'panel'); });
  const det = $('#pEditFoc', el); det && (det.onclick = () => editPrimerDialog(doc, foc.p)); const an = $('#pAnalyze', el); an && (an.onclick = () => pfOpen('check', { load: true, run: true, all: true, analyze: foc.p.id }));
  const cpy = $('#pCopySeq', el); cpy && (cpy.onclick = () => copyText(foc.p.seq, 'Primer sequence copied'));
  if (chk.size) {
    const sel = doc.primers.filter(p => chk.has(p.id));
    $('#pNone', el).onclick = () => { chk.clear(); renderSide(); };
    $('#pDel', el).onclick = async () => { if (!await confirmBox(`Delete ${sel.length} primer(s)?`, 'Delete')) return; pushUndo(doc, 'Delete primers'); doc.primers = doc.primers.filter(p => !chk.has(p.id)); chk.clear(); afterEdit('Primers deleted'); };
    $('#pPCR', el).onclick = () => runPCR(doc, sel[0], sel[1]);
    $('#pPair', el).onclick = () => { const h = bestDuplex(sel[0].seq, sel[1].seq); const a = primerStats(sel[0].seq, T), b = primerStats(sel[1].seq, T); openModal({ title: 'Primer pair check', body: `<dl class="kv"><dt>${esc(sel[0].name)}</dt><dd>Tm ${a.tm.toFixed(1)} °C</dd><dt>${esc(sel[1].name)}</dt><dd>Tm ${b.tm.toFixed(1)} °C</dd><dt>Tm difference</dt><dd>${Math.abs(a.tm - b.tm).toFixed(1)} °C ${Math.abs(a.tm - b.tm) > 5 ? '<span class="chip warn">large</span>' : '<span class="chip good">ok</span>'}</dd><dt>Cross-dimer</dt><dd>${h.dG < 0 ? `ΔG ${h.dG.toFixed(1)} kcal/mol, ${h.len} bp${h.three ? ' at a 3′ end' : h.dG3 < 0 ? ` (3′ end: ${h.dG3.toFixed(1)})` : ''}` : 'none'} ${h.dG <= -9 ? '<span class="chip bad">risk</span>' : dimerRisk(h) ? '<span class="chip warn">check</span>' : '<span class="chip good">ok</span>'}</dd></dl><p class="small">ΔG at 37 °C with the Tm conditions below. Limits (PREMIER Biosoft): −6 kcal/mol, −5 at a 3′ end; −9 and below is a likely problem. <a href="#" id="pPairPF">Score the pair in Primer Forge</a> for product size, other binding sites and more.</p>`, onOpen: m => { const a = $('#pPairPF', m); a && (a.onclick = ev => { ev.preventDefault(); closeModal(null); pfOpen('check', { load: true, run: true, all: true, analyze: sel[0].id }); }); } }); };
    const pc = $('#pCopy', el); pc && (pc.onclick = () => { const dst = state.docs.find(d => d.id === $('#pDest', el).value); pushUndo(dst, 'Copy primers'); const r = transferPrimers(doc, dst, sel); bump(dst); dst.dirty = true; renderTabs(); toast(`Copied ${r.added} primer(s) to ${dst.name}; ${r.binding} bind there`); });
  }
}
function primerDetailHTML(doc, { p, st, sites }) {
  const n = doc.seq.length;
  return `<div class="sec card"><div class="row between"><b>${esc(p.name)}</b><div class="row"><button class="btn sm" id="pCopySeq">Copy</button><button class="btn sm" id="pAnalyze" title="Full analysis in Primer Forge: score, Tm by several methods, hairpin and dimer structures, binding sites">Analyze</button><button class="btn sm" id="pEditFoc">Edit</button></div></div>
  <div class="pseq" style="margin:6px 0">5′-${primerTailHTML(doc, p)}-3′</div>
  <dl class="kv"><dt>Length</dt><dd>${st.len} nt</dd><dt>Tm (full)</dt><dd>${st.tm.toFixed(1)} °C</dd>${sites[0] && !sites[0].full ? `<dt>Tm (annealing part)</dt><dd>${tmNN(p.seq.slice(p.seq.length - sites[0].len), state.settings.tm).toFixed(1)} °C</dd>` : ''}<dt>GC</dt><dd>${st.gc.toFixed(1)}%</dd><dt>3′ GC clamp</dt><dd>${st.clamp} of last 5</dd><dt>Hairpin</dt><dd>${st.hairpin.dG < 0 ? st.hairpin.dG.toFixed(1) + ' kcal/mol' + (st.hairpin.is3 ? ' (3′ end)' : '') : 'none'}</dd><dt>Self-dimer</dt><dd>${st.selfDimer.dG < 0 ? st.selfDimer.dG.toFixed(1) + ' kcal/mol' + (st.selfDimer.three ? ' (3′ end)' : st.selfDimer.dG3 < 0 ? `, 3′ end ${st.selfDimer.dG3.toFixed(1)}` : '') : 'none'}</dd><dt>MW</dt><dd>${fmt(Math.round(st.mw))} g/mol</dd></dl>
  <div class="row" style="margin-top:6px">${st.warn.length ? st.warn.map(w => `<span class="chip warn">${esc(w)}</span>`).join('') : '<span class="chip good">no issues found</span>'}</div>
  <div style="margin-top:8px" class="small">Binding sites:</div>
  ${sites.length ? sites.map(s => `<button class="btn sm ghost" data-site="${s.start}:${s.len}">${fmtRange(s, n)} ${s.strand === 1 ? '→' : '←'} · ${s.len} nt annealed</button>`).join('') : '<div class="small">This primer does not bind with its 3′ end in this sequence.</div>'}
  ${p.notes ? `<p class="small" style="margin-bottom:0">${esc(p.notes)}</p>` : ''}</div>`;
}
function primerFromSel(doc, strand) {
  const s = doc._sel; if (!s || !s.len) return toast('Select the primer’s binding region first.'); if (s.len > 200) return toast('Selection is longer than 200 bases; select a shorter region.', true);
  let seq = subseq(doc, s.start, s.len); if (strand === -1) seq = revcomp(seq);
  editPrimerDialog(doc, null, seq, `${doc.name.slice(0, 12)}_${strand === 1 ? 'F' : 'R'}${s.start + 1}`);
}
async function editPrimerDialog(doc, p, presetSeq, presetName) {
  const isNew = !p; const base = p || { name: presetName || 'New primer', seq: presetSeq || '', notes: '', color: null };
  let getColor;
  const res = await openModal({
    title: isNew ? 'New primer' : 'Edit primer', body: `
    <label class="field"><span>Name</span><input type="text" id="prName" value="${esc(base.name)}"></label>
    <label class="field"><span>Sequence 5′→3′ (add a 5′ tail if needed)</span><textarea id="prSeq" class="seqin" rows="3" spellcheck="false">${esc(base.seq)}</textarea></label>
    <div id="prLive" class="small" style="margin:-2px 0 8px"></div>
    <div class="field"><span>Color</span>${paletteHTML('prPal', base.color)}</div>
    <label class="field"><span>Notes</span><textarea id="prNotes" rows="2">${esc(base.notes)}</textarea></label>`,
    buttons: [...(!isNew ? [{ label: 'Delete', danger: true, value: 'delete' }] : []), { label: 'Cancel', value: null }, { label: isNew ? 'Add primer' : 'Save', primary: true, action: m => { const s = cleanSeq($('#prSeq', m).value); if (s.length < 6) { toast('Enter at least 6 bases.', true); return false; } state._pr = { name: $('#prName', m).value.trim() || 'primer', seq: s, notes: $('#prNotes', m).value.trim(), color: getColor() || base.color }; } }],
    onOpen: m => {
      getColor = bindPalette(m, 'prPal');
      const live = () => { const s = cleanSeq($('#prSeq', m).value); if (s.length < 6) { $('#prLive', m).textContent = ''; return; } const st = primerStats(s, state.settings.tm); const sites = primerSites(doc, s); $('#prLive', m).innerHTML = `${s.length} nt · Tm ${st.tm.toFixed(1)} °C · GC ${st.gc.toFixed(0)}% · ${sites.length ? `binds at ${sites.map(x => fmt(x.start + 1) + (x.strand === 1 ? '→' : '←')).slice(0, 4).join(', ')}` : 'no binding site'} ${st.warn.map(w => `<span class="chip warn">${esc(w)}</span>`).join(' ')}`; };
      $('#prSeq', m).oninput = live; live();
    }
  });
  if (res === 'delete') { pushUndo(doc, 'Delete primer'); doc.primers = doc.primers.filter(x => x !== p); afterEdit('Primer deleted'); return; }
  if (!res || !state._pr) return; const v = state._pr; state._pr = null;
  pushUndo(doc, isNew ? 'Add primer' : 'Edit primer');
  if (isNew) { const np = mkPrimer(v); doc.primers.push(np); state.focus.primers = np.id; } else Object.assign(p, v);
  bump(doc); afterEdit(isNew ? `Added primer ${v.name}` : 'Primer updated'); if (state.tab !== 'primers') switchTab('primers');
}
function runPCR(doc, a, b) {
  const r = simulatePCR(doc, a, b);
  if (!r) return toast('These primers do not face each other on this template (need one forward and one reverse binding site).', true);
  const prod = newDoc({ name: `PCR ${a.name}+${b.name}`, seq: r.product, circular: false });
  const ann = annotationsInRange(doc, r.region); ann.features.forEach(f => prod.features.push(mkFeature({ ...f, id: uid(), start: f.start + r.offset })));
  prod.primers.push(mkPrimer({ ...clone(r.p1), id: uid() }), mkPrimer({ ...clone(r.p2), id: uid() }));
  prod.notes.description = `PCR product from ${doc.name} with ${r.p1.name} and ${r.p2.name} (template ${fmtRange(r.region, doc.seq.length)})`;
  prod._sel = { start: 0, len: 0 }; addDocs([prod], true); toast(`PCR product: ${fmt(r.product.length)} bp, opened in a new tab`);
}

/* ---------------- Enzymes ---------------- */
function panelEnzymes(el, doc) {
  const sites = findEnzymeSites(doc); const f = state.settings.enzFilter; const chosen = new Set(doc.enzymes || []); const q = (state.enzQuery || '').toLowerCase();
  const shown = new Set(shownEnzymes(doc, state.settings));
  let list = ENZYMES.map(e => ({ e, k: sites[e.name].length }));
  if (state.enzShowNon) list = list.filter(x => x.k === 0); else if (f !== 'chosen') list = list.filter(x => shown.has(x.e.name)); else list = list.filter(x => x.k > 0 || chosen.has(x.e.name));
  if (q) list = ENZYMES.map(e => ({ e, k: sites[e.name].length })).filter(x => x.e.name.toLowerCase().includes(q) || x.e.site.toLowerCase().includes(q));
  list.sort((a, b) => a.e.name.localeCompare(b.e.name));
  const lane = state.digest;
  el.innerHTML = `
  <div class="sec"><h3>Show on map</h3>
  <div class="seg" id="eFilt" style="flex-wrap:wrap">${[['unique6', 'Unique 6+'], ['unique', 'Unique'], ['two', '1–2 cutters'], ['all', 'All'], ['chosen', 'Ticked']].map(([k, l]) => `<button data-f="${k}" class="${f === k ? 'on' : ''}">${l}</button>`).join('')}</div>
  <div class="row" style="margin:8px 0"><input type="search" id="eQ" placeholder="Search enzyme or site" value="${esc(state.enzQuery || '')}" style="flex:1"><label class="small"><input type="checkbox" id="eNon" ${state.enzShowNon ? 'checked' : ''}> Non-cutters</label></div>
  <p class="small" style="margin:0 0 6px">Tick enzymes to digest them, or to show them with the “Ticked” filter. ${chosen.size} ticked.</p>
  <div class="list" style="max-height:340px;overflow:auto">${list.map(({ e, k }) => `
    <label class="item" style="grid-template-columns:auto 1fr auto"><input type="checkbox" data-enz="${e.name}" ${chosen.has(e.name) ? 'checked' : ''}>
    <div style="min-width:0"><div class="nm">${e.name} <span class="sub mono" style="font-weight:400">${e.site}</span></div><div class="sub">${k ? sites[e.name].slice(0, 6).map(s => fmt(s.cut)).join(', ') + (k > 6 ? '…' : '') : 'does not cut'}</div></div>
    <span class="chip ${k === 1 ? 'good' : k === 0 ? '' : ''}">${k}</span></label>`).join('') || (q ? emptyHTML(EICO.enz, 'No enzyme matches', `No enzyme name or site contains “${esc(state.enzQuery)}”.`, [['clearq', 'Clear the search']]) : emptyHTML(EICO.enz, 'No enzymes with this filter', f === 'chosen' ? 'Tick enzymes in the list to show them on the map.' : 'No enzyme in the list cuts this sequence with the chosen filter.', [['showall', 'Show all cutters']]))}</div>
  <div class="row" style="margin-top:6px"><button class="btn sm ghost" id="eClear">Untick all</button></div></div>
  <div class="sec"><h3>Virtual digest</h3>
    <div class="row"><button class="btn sm primary" id="eDigest" ${chosen.size ? '' : 'disabled'}>Digest with ticked (${chosen.size})</button><button class="btn sm" id="eLane" ${chosen.size ? '' : 'disabled'}>Add gel lane</button><button class="btn sm ghost" id="eLaneClr" ${lane.lanes.length ? '' : 'disabled'}>Clear gel</button></div>
    <div id="eDigRes" style="margin-top:8px"></div>
    <div class="row" style="margin:8px 0 4px"><span class="small">Ladder</span><select id="eLadder">${Object.keys(LADDERS).map(l => `<option ${l === lane.ladder ? 'selected' : ''}>${l}</option>`).join('')}</select></div>
    <canvas class="gel" id="eGel" height="360"></canvas><p class="small">Simulated agarose gel (approximate migration).</p></div>`;
  $('#eFilt', el).onclick = e => { const b = e.target.closest('button'); if (!b) return; state.settings.enzFilter = b.dataset.f; state.enzShowNon = false; saveSettings(); SV.key = ''; renderAll(); };
  $('#eQ', el).oninput = e => { state.enzQuery = e.target.value; const p = e.target.selectionStart; renderSide(); const i = $('#eQ'); i.focus(); i.setSelectionRange(p, p); };
  $('#eNon', el).onchange = e => { state.enzShowNon = e.target.checked; renderSide(); };
  el.querySelectorAll('[data-enz]').forEach(c => c.onchange = () => { const s = new Set(doc.enzymes || []); c.checked ? s.add(c.dataset.enz) : s.delete(c.dataset.enz); doc.enzymes = [...s]; doc.dirty = true; SV.key = ''; renderViews(); renderSide(); });
  $('#eClear', el).onclick = () => { doc.enzymes = []; SV.key = ''; renderAll(); };
  $('#eLadder', el).onchange = e => { lane.ladder = e.target.value; drawGel(); };
  const showDigest = () => { const fr = digest(doc, doc.enzymes); const n = doc.seq.length; $('#eDigRes', el).innerHTML = `<table class="tbl"><tr><th>Size</th><th>From</th><th>To</th><th>Ends</th></tr>${fr.map(x => `<tr class="click" data-fr="${x.start}:${x.len}"><td><b>${fmt(x.len)}</b> bp</td><td>${fmt(x.start + 1)}</td><td>${fmt(mod(x.start + x.len - 1, n) + 1)}</td><td class="small">${esc(x.left)}${x.right ? ' – ' + esc(x.right) : ''}</td></tr>`).join('')}</table>`; $('#eDigRes', el).querySelectorAll('[data-fr]').forEach(r => r.onclick = () => { const [s, l] = r.dataset.fr.split(':').map(Number); setSel(doc, { start: s, len: l }, 'panel'); }); return fr; };
  $('#eDigest', el).onclick = () => { const fr = showDigest(); lane.preview = { label: doc.enzymes.join('+'), frags: fr.map(x => x.len) }; drawGel(); };
  $('#eLane', el).onclick = () => { const fr = digest(doc, doc.enzymes); lane.lanes.push({ label: `${doc.name.slice(0, 10)} ${doc.enzymes.join('+')}`, frags: fr.map(x => x.len) }); lane.preview = null; renderSide(); };
  $('#eLaneClr', el).onclick = () => { lane.lanes = []; lane.preview = null; renderSide(); };
  requestAnimationFrame(drawGel);
}
function drawGel() {
  const cv = $('#eGel'); if (!cv) return; const D = state.digest; const W = cv.clientWidth || 300, H = 360, dpr = devicePixelRatio || 1;
  cv.width = W * dpr; cv.height = H * dpr; cv.style.height = H + 'px'; const c = cv.getContext('2d'); c.setTransform(dpr, 0, 0, dpr, 0, 0);
  c.fillStyle = '#1b1f26'; c.fillRect(0, 0, W, H);
  const lad = LADDERS[D.ladder]; const lanes = [{ label: 'Ladder', frags: lad, ladder: true }, ...D.lanes, ...(D.preview ? [{ ...D.preview, label: D.preview.label + ' (preview)' }] : [])];
  const maxBp = Math.max(...lad) * 1.15, minBp = Math.min(...lad) * 0.8; const top = 34, bot = H - 14;
  const Y = bp => top + (Math.log10(maxBp) - Math.log10(clamp(bp, minBp, maxBp))) / (Math.log10(maxBp) - Math.log10(minBp)) * (bot - top);
  const left = 44; const lw = Math.min(56, (W - left - 8) / lanes.length);
  c.font = '9px ' + (THEME.font || 'sans-serif'); c.textAlign = 'right'; c.fillStyle = '#9aa5b4';
  lad.forEach(bp => c.fillText(bp >= 1000 ? (bp / 1000).toFixed(bp % 1000 ? 1 : 0) + ' kb' : bp + '', left - 6, Y(bp) + 3));
  lanes.forEach((L, i) => {
    const x = left + i * lw + 4, w = lw - 8;
    c.fillStyle = '#0d1014'; c.fillRect(x, top - 14, w, 6);
    c.save(); c.translate(x + w / 2, top - 18); c.fillStyle = '#c3cbd6'; c.textAlign = 'center'; c.font = '9px ' + (THEME.font || 'sans-serif'); c.fillText(L.label.length > 14 ? L.label.slice(0, 13) + '…' : L.label, 0, 0); c.restore();
    const mx = Math.max(...L.frags);
    L.frags.forEach(bp => { if (bp < minBp * 0.6) return; const a = L.ladder ? 0.75 : clamp(0.35 + 0.65 * bp / mx, 0.35, 1); c.fillStyle = `rgba(214,236,255,${a})`; c.shadowColor = 'rgba(160,210,255,0.6)'; c.shadowBlur = 4; c.fillRect(x + 1, Y(bp) - 1.5, w - 2, 3); });
    c.shadowBlur = 0;
  });
}

/* ---------------- Find ---------------- */
function panelFind(el, doc) {
  const F = state.find; const n = doc.seq.length;
  el.innerHTML = `
  <div class="sec"><h3>Find sequence</h3>
  <div class="seg" id="fdMode" style="margin-bottom:8px">${[['dna', 'DNA'], ['protein', 'Protein'], ['name', 'Feature / primer name']].map(([k, l]) => `<button data-m="${k}" class="${F.mode === k ? 'on' : ''}">${l}</button>`).join('')}</div>
  <textarea id="fdQ" class="seqin" rows="3" spellcheck="false" placeholder="${F.mode === 'protein' ? 'e.g. MHHHHHH' : F.mode === 'name' ? 'e.g. lacI' : 'ACGT… (IUPAC codes like N, R, Y allowed)'}">${esc(F.q)}</textarea>
  ${F.mode === 'dna' ? `<div class="row" style="margin:6px 0"><label class="small">Mismatches allowed <input type="number" id="fdMM" min="0" max="10" value="${F.mm}" style="width:56px"></label><label class="small"><input type="checkbox" id="fdIndel" ${F.indels ? 'checked' : ''}> allow gaps (insertions/deletions)</label></div>` : ''}
  <div class="row"><button class="btn primary sm" id="fdGo">Find</button><button class="btn sm" id="fdSel" ${doc._sel?.len ? '' : 'disabled'}>Use selection</button><button class="btn sm ghost" id="fdClr">Clear highlights</button></div></div>
  <div class="sec"><h3>${F.res.length ? `${F.res.length}${F.res.length >= 2000 ? '+' : ''} match${F.res.length === 1 ? '' : 'es'}` : 'Results'}</h3>
  ${F.res.length ? `<div class="list" style="max-height:420px;overflow:auto">${F.res.slice(0, 500).map((h, i) => `<div class="item ${F.cur === i ? 'on' : ''}" data-hit="${i}" style="grid-template-columns:1fr auto"><div><div class="nm" style="font-weight:500">${h.label ? esc(h.label) : fmtRange(h, n)}</div><div class="sub">${h.label ? fmtRange(h, n) + ' · ' : ''}${h.strand === 1 ? 'top strand →' : 'bottom strand ←'}${h.frame ? ' · frame ' + h.frame : ''}</div></div><span class="chip ${h.mm ? 'warn' : 'good'}">${h.mm ? h.mm + ' mm' : 'exact'}</span></div>`).join('')}</div>` : F.ran ? emptyHTML(EICO.find, 'No matches found', F.mode === 'dna' ? 'Both strands were searched. Allow a few mismatches to find similar sequences.' : F.mode === 'protein' ? 'All six reading frames were searched.' : 'No feature or primer has this name.', F.mode === 'dna' && !F.mm ? [['mm2', 'Allow 2 mismatches', 1]] : []) : emptyHTML(EICO.find, 'Find a sequence', 'Type DNA (IUPAC codes allowed), a protein such as MHHHHHH, or a feature name. Matches are highlighted on the map and in the sequence.')}</div>`;
  $('#fdMode', el).onclick = e => { const b = e.target.closest('button'); if (b) { F.mode = b.dataset.m; renderSide(); } };
  $('#fdQ', el).oninput = e => F.q = e.target.value;
  $('#fdQ', el).onkeydown = e => { if (e.key === 'Enter' && !e.shiftKey) { e.preventDefault(); runFind(); } };
  const mm = $('#fdMM', el); mm && (mm.onchange = e => F.mm = clamp(+e.target.value, 0, 10));
  const ind = $('#fdIndel', el); ind && (ind.onchange = e => F.indels = e.target.checked);
  $('#fdGo', el).onclick = runFind;
  $('#fdSel', el).onclick = () => { F.q = subseq(doc, doc._sel.start, Math.min(doc._sel.len, 1000)); F.mode = 'dna'; runFind(); };
  $('#fdClr', el).onclick = () => { F.res = []; F.ran = false; doc._hits = null; renderViews(); renderSide(); };
  el.querySelectorAll('[data-hit]').forEach(it => it.onclick = () => { F.cur = +it.dataset.hit; const h = F.res[F.cur]; (doc._hits || []).forEach((x, i) => x.cur = i === F.cur); setSel(doc, { start: h.start, len: h.len }, 'panel'); el.querySelectorAll('[data-hit]').forEach(x => x.classList.toggle('on', x === it)); });
}
function runFind() {
  const doc = activeDoc(); if (!doc) return; const F = state.find; let res = [];
  if (F.mode === 'dna') { if (cleanSeq(F.q).length < 1) return toast('Enter a DNA sequence to find.'); res = searchDNA(doc, F.q, F.mm, F.indels); }
  else if (F.mode === 'protein') res = searchProtein(doc, F.q);
  else { const q = F.q.trim().toLowerCase(); doc.features.filter(f => f.name.toLowerCase().includes(q)).forEach(f => res.push({ start: f.start, len: f.len, strand: f.strand || 1, mm: 0, label: f.name + ' (' + f.type + ')' })); primerSitesAll(doc).filter(x => x.p.name.toLowerCase().includes(q)).forEach(x => res.push({ ...x.site, mm: 0, label: 'Primer ' + x.p.name })); }
  res.sort((a, b) => a.mm - b.mm || a.start - b.start);
  F.res = res; F.ran = true; F.cur = res.length ? 0 : null; doc._hits = res.map(h => ({ start: h.start, len: h.len }));
  if (res.length) { doc._hits[0].cur = true; setSel(doc, { start: res[0].start, len: res[0].len }, 'panel'); }
  if (state.tab !== 'find') switchTab('find'); else renderSide();
  renderViews();
}
function quickFind(q, back) {
  const doc = activeDoc(); if (!doc || !q.trim()) return; const F = state.find;
  const t = q.trim(); const mode = /^[ACGTURYKMSWBVDHN\s]+$/i.test(t) && t.replace(/\s/g, '').length >= 3 ? 'dna' : (doc.features.some(f => f.name.toLowerCase().includes(t.toLowerCase())) || doc.primers.some(p => p.name.toLowerCase().includes(t.toLowerCase()))) ? 'name' : 'protein';
  if (F.q === t && F.mode === mode && F.res.length) { F.cur = mod((F.cur ?? -1) + (back ? -1 : 1), F.res.length); const h = F.res[F.cur]; (doc._hits || []).forEach((x, i) => x.cur = i === F.cur); setSel(doc, { start: h.start, len: h.len }, 'panel'); toast(`Match ${F.cur + 1} of ${F.res.length}`); if (state.tab === 'find') renderSide(); return; }
  F.q = t; F.mode = mode; F.mm = 0; F.indels = false; runFind();
  toast(F.res.length ? `${F.res.length} match${F.res.length > 1 ? 'es' : ''} (${mode === 'dna' ? 'DNA' : mode === 'name' ? 'name' : 'protein'}) · press Enter for next` : 'No matches');
}

/* ---------------- Notes ---------------- */
function panelNotes(el, doc) {
  const n = doc.seq.length; const fields = doc.notes.fields || (doc.notes.fields = {});
  el.innerHTML = `
  <div class="sec"><h3>Description</h3><textarea id="nDesc" rows="4" placeholder="What is this construct? How was it made?">${esc(doc.notes.description || '')}</textarea></div>
  <div class="sec"><div class="row between"><h3>Details</h3><button class="btn sm ghost" id="nAddF">+ Field</button></div>
    <div id="nFields">${Object.entries(fields).map(([k, v]) => `<div class="row" style="margin-bottom:6px"><input type="text" data-fk="${esc(k)}" value="${esc(k)}" style="width:110px"><input type="text" data-fv="${esc(k)}" value="${esc(v)}" style="flex:1"><button class="eye" data-fdel="${esc(k)}" title="Remove">×</button></div>`).join('') || '<p class="small">Add fields such as Author, Organism, Antibiotic resistance, Freezer box.</p>'}</div></div>
  <div class="sec"><div class="row between"><h3>Comments (${doc.comments.length})</h3><button class="btn sm primary" id="nAddC">+ Comment at cursor</button></div>
    ${doc.comments.length ? `<div class="list">${doc.comments.slice().sort((a, b) => a.pos - b.pos).map(c => `<div class="item" data-c="${c.id}" style="grid-template-columns:auto 1fr auto"><span style="color:var(--comment)">✎</span><div style="min-width:0"><div style="white-space:pre-wrap">${esc(c.text)}</div><div class="sub">Position ${fmt(c.pos + 1)} · ${esc(new Date(c.date).toLocaleDateString())}</div></div><button class="eye" data-cedit="${c.id}">✎</button></div>`).join('')}</div>` : emptyHTML(EICO.note, 'No comments', 'Comments are pinned to a base and shown on the map and in the sequence. Right-click anywhere to add one.', [['addcomment', '+ Comment at cursor']])}</div>
  <div class="sec"><h3>File info</h3><dl class="kv"><dt>Length</dt><dd>${fmt(n)} bp</dd><dt>Topology</dt><dd>${doc.circular ? 'circular' : 'linear'}</dd><dt>Features</dt><dd>${doc.features.length}</dd><dt>Primers</dt><dd>${doc.primers.length}</dd><dt>History</dt><dd>${doc._undo.length} undoable step(s)</dd></dl></div>`;
  $('#nDesc', el).onchange = e => { pushUndo(doc, 'Edit description'); doc.notes.description = e.target.value; doc.dirty = true; renderTabs(); scheduleAutosave(); };
  el.querySelectorAll('[data-fv]').forEach(i => i.onchange = () => { pushUndo(doc, 'Edit note'); fields[i.dataset.fv] = i.value; doc.dirty = true; renderTabs(); scheduleAutosave(); });
  el.querySelectorAll('[data-fk]').forEach(i => i.onchange = () => { const old = i.dataset.fk, nk = i.value.trim(); if (!nk || nk === old) return; pushUndo(doc, 'Rename field'); fields[nk] = fields[old]; delete fields[old]; doc.dirty = true; renderSide(); });
  el.querySelectorAll('[data-fdel]').forEach(b => b.onclick = () => { pushUndo(doc, 'Remove field'); delete fields[b.dataset.fdel]; doc.dirty = true; renderSide(); });
  $('#nAddF', el).onclick = () => { let k = 'New field', i = 1; while (fields[k]) k = 'New field ' + (++i); fields[k] = ''; renderSide(); };
  $('#nAddC', el).onclick = () => editCommentDialog(doc, null, Math.min(doc._sel?.start || 0, n - 1));
  el.querySelectorAll('[data-c]').forEach(it => it.onclick = e => { const c = doc.comments.find(x => x.id === it.dataset.c); if (e.target.closest('[data-cedit]')) return editCommentDialog(doc, c); setSel(doc, { start: c.pos, len: 1 }, 'panel'); });
}
async function editCommentDialog(doc, c, pos) {
  const isNew = !c; const n = doc.seq.length; let v = null;
  const res = await openModal({ title: isNew ? 'Add comment' : 'Edit comment', body: `<label class="field"><span>Position</span><input type="number" id="cPos" min="1" max="${n}" value="${(c ? c.pos : pos || 0) + 1}"></label><label class="field"><span>Comment</span><textarea id="cText" rows="4" placeholder="e.g. Point mutation confirmed by Sanger">${esc(c?.text || '')}</textarea></label>`,
    buttons: [...(!isNew ? [{ label: 'Delete', danger: true, value: 'delete' }] : []), { label: 'Cancel', value: null }, { label: 'Save', primary: true, action: m => { const t = $('#cText', m).value.trim(); if (!t) { toast('Write a comment first.', true); return false; } v = { text: t, pos: clamp(+$('#cPos', m).value, 1, n) - 1 }; } }] });
  if (res === 'delete') { pushUndo(doc, 'Delete comment'); doc.comments = doc.comments.filter(x => x !== c); afterEdit('Comment deleted'); return; }
  if (!v) return; pushUndo(doc, isNew ? 'Add comment' : 'Edit comment');
  if (isNew) doc.comments.push({ id: uid(), pos: v.pos, text: v.text, date: new Date().toISOString() }); else Object.assign(c, v);
  afterEdit(isNew ? 'Comment added' : 'Comment updated');
}

/* ---------------- Tools ---------------- */
function panelTools(el, doc) {
  const n = doc.seq.length; const s = doc.seq; let a = 0, c = 0, g = 0, t = 0; for (let i = 0; i < n; i++) { const x = s.charCodeAt(i); if (x === 65) a++; else if (x === 67) c++; else if (x === 71) g++; else if (x === 84) t++; }
  const orfs = findORFs(doc, state.settings.orfMin);
  el.innerHTML = `
  <div class="sec"><h3>Sequence</h3><dl class="kv"><dt>Length</dt><dd>${fmt(n)} bp</dd><dt>GC content</dt><dd>${(100 * (g + c) / (n || 1)).toFixed(1)}%</dd><dt>A / C / G / T</dt><dd>${fmt(a)} / ${fmt(c)} / ${fmt(g)} / ${fmt(t)}</dd><dt>dsDNA mass</dt><dd>${(dsMW(s) / 1e6).toFixed(3)} MDa</dd><dt>1 µg</dt><dd>${(1e-6 / dsMW(s) * 1e12 || 0).toFixed(3)} pmol</dd></dl>
  <div class="row" style="margin-top:8px"><button class="btn sm" id="tTrans" ${doc._sel?.len ? '' : 'disabled'}>Protein view of selection</button><button class="btn sm" id="tCopy">Copy sequence</button><button class="btn sm" id="tRC">Copy reverse complement</button></div></div>
  <div class="sec"><h3>Compare</h3><p class="small" style="margin-top:0">Align this sequence with another open file (for example parent vector and derivative) and see both maps side by side with every difference.</p><button class="btn sm" id="tCmp">Compare two sequences…</button></div>
  <div class="sec"><h3>Feature library (${state.library.length})</h3>
  <p class="small" style="margin-top:0">Find known parts (promoters, tags, resistance genes, origins…) in this sequence and annotate them automatically.</p>
  <div class="row"><button class="btn sm primary" id="tAuto">Auto-annotate…</button><button class="btn sm" id="tLib">Manage library…</button><button class="btn sm" id="tImp">Import features…</button></div></div>
  <div class="sec"><div class="row between"><h3>Open reading frames</h3><label class="small">min <input type="number" id="tOrfMin" value="${state.settings.orfMin}" min="20" max="2000" style="width:64px"> aa</label></div>
  <label class="small"><input type="checkbox" id="tOrfShow" ${state.settings.show.orfs ? 'checked' : ''}> Show ORFs on the map</label>
  ${orfs.length ? `<div class="list" style="max-height:260px;overflow:auto;margin-top:6px">${orfs.slice(0, 80).map((o, i) => `<div class="item" data-orf="${i}" style="grid-template-columns:1fr auto"><div><div class="nm" style="font-weight:500">${fmt(o.len / 3 - 1)} aa ${o.strand === 1 ? '→' : '←'}</div><div class="sub">${fmtRange(o, n)}</div></div><button class="btn sm" data-orfadd="${i}">Add as CDS</button></div>`).join('')}</div>` : emptyHTML(EICO.orf, `No ORFs of ${state.settings.orfMin}+ amino acids`, 'Lower the minimum length to find shorter open reading frames.', state.settings.orfMin > 50 ? [['orf50', 'Use 50 aa']] : [])}</div>`;
  $('#tTrans', el).onclick = () => showTranslation(doc, { ...doc._sel, strand: 1, name: 'Selection' });
  $('#tCopy', el).onclick = () => copyText(doc.seq, `Copied ${fmt(n)} bp`); $('#tRC', el).onclick = () => copyText(revcomp(doc.seq), 'Copied reverse complement');
  $('#tCmp', el).onclick = compareDialog;
  $('#tAuto', el).onclick = () => autoAnnotateDialog(doc); $('#tLib', el).onclick = libraryDialog; $('#tImp', el).onclick = () => importFeaturesDialog(doc);
  $('#tOrfMin', el).onchange = e => { state.settings.orfMin = clamp(+e.target.value, 20, 2000); saveSettings(); renderSide(); renderViews(); };
  $('#tOrfShow', el).onchange = e => { state.settings.show.orfs = e.target.checked; $('#optORFs').checked = e.target.checked; saveSettings(); renderViews(); };
  el.querySelectorAll('[data-orf]').forEach(it => it.onclick = e => { const o = orfs[+it.dataset.orf]; if (e.target.closest('[data-orfadd]')) { pushUndo(doc, 'Add ORF'); doc.features.push(mkFeature({ name: `ORF ${fmt(o.len / 3 - 1)} aa`, type: 'CDS', start: o.start, len: o.len, strand: o.strand })); afterEdit('ORF added as a CDS feature'); return; } setSel(doc, { start: o.start, len: o.len }, 'panel'); });
}
/* ---------------- protein view ---------------- */
// Translation of a CDS (or any range): honours codon_start, reads a bacterial alternative start codon as Met
function proteinOf(doc, f) {
  let nt = featSeq(doc, f); const ph = cdsPhase(f); if (ph) nt = nt.slice(ph);
  let prot = translate(nt); const notes = []; const start = nt.slice(0, 3).toUpperCase(), isCDS = f.type === 'CDS' || f.translate;
  if (ph) notes.push(`Translation starts at base ${ph + 1} of the feature (codon_start ${ph + 1})`);
  else if (isCDS && prot[0] !== 'M' && ['GTG', 'TTG', 'CTG', 'ATT', 'ATC', 'ATA'].includes(start)) { prot = 'M' + prot.slice(1); notes.push(`Start codon ${start} is read as Met (as in bacteria)`); }
  if (prot.endsWith('*')) prot = prot.slice(0, -1); else if (isCDS && prot.length) notes.push('No stop codon at the end');
  const inner = prot.indexOf('*'); if (inner >= 0) { notes.push(`Stop codon inside the sequence at amino acid ${inner + 1}: properties are for the protein up to that stop`); }
  if (nt.length % 3) notes.push(`${nt.length % 3} extra base${nt.length % 3 > 1 ? 's' : ''} at the end ignored`);
  return { nt, prot: inner >= 0 ? prot.slice(0, inner) : prot, full: prot, notes, start };
}
// Bjellqvist pK values, as in Biopython's ProtParam (IsoelectricPoint) module
const PKA = { Nterm: 7.5, Cterm: 3.55, K: 10.0, R: 12.0, H: 5.98, D: 4.05, E: 4.45, C: 9.0, Y: 10.0 }, PKA_N = { A: 7.59, M: 7.0, S: 6.93, P: 8.36, T: 6.82, V: 7.44, E: 7.7 }, PKA_C = { D: 4.55, E: 4.75 };
const KD = { A: 1.8, R: -4.5, N: -3.5, D: -3.5, C: 2.5, Q: -3.5, E: -3.5, G: -0.4, H: -3.2, I: 4.5, L: 3.8, K: -3.9, M: 1.9, F: 2.8, P: -1.6, S: -0.8, T: -0.7, W: -0.9, Y: -1.3, V: 4.2 };
function proteinStats(p) {
  const cnt = {}; for (const a of 'ACDEFGHIKLMNPQRSTVWY') cnt[a] = 0; let other = 0; for (const a of p) { if (a in cnt) cnt[a]++; else other++; }
  let mw = p.length ? 18.01524 : 0; for (const a of p) mw += AA_MASS[a] || 110;
  const nT = PKA_N[p[0]] ?? PKA.Nterm, cT = PKA_C[p[p.length - 1]] ?? PKA.Cterm;
  const charge = pH => { const pos = (pk, k) => k / (1 + Math.pow(10, pH - pk)), neg = (pk, k) => k / (1 + Math.pow(10, pk - pH)); return pos(nT, 1) + pos(PKA.K, cnt.K) + pos(PKA.R, cnt.R) + pos(PKA.H, cnt.H) - neg(cT, 1) - neg(PKA.D, cnt.D) - neg(PKA.E, cnt.E) - neg(PKA.C, cnt.C) - neg(PKA.Y, cnt.Y); };
  let lo = 0, hi = 14; for (let k = 0; k < 60; k++) { const mid = (lo + hi) / 2; if (charge(mid) > 0) lo = mid; else hi = mid; }
  const eRed = cnt.W * 5500 + cnt.Y * 1490, eOx = eRed + Math.floor(cnt.C / 2) * 125;
  let kd = 0, nkd = 0; for (const a of p) if (a in KD) { kd += KD[a]; nkd++; }
  return { len: p.length, cnt, other, mw, pI: p.length ? (lo + hi) / 2 : 0, charge7: p.length ? charge(7) : 0, eOx, eRed, abs01: mw ? eOx / mw : 0, gravy: nkd ? kd / nkd : 0 };
}
function protStrip(doc, f) {
  if (f.len < 6) return ''; const { prot } = proteinOf(doc, f); if (!prot.length) return ''; const st = proteinStats(prot);
  return `<div class="protline">Protein ${fmt(st.len)} aa · ${(st.mw / 1000).toFixed(1)} kDa · pI ${st.pI.toFixed(2)} <button class="linkbtn" data-prot="${f.id}">Protein view</button></div>`;
}
function showTranslation(doc, r) { // protein view of a feature or a selection
  const P = proteinOf(doc, r), p = P.prot, st = proteinStats(p); const name = r.name || 'Selection';
  const kv = (k, v, sub) => `<div class="pk"><span>${k}</span><b>${v}</b>${sub ? `<small>${sub}</small>` : ''}</div>`;
  const lines = []; for (let i = 0; i < P.full.length; i += 60) lines.push(`<span class="pnum">${String(i + 1).padStart(5, ' ')}</span> ${esc(P.full.slice(i, i + 60)).replace(/(.{10})/g, '$1 ').replace(/\*/g, '<b class="pstop">*</b>')}`);
  const comp = 'ACDEFGHIKLMNPQRSTVWY'.split('').map(a => `<div class="pc"><b>${a}</b> ${AA3[a]}<span>${st.cnt[a]}</span><span>${st.len ? (100 * st.cnt[a] / st.len).toFixed(1) : '0.0'}%</span></div>`).join('');
  openModal({ title: `Protein · ${esc(name)}`, wide: true, body: `
    <p class="small" style="margin-top:0">${fmt(P.nt.length)} nt${r.strand === -1 ? ' (reverse strand)' : ''} → ${fmt(st.len)} amino acids${r.start != null ? ` · ${fmtRange(r, doc.seq.length)}` : ''}</p>
    ${P.notes.length ? `<div class="pnotes">${P.notes.map(x => `<span class="chip warn">${esc(x)}</span>`).join('')}</div>` : ''}
    <div class="protgrid">
      ${kv('Length', `${fmt(st.len)} aa`)}
      ${kv('Molecular weight', `${(st.mw / 1000).toFixed(2)} kDa`, `${fmt(Math.round(st.mw * 10) / 10)} Da (average masses)`)}
      ${kv('Isoelectric point (pI)', st.pI.toFixed(2), 'Bjellqvist pK values')}
      ${kv('Net charge at pH 7', (st.charge7 > 0 ? '+' : '') + st.charge7.toFixed(1))}
      ${kv('Extinction coefficient (280 nm)', `${fmt(st.eOx)} M⁻¹cm⁻¹`, `${st.cnt.C >= 2 ? `all Cys reduced: ${fmt(st.eRed)} · ` : ''}A280 of 1 mg/mL: ${st.abs01.toFixed(2)}`)}
      ${kv('GRAVY (hydropathy)', st.gravy.toFixed(3), st.gravy > 0 ? 'hydrophobic overall' : 'hydrophilic overall')}
    </div>
    <h4 class="ph">Sequence</h4><div class="pseq2">${lines.join('<br>')}</div>
    <h4 class="ph">Composition</h4><div class="pcomp">${comp}</div>
    <p class="small">Molecular weight uses average residue masses plus one water. pI and charge use the Bjellqvist pK set (as in Biopython’s ProtParam module); other tools may differ by about 0.1–0.3 pH units. The extinction coefficient counts 5,500 per Trp, 1,490 per Tyr and 125 per cystine (all cysteines paired), as ExPASy ProtParam does. GRAVY is the average Kyte–Doolittle hydropathy.</p>`,
    buttons: [{ label: 'Copy protein', action: () => { copyText(P.full, `Copied ${fmt(P.full.length)} amino acids`); return false; } }, { label: 'Copy as FASTA', action: () => { copyText(`>${name.replace(/\s+/g, '_')}\n${P.full.match(/.{1,60}/g)?.join('\n') || ''}\n`, 'Copied protein FASTA'); return false; } }, { label: 'Close', primary: true, value: null }] });
}
async function libraryDialog() {
  const draw = m => {
    const q = ($('#lbQ', m)?.value || '').toLowerCase(), hit = e => !q || e.name.toLowerCase().includes(q) || e.type.toLowerCase().includes(q) || (e.group || '').includes(q);
    const built = ($('#lbBuilt', m)?.checked !== false) ? commonLibrary().filter(hit).map(e => { const acc = (e.src || '').match(/^[A-Z]{1,2}_?\d+/); return `<tr><td><span class="swatch" style="display:inline-block;vertical-align:middle;background:${defaultColor(e.type)}"></span> ${esc(e.name)} <span class="chip">built-in</span></td><td>${esc(e.type)}</td><td>${e.d ? fmt(e.d.length) + ' bp' : fmt(e.aa.length) + ' aa'}${e.prot ? ' + protein' : ''}</td><td class="small">${esc(e.note)}${acc ? ` · <a href="https://www.ncbi.nlm.nih.gov/nuccore/${acc[0]}" target="_blank" rel="noopener">${esc(e.src)}</a>` : ''}</td><td></td></tr>`; }).join('') : '';
    $('#lbList', m).innerHTML = built + state.library.filter(hit).map(e => `<tr><td><span class="swatch" style="display:inline-block;vertical-align:middle;background:${e.color}"></span> ${esc(e.name)}</td><td>${esc(e.type)}</td><td>${fmt(e.seq.length)} bp</td><td class="small">${esc((e.notes || '').slice(0, 40))}</td><td><button class="eye" data-del="${e.id}" title="Remove">×</button></td></tr>`).join('');
    $('#lbList', m).querySelectorAll('[data-del]').forEach(b => b.onclick = () => { state.library = state.library.filter(x => x.id !== b.dataset.del); saveLibrary(); draw(m); });
    $('#lbCount', m).textContent = `${commonLibrary().length} built-in, ${state.library.length} of yours`;
  };
  await openModal({ title: 'Feature library', wide: true, body: `
    <p class="small" style="margin-top:0">The built-in parts come with pMap; each links to the public record it was cut from. Your own parts are stored in this browser. Add parts from open files, import a pLannotate or SnapGene feature export (GenBank, .dna, FASTA, JSON, CSV with name and sequence columns), and export it to share or back up.</p>
    <div class="row" style="margin-bottom:8px"><button class="btn sm" id="lbFromDoc">Add features from all open files</button><button class="btn sm" id="lbImp">Import file…</button><button class="btn sm" id="lbExp">Export library</button><button class="btn sm danger" id="lbReset">Remove all my parts</button></div>
    <div class="row" style="margin-bottom:6px"><input type="search" id="lbQ" placeholder="Filter" style="flex:1"><label class="small"><input type="checkbox" id="lbBuilt" checked> show built-in</label><span class="small" id="lbCount"></span></div>
    <div style="max-height:360px;overflow:auto"><table class="tbl"><tr><th>Name</th><th>Type</th><th>Length</th><th>Notes</th><th></th></tr><tbody id="lbList"></tbody></table></div>`,
    buttons: [{ label: 'Close', primary: true, value: null }],
    onOpen: m => {
      draw(m); $('#lbQ', m).oninput = () => draw(m); $('#lbBuilt', m).onchange = () => draw(m);
      $('#lbFromDoc', m).onclick = () => { const add = libraryFromDocs(state.docs).filter(e => !state.library.some(x => x.seq === e.seq)); importLibraryEntries(add); draw(m); toast(`Added ${add.length} new part(s)`); };
      $('#lbExp', m).onclick = () => download('pmap-feature-library.json', JSON.stringify({ library: state.library }, null, 1), 'application/json');
      $('#lbReset', m).onclick = e => { const b = e.currentTarget; if (!state.library.length) return; if (b.dataset.arm !== '1') { b.dataset.arm = '1'; b.textContent = 'Click again to remove them'; setTimeout(() => { b.dataset.arm = ''; b.textContent = 'Remove all my parts'; }, 4000); return; } state.library = seedLibrary(); saveLibrary(); draw(m); b.dataset.arm = ''; b.textContent = 'Remove all my parts'; };
      $('#lbImp', m).onclick = () => openFilePicker('.json,.gb,.gbk,.dna,.fa,.fasta,.csv,.tsv', async fl => {
        let total = 0;
        for (const f of fl) {
          try {
            const r = await parseFile(f);
            if (r.library) { importLibraryEntries(r.library); total += r.library.length; }
            else if (r.docs) { const fasta = r.docs.every(d => !d.features.length); const ent = fasta ? r.docs.map(d => ({ name: d.name, type: (d.notes.description.match(/type=(\S+)/) || [])[1] || 'misc_feature', seq: d.seq })) : libraryFromDocs(r.docs); importLibraryEntries(ent); total += ent.length; }
            else if (r.table) { const ent = r.table.filter(x => x.seq).map(x => ({ name: x.name, type: x.type, seq: x.seq, color: x.color, notes: x.notes })); importLibraryEntries(ent); total += ent.length; }
          } catch (e) { toast(`${f.name}: ${e.message}`, true); }
        }
        draw(m); toast(`Imported ${total} part(s) into the library`);
      });
    }
  });
}

/* ---------------- other dialogs ---------------- */
async function colorSelDialog(doc) {
  const s = doc._sel; if (!s?.len) return toast('Select bases to color first.'); if (isLocked()) return lockedMsg();
  let getColor;
  const r = await openModal({ title: 'Color selected bases', body: `<p class="small">${fmtRange(s, doc.seq.length)} (${fmt(s.len)} bp)</p><div class="field">${paletteHTML('csPal', '#c06262').replace('<div class="palette" id="csPal">', '<div class="palette" id="csPal"><button type="button" data-c="#c06262" style="background:#c06262"></button><button type="button" data-c="#4f7fc0" style="background:#4f7fc0"></button><button type="button" data-c="#4f9472" style="background:#4f9472"></button><button type="button" data-c="#b07a2a" style="background:#b07a2a"></button><button type="button" data-c="#8a5fb5" style="background:#8a5fb5"></button>')}</div>`,
    buttons: [{ label: 'Remove color', value: 'clear' }, { label: 'Cancel', value: null }, { label: 'Apply', primary: true, value: 'apply' }], onOpen: m => { getColor = bindPalette(m, 'csPal'); } });
  if (!r) return; const col = getColor && getColor();
  pushUndo(doc, 'Color bases');
  const n = doc.seq.length; const sp = rangeParts(s, n);
  // remove overlaps from existing ranges
  let out = [];
  for (const c of doc.colorRanges) {
    let pieces = rangeParts(c, n);
    for (const [a, b] of sp) pieces = pieces.flatMap(([x, y]) => (y <= a || x >= b) ? [[x, y]] : [[x, Math.max(x, a)], [Math.min(y, b), y]].filter(([p, q]) => q > p));
    pieces.forEach(([x, y]) => out.push({ start: x, len: y - x, color: c.color }));
  }
  if (r === 'apply') out.push({ start: s.start, len: s.len, color: col || '#c06262' });
  doc.colorRanges = out; afterEdit(r === 'apply' ? 'Bases colored' : 'Color removed');
}
async function newDocDialog() {
  let v = null;
  await openModal({ title: 'New sequence', body: `<label class="field"><span>Name</span><input type="text" id="ndName" value="New construct"></label><label class="field"><span>Sequence (paste DNA, or GenBank / FASTA text; can be empty)</span><textarea id="ndSeq" class="seqin" rows="7" spellcheck="false"></textarea></label><label class="row"><input type="checkbox" id="ndCirc" checked> Circular</label>`,
    buttons: [{ label: 'Cancel', value: null }, { label: 'Create', primary: true, action: m => { v = { name: $('#ndName', m).value.trim() || 'New construct', text: $('#ndSeq', m).value, circ: $('#ndCirc', m).checked }; } }] });
  if (!v) return;
  if (/^\s*(LOCUS|>|ID\s)/.test(v.text)) { try { const r = parseText(v.text, v.name); if (r.docs) { if (r.docs.length === 1) r.docs[0].name = v.name; addDocs(r.docs); return; } } catch (e) { toast(e.message, true); return; } }
  const d = newDoc({ name: v.name, seq: cleanSeq(v.text), circular: v.circ }); d._sel = { start: 0, len: 0 }; d.dirty = true; addDocs([d], true); toast('New sequence created');
}
async function importDialog() {
  await openModal({ title: 'Import a sequence', wide: true, body: `
    <div class="tabs2" id="imTabs"><button data-t="ncbi">NCBI GenBank</button><button data-t="ena">ENA (EMBL)</button><button data-t="addgene">Addgene</button><button data-t="snap">SnapGene plasmids</button><button data-t="url">From URL</button><button data-t="paste">Paste text</button></div>
    <div id="imBody"></div>`, buttons: [{ label: 'Close', value: null }],
    onOpen: m => {
      const body = $('#imBody', m);
      const fetchText = async (url) => { const r = await fetch(url); if (!r.ok) throw new Error(`Server answered ${r.status}`); return r.text(); };
      const loadText = (txt, nm) => { const r = parseText(txt, nm); if (!r.docs) throw new Error('No sequence in the response.'); addDocs(r.docs); closeModal(null); };
      const netErr = e => `${esc(e.message)}. ${/fetch|network/i.test(e.message) ? 'The request was blocked or there is no internet connection. Download the file in your browser and open it with “Open” instead.' : ''}`;
      const tabs = {
        ncbi: () => {
          body.innerHTML = `<p class="small">Enter an accession (e.g. <span class="mono">L09137</span>, <span class="mono">NC_008095</span>) or search words (e.g. <span class="mono">pUC19 cloning vector</span>).</p><div class="row"><input type="text" id="ncQ" style="flex:1" placeholder="Accession or search term"><button class="btn primary" id="ncGo">Search / load</button></div><div id="ncRes" style="margin-top:10px"></div>`;
          const go = async () => {
            const q = $('#ncQ', m).value.trim(); if (!q) return; const res = $('#ncRes', m); res.innerHTML = '<p class="small">Contacting NCBI…</p>';
            const E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/';
            try {
              const load = async id => { res.innerHTML = '<p class="small">Downloading GenBank record…</p>'; const t = await fetchText(`${E}efetch.fcgi?db=nuccore&id=${encodeURIComponent(id)}&rettype=gbwithparts&retmode=text`); loadText(t, id); };
              if (/^[A-Z]{1,6}_?\d{3,}(\.\d+)?$/i.test(q)) return await load(q);
              const s = JSON.parse(await fetchText(`${E}esearch.fcgi?db=nuccore&retmode=json&retmax=20&term=${encodeURIComponent(q)}`));
              const ids = s.esearchresult?.idlist || []; if (!ids.length) { res.innerHTML = '<p class="small">No records found.</p>'; return; }
              const sm = JSON.parse(await fetchText(`${E}esummary.fcgi?db=nuccore&retmode=json&id=${ids.join(',')}`));
              res.innerHTML = `<table class="tbl"><tr><th>Accession</th><th>Title</th><th>Length</th><th></th></tr>${ids.map(id => { const d = sm.result[id]; return `<tr><td class="mono">${esc(d.caption)}</td><td>${esc(d.title)}</td><td>${fmt(d.slen)} bp</td><td><button class="btn sm" data-id="${id}" data-len="${d.slen}">Load</button></td></tr>`; }).join('')}</table>`;
              res.querySelectorAll('[data-id]').forEach(b => b.onclick = async () => { if (+b.dataset.len > 15e6) return toast('That record is very large (over 15 Mb).', true); try { await load(b.dataset.id); } catch (e) { res.innerHTML = `<p class="small">${netErr(e)}</p>`; } });
            } catch (e) { res.innerHTML = `<p class="small">${netErr(e)}</p>`; }
          };
          $('#ncGo', m).onclick = go; $('#ncQ', m).onkeydown = e => { if (e.key === 'Enter') go(); };
        },
        ena: () => { body.innerHTML = `<p class="small">Load an ENA/EMBL record by accession (e.g. <span class="mono">L09137</span>).</p><div class="row"><input type="text" id="enQ" style="flex:1" placeholder="Accession"><button class="btn primary" id="enGo">Load</button></div><div id="enRes" class="small" style="margin-top:8px"></div>`; $('#enGo', m).onclick = async () => { const q = $('#enQ', m).value.trim(); if (!q) return; $('#enRes', m).textContent = 'Downloading…'; try { loadText(await fetchText(`https://www.ebi.ac.uk/ena/browser/api/embl/${encodeURIComponent(q)}?download=false`), q); } catch (e) { $('#enRes', m).innerHTML = netErr(e); } }; },
        addgene: () => { body.innerHTML = `<p>Addgene does not allow other websites to download its files directly, so this takes two quick steps:</p><ol><li>Enter the Addgene plasmid number and open its sequence page.</li><li>Download the <b>GenBank</b> or <b>SnapGene</b> file there and drop it into pMap (or copy the GenBank text into “Paste text”).</li></ol><div class="row"><input type="text" id="agQ" placeholder="e.g. 50005 or pET-28a" style="flex:1"><a class="btn primary" id="agGo" target="_blank" rel="noopener" href="https://www.addgene.org/search/catalog/plasmids/">Open on Addgene</a></div>`; $('#agQ', m).oninput = e => { const v = e.target.value.trim(); $('#agGo', m).href = /^\d+$/.test(v) ? `https://www.addgene.org/${v}/sequences/` : `https://www.addgene.org/search/catalog/plasmids/?q=${encodeURIComponent(v)}`; }; },
        snap: () => { body.innerHTML = `<p>SnapGene’s free plasmid collection (snapgene.com/plasmids) provides .dna and GenBank downloads for thousands of common vectors.</p><div class="row"><input type="text" id="sgQ" placeholder="e.g. pUC19" style="flex:1"><a class="btn primary" id="sgGo" target="_blank" rel="noopener" href="https://www.snapgene.com/plasmids">Search SnapGene plasmids</a></div><p class="small">Download the .dna file there and drop it here. pMap reads features, primers, notes and colors from .dna files.</p>`; $('#sgQ', m).oninput = e => { $('#sgGo', m).href = `https://www.snapgene.com/search?q=${encodeURIComponent(e.target.value.trim())}`; }; },
        url: () => { body.innerHTML = `<p class="small">Load a raw GenBank, FASTA or EMBL file from a web address that allows downloads from other sites (for example a GitHub “raw” link).</p><div class="row"><input type="text" id="urQ" style="flex:1" placeholder="https://…"><button class="btn primary" id="urGo">Load</button></div><div id="urRes" class="small" style="margin-top:8px"></div>`; $('#urGo', m).onclick = async () => { const u = $('#urQ', m).value.trim(); if (!/^https?:\/\//.test(u)) return toast('Enter a full web address starting with https://', true); $('#urRes', m).textContent = 'Downloading…'; try { loadText(await fetchText(u), u.split('/').pop().replace(/\?.*$/, '')); } catch (e) { $('#urRes', m).innerHTML = netErr(e); } }; },
        paste: () => { body.innerHTML = `<p class="small">Paste GenBank, EMBL or FASTA text, or a plain DNA sequence (for example copied from Addgene’s “GenBank” view).</p><textarea id="psT" class="seqin" rows="10" spellcheck="false"></textarea><div class="row" style="margin-top:8px"><input type="text" id="psN" placeholder="Name (for plain sequences)" style="flex:1"><button class="btn primary" id="psGo">Import</button></div>`; $('#psGo', m).onclick = () => { try { loadText($('#psT', m).value, $('#psN', m).value.trim() || 'Pasted sequence'); } catch (e) { toast(e.message, true); } }; }
      };
      const setT = t => { m.querySelectorAll('#imTabs button').forEach(b => b.classList.toggle('on', b.dataset.t === t)); tabs[t](); };
      m.querySelectorAll('#imTabs button').forEach(b => b.onclick = () => setT(b.dataset.t)); setT('ncbi');
    }
  });
}
function helpDialog() {
  const K = (...k) => k.map(x => `<kbd>${x}</kbd>`).join('+');
  const sc = [
    ['Files', [[K('Ctrl', 'O'), 'Open files (.dna, GenBank, FASTA, EMBL, .ab1 traces, sessions)'], [K('Ctrl', 'S'), 'Save (writes back to the opened file in Chrome and Edge; otherwise downloads GenBank)'], [K('Ctrl', 'Shift', 'S'), 'Save session (all open files, with traces)'], ['Save menu', 'SnapGene .dna, FASTA, feature and primer tables']]],
    ['Editing', [[K('Ctrl', 'Z'), 'Undo'], [K('Ctrl', 'Y') + ' or ' + K('Ctrl', 'Shift', 'Z'), 'Redo'], [K('Ctrl', 'C') + ' / ' + K('Ctrl', 'X') + ' / ' + K('Ctrl', 'V'), 'Copy, cut and paste bases (features travel with copied bases)'], ['A C G T …', 'Type bases at the cursor (IUPAC codes allowed)'], [K('Backspace') + ' / ' + K('Delete'), 'Delete the base before / after the cursor, or the selection']]],
    ['Selecting', [[K('Ctrl', 'A'), 'Select the whole sequence (map or sequence view)'], [K('Shift') + '+click', 'Extend the selection'], [K('Shift') + '+' + K('←') + K('→') + K('↑') + K('↓'), 'Extend the selection in the sequence view'], [K('Home') + ' / ' + K('End'), 'Start / end of the row'], [K('Esc'), 'Clear the selection, close dialogs and menus'], [K('Ctrl', 'G'), 'Go to a position']]],
    ['Finding', [[K('Ctrl', 'F'), 'Quick find: DNA, protein or a feature name'], [K('Enter') + ' / ' + K('Shift', 'Enter'), 'Next / previous match']]],
    ['Map', [[K('Delete'), 'Delete the selected feature or region: choose feature, sequence or both'], ['Scroll', 'Zoom in and out'], [K('Shift') + '+scroll', 'Rotate a circular map; move a linear map left or right'], ['Drag', 'Drag the ring or ruler to select; drag elsewhere to move the map'], [K('F'), 'Fit the whole map in view'], [K('+') + ' / ' + K('−'), 'Zoom in and out'], ['Double-click', 'Edit a feature, primer or comment; open a trace']]],
    ['Window', [[K('Ctrl', 'B'), 'Show or hide the side panel'], [K('Ctrl', 'M'), 'Small map over the sequence'], [K('Ctrl', 'K'), 'Command palette: search every command, feature, enzyme or position'], ['+ next to the tabs', 'New tab with the home screen'], ['Drag a tab', 'Reorder the open files'], [K('?'), 'Shortcut sheet (searchable)']]],
    ['Trace viewer', [[K('←') + ' / ' + K('→'), 'Previous / next difference'], ['Scroll', 'Move along the read'], [K('Ctrl') + '+scroll', 'Zoom']]]
  ];
  openModal({ title: 'pMap · help and keyboard shortcuts', wide: true, body: `<div class="help">
  <p>pMap opens SnapGene <b>.dna</b>, GenBank, EMBL and FASTA files and Sanger traces (<b>.ab1</b>) and works fully offline in your browser. Your work is autosaved in this browser; use <b>Save → Save session</b> for a file you can keep or move to another computer, <b>Save → SnapGene (.dna)</b> to open the result in SnapGene, and <b>Save → GenBank</b> for other tools.</p>
  <h4>Keyboard shortcuts</h4>
  <div class="kbgrid">${sc.map(([g, rows]) => `<div class="kbgroup"><div class="kbhead">${g}</div><table>${rows.map(([k, d]) => `<tr><td class="kbkeys">${k}</td><td>${d}</td></tr>`).join('')}</table></div>`).join('')}</div>
  <h4>Working with pMap</h4>
  <table>
  <tr><td><b>Sequencing traces</b></td><td>Open or drop <b>.ab1</b> files while a construct is open. Each read is quality-trimmed and aligned to the construct on both strands. The <b>Traces</b> tab lists identity, quality and every difference (with the amino-acid change inside coding sequences); <b>View trace</b> opens the chromatogram with quality values.</td></tr>
  <tr><td><b>Coverage and consensus</b></td><td>With several reads, the Traces tab shows how much of the construct is covered on both strands, a verdict for each feature, and the consensus of all reads. <b>Accept</b> changes the reference to match the reads (one Undo step). The map shows coverage as a ring or bar: green both strands, amber one strand, grey not covered.</td></tr>
  <tr><td><b>Compare</b></td><td>The <b>Compare</b> button aligns two open files (parent and derivative) and shows both maps side by side, a numbered list of differences with their effect on features, and the alignment.</td></tr>
  <tr><td><b>Protein view</b></td><td>Click a coding sequence in the Features list, or right-click it on the map: length, molecular weight, pI, charge, extinction coefficient and composition.</td></tr>
  <tr><td><b>Recent files</b></td><td>The home screen lists the files you opened recently. pMap keeps a copy of each in this browser (with your latest changes), so it opens even if the original file has moved.</td></tr>
  <tr><td><b>Map</b></td><td>Circular sequences scroll endlessly on the linear map, so you can bring any region, including the origin, to the centre. <b>Fit</b> shows the whole map again and <b>Export</b> saves it as SVG or PNG.</td></tr>
  <tr><td><b>Feature labels</b></td><td>Show → Feature labels: inside the arrows when they fit (otherwise outside), inside only, always outside, or hidden.</td></tr>
  <tr><td><b>Colors</b></td><td>Settings → Feature colors: choose a color scheme, color features by type, or edit the color of each type.</td></tr>
  <tr><td><b>Right-click</b></td><td>Everywhere: on the map, in the sequence, on file tabs and in the side lists. Options for whatever is under the mouse (edit, copy, digest with this enzyme, open a trace…).</td></tr>
  <tr><td><b>Map style</b></td><td>The <b>Style</b> button on the map: label placement (columns beside the map, as in SnapGene, or around it), shaded or flat arrows, thickness by feature type, color schemes (including colour-blind-safe), a <b>GC content</b> track and a <b>unique-cutter density</b> strip that shows where many unique cutters sit close together.</td></tr>
  <tr><td><b>Small map</b></td><td><b>Small map</b> in the toolbar (<kbd>Ctrl</kbd>+<kbd>M</kbd>) floats a whole-plasmid map over the sequence. The shaded part is what the sequence view is showing; click or drag inside it to jump there. Drag its title bar to move it, its corner to resize, ◯ to switch between circle and line, ⤢ to open it in the main view.</td></tr>
  <tr><td><b>Layout</b></td><td>Drag the splitter, use its ◂ ▸ buttons to hide the map or the sequence, and drag the side panel's edge to resize it. Each file remembers its own view, panel tab, scroll position and map view.</td></tr>
  <tr><td><b>Endless scrolling</b></td><td>A circular sequence has no first or last row: the sequence view keeps scrolling past the origin in both directions. A dashed line marks where base 1 begins again.</td></tr>
  <tr><td><b>Selection strip</b></td><td>Under the map: position, length, GC, Tm, the feature or primer selected (with protein size for a coding sequence), the unique cutters inside, and quick buttons.</td></tr>
  <tr><td><b>Undo history</b></td><td>The ▾ next to Undo lists every step; click one to go back several steps at once (or forward again).</td></tr>
  <tr><td><b>Primer Forge</b></td><td><b>Primers</b> in the toolbar (<kbd>P</kbd>), <b>Design…</b> in the Primers tab, or right-click a selection or feature. Primer Forge opens in a window over pMap (drag its title bar to move it, its corner to resize it, □ or a double-click on the title bar to fill the screen; pMap stays usable behind it) with the file as its template and the selection as the PCR target or the region to sequence (a circular file is rotated when the region crosses the origin; a file over 60 kb sends a window around the selection). A <b>template map</b> above the results shows the file’s features and primers around the selection; hovering a result shades it there, and clicking a feature aims Primer Forge at it. <b>PCR Pairs</b> and <b>Sequencing</b> design primers; <b>Oligo Check</b> scores the primers you already have: with a selection, only those that bind inside it (still checked against the whole file), or all of them with <b>Check all</b> (also in the Primers tab). Without a file, open it from the home screen (or in its own browser tab) and paste any template; <b>+ Add to a new file</b> then makes a pMap file from it. On each result, <b>+ Add to file</b> puts the primers into the file, with optional 5′ restriction-site tails, and <b>Show on map</b> selects them. Buffer conditions are shared with the Primers tab, and pMap uses Primer Forge’s Tm, hairpin and dimer calculations everywhere. <b>? Help</b> in Primer Forge explains every setting. <kbd>Esc</kbd> returns to the map.</td></tr>
  <tr><td><b>Assembly</b></td><td>Plans Gibson / NEBuilder HiFi and In-Fusion cloning: open the vector (selection, region or enzymes), choose inserts from open files (whole, selection or a feature, either orientation), and get primers with overlap tails, overlap Tm checks and the assembled construct as a new file.</td></tr>
  <tr><td><b>Mutations</b></td><td>Traces → <b>Mutations and differences</b>: every difference between the reads and the reference with its cDNA (c.) and protein (p.) name, support and quality; mark intended mutations as <b>Expected</b>, open the trace at a base, save as CSV.</td></tr>
  <tr><td><b>Export</b></td><td>Export → <b>Export or print…</b>: whole map or current view, white or transparent background, title block, legend of feature types, scale bar for linear maps, PNG at 1–4× resolution, or print.</td></tr>
  </table>
  <p class="small">Tm: SantaLucia 1998 nearest-neighbour with von Ahsen Mg²⁺ salt correction. Restriction data: ${ENZYMES.length} common commercial enzymes. Trace quality trimming uses Mott’s method with the cut-off chosen in Settings → Sequencing traces (quality 20, about 1 error in 100 bases, by default). SnapGene .dna export writes the sequence, topology, features, primers, notes and base colors; SnapGene recalculates enzymes when it opens the file.</p></div>` });
}

/* ---------------- settings ---------------- */
function settingsDialog(tab) {
  const S = state.settings;
  const row = (label, ctl, hint) => `<div class="setrow"><div><div class="setlabel">${label}</div>${hint ? `<div class="small">${hint}</div>` : ''}</div><div class="setctl">${ctl}</div></div>`;
  const range = (id, min, max, step, val, unit = ' px') => `<input type="range" id="${id}" min="${min}" max="${max}" step="${step}" value="${val}"><output id="${id}Out">${val}${unit}</output>`;
  const chk = (id, on, label) => `<label><input type="checkbox" id="${id}" ${on ? 'checked' : ''}> ${label}</label>`;
  const G = {}; // one pane per tab
  G.appearance = `<div class="setgroup"><h4>Appearance</h4>
    ${row('Theme', `<div class="seg" id="stTheme">${[['system', 'Match system'], ['light', 'Light'], ['dark', 'Dark']].map(([k, l]) => `<button data-t="${k}" class="${S.theme === k ? 'on' : ''}">${l}</button>`).join('')}</div>`)}
    ${row('Interface text size', range('stUi', 11, 17, 0.5, S.uiFont), 'Menus, panels, dialogs and the status bar')}
    ${row('Toolbar buttons', `<div class="seg" id="stTb">${[['auto', 'Auto'], ['both', 'Icons and labels'], ['icons', 'Icons only'], ['labels', 'Labels only']].map(([k, l]) => `<button data-t="${k}" class="${(S.toolbarStyle || 'auto') === k ? 'on' : ''}">${l}</button>`).join('')}</div>`, 'Auto shows labels when the window is wide enough and icons only when it is narrow. Hover an icon to see its name. Right-click the toolbar to switch quickly.')}
    ${row('Colour-blind-safe mode', chk('stCb', S.cbSafe, 'Use Okabe–Ito colors'), 'Coverage, read differences and trace bases use colors that stay distinct with red–green colour blindness. Choose the Okabe–Ito feature scheme under Colors for features too.')}
  </div>`;
  G.map = `<div class="setgroup"><h4>Map</h4>
    ${row('Label text size', range('stMapF', 8, 15, 0.5, S.mapFont), 'Feature, enzyme and primer labels on the map')}
    ${row('Feature thickness', range('stThick', 8, 32, 1, S.featThick), 'Height of feature arrows on circular and linear maps')}
    ${row('Minimum feature size', range('stMin', 0, 24, 1, S.minFeat), 'Very short features are drawn at least this long so they stay easy to see and click')}
    ${row('Features on the map', `<div class="seg" id="stFeatPos"><button data-p="on" class="${S.featPos !== 'off' ? 'on' : ''}">On the line</button><button data-p="off" class="${S.featPos === 'off' ? 'on' : ''}">Off the line</button></div>`, 'On the line: features sit on the DNA backbone. Off the line: the backbone is drawn on its own and features run beside it.')}
    ${row('Feature arrows', `<div class="seg" id="stFStyle"><button data-p="shaded" class="${S.featStyle !== 'flat' ? 'on' : ''}">Shaded</button><button data-p="flat" class="${S.featStyle === 'flat' ? 'on' : ''}">Flat</button></div>` + chk('stTbt', S.thickByType, 'Thickness by type'))}
    ${row('Feature labels', `<select id="stLabels">${[['auto', 'Inside the arrow when it fits, otherwise outside'], ['inside', 'Inside the arrow only (shortened if needed)'], ['outside', 'Always outside, with leader lines'], ['off', 'Hidden']].map(([k, l]) => `<option value="${k}" ${S.labelStyle === k ? 'selected' : ''}>${l}</option>`).join('')}</select>`)}
    ${row('Labels around a circular map', `<div class="seg" id="stLabLay"><button data-p="columns" class="${S.labLayout !== 'around' ? 'on' : ''}">Columns</button><button data-p="around" class="${S.labLayout === 'around' ? 'on' : ''}">Around the map</button></div>`, 'Columns: labels stacked beside the map in site order, so leader lines never cross (as in SnapGene). Around: each label next to its site.')}
    ${row('Enzyme labels', chk('stEnzPos', S.enzPos, 'Show cut position') + chk('stBold', S.boldUnique, 'Bold unique cutters'))}
    ${row('Extra map tracks', chk('stGc', S.gcRing, 'GC content') + chk('stHeat', S.heatStrip, 'Unique-cutter density'), 'GC content: GC-rich regions outward or up, AT-rich inward or down. Density: orange where many unique cutters sit close together.')}
    ${row('Small map', chk('stMini', S.miniMap, 'Float a small map over the sequence'), 'Also the “Small map” button in the toolbar, or Ctrl+M. Drag its title bar to move it.')}
  </div>`;
  G.colors = `<div class="setgroup"><h4>Feature colors</h4>
    ${row('Colour strength', range('stSat', 1, 2, 0.05, S.satBoost, '×'), 'Lifts the saturation of pale colors saved in a file so features stand out on screen. 1× leaves every colour exactly as saved; the file itself is never changed.')}
    ${row('Colors on the map and sequence', `<div class="seg" id="stCMode"><button data-m="file" class="${S.colorMode !== 'type' ? 'on' : ''}">Each feature’s own color</button><button data-m="type" class="${S.colorMode === 'type' ? 'on' : ''}">Color by feature type</button></div>`, 'Own colors are the ones saved in the file. Coloring by type uses the scheme below and does not change the file.')}
    ${row('Color scheme', `<select id="stScheme">${Object.entries(SCHEMES).map(([k, v]) => `<option value="${k}" ${S.colorScheme === k ? 'selected' : ''}>${v.name}</option>`).join('')}<option value="custom" ${S.colorScheme === 'custom' ? 'selected' : ''}>Custom</option></select>`, 'Also used for new features and for files without colors')}
    <div class="ctypes" id="stTypes"></div>
    <div class="row" style="margin-top:8px"><button class="btn sm" id="stApply" ${activeDoc() ? '' : 'disabled'}>Recolor features in this file by type</button><span class="small">Changes the saved colors (can be undone)</span></div>
  </div>`;
  G.sequence = `<div class="setgroup"><h4>Sequence</h4>
    ${row('Sequence text size', range('stSeqF', 10, 22, 0.5, S.seqFont))}
    ${row('Space between rows', range('stGap', 0, 40, 2, S.lineGap || 0), 'Extra blank space above and below each row of bases')}
    ${row('Bases per row', `<select id="stBpr">${[0, 30, 40, 50, 60, 70, 80, 100, 120, 150].map(v => `<option value="${v}" ${S.bpr === v ? 'selected' : ''}>${v ? v : 'Fit to window'}</option>`).join('')}</select>`, 'A fixed number is used when it fits the window')}
    ${row('Layout', chk('stGroup', S.group, 'Space every 10 bases') + chk('stComp', S.comp, 'Complementary strand'))}
    ${row('Common features', chk('stAuto', S.autoDetect !== false, 'Look for common features when a file without features is opened'), 'Runs in the background. The map then offers to add what it found; nothing is added until you say so.')}
    <p class="small">A circular sequence scrolls on past the origin in both directions, so there is no first or last row.</p>
  </div>`;
  G.traces = `<div class="setgroup"><h4>Sequencing traces</h4>
    ${row('Chromatograms', chk('stChrom', S.chrom !== false, 'Show chromatograms under aligned reads in the sequence view'))}
    ${row('Chromatogram height', range('stTraceH', 24, 120, 2, S.traceH || 46))}
    ${row('Reads on the map', `<select id="stReadMap">${[['both', 'Read arrows and coverage track'], ['coverage', 'Coverage track only'], ['reads', 'Read arrows only']].map(([k, l]) => `<option value="${k}" ${(S.readMap || 'both') === k ? 'selected' : ''}>${l}</option>`).join('')}</select>`)}
    ${row('Read labels on the map', `<select id="stReadLab">${[['hover', 'Only when hovering a read'], ['summary', 'One label for all reads'], ['all', 'A label for every read']].map(([k, l]) => `<option value="${k}" ${(S.readLabels || 'hover') === k ? 'selected' : ''}>${l}</option>`).join('')}</select>`, 'Hovering a read or the coverage track always shows its details')}
    ${row('Bases used for alignment', `<select id="stTrimQ">${[['blue', 'Blue only: quality 30 and higher'], ['yellow', 'Blue and yellow: quality 20 and higher'], ['red', 'All bases, including red (no trimming)']].map(([k, l]) => `<option value="${k}" ${(S.trimQ || 'yellow') === k ? 'selected' : ''}>${l}</option>`).join('')}</select>`, 'Low-quality read ends below this cut-off are not aligned to the template. A region you drag-select on a read in the Traces panel overrides this.')}
  </div>`;
  const ICO = { appearance: '<path d="M5 7h14M5 12h14M5 17h14"/><circle cx="9" cy="7" r="2.1" fill="var(--surface)"/><circle cx="15" cy="12" r="2.1" fill="var(--surface)"/><circle cx="8" cy="17" r="2.1" fill="var(--surface)"/>', map: '<circle cx="12" cy="12" r="8.5"/><path d="M12 3.5a8.5 8.5 0 0 1 8.5 8.5"/>', colors: '<circle cx="12" cy="12" r="8.5"/><circle cx="8.6" cy="10" r="1.4" fill="currentColor" stroke="none"/><circle cx="12" cy="7.6" r="1.4" fill="currentColor" stroke="none"/><circle cx="15.4" cy="10" r="1.4" fill="currentColor" stroke="none"/>', sequence: '<path d="M4 7h16M4 12h16M4 17h11"/>', traces: '<path d="M3 17c1.6 0 2-8 3.6-8S8.6 17 10.2 17s1.6-5 3.2-5 1.6 5 3.2 5 2-9 3.4-9"/>' };
  const TABS = [['appearance', 'Appearance'], ['map', 'Map'], ['colors', 'Colors'], ['sequence', 'Sequence'], ['traces', 'Traces']];
  const cur = TABS.some(t => t[0] === tab) ? tab : (state.setTab && TABS.some(t => t[0] === state.setTab) ? state.setTab : 'appearance');
  const body = `<div class="settabs" id="setTabs" role="tablist">${TABS.map(([k, l]) => `<button data-s="${k}" class="${k === cur ? 'on' : ''}" role="tab" aria-selected="${k === cur}"><svg viewBox="0 0 24 24" aria-hidden="true">${ICO[k]}</svg><span class="stl">${l}</span></button>`).join('')}</div>
    ${TABS.map(([k]) => `<div class="setpane" data-pane="${k}" ${k === cur ? '' : 'hidden'}>${G[k]}</div>`).join('')}`;
  openModal({
    title: 'Settings', body, cls: 'setmodal', buttons: [{ label: 'Reset to defaults', action: () => { const keep = { show: S.show, tm: S.tm, enzFilter: S.enzFilter, split: S.split, lock: S.lock, minAnneal: S.minAnneal, orfMin: S.orfMin, panel: S.panel, sideW: S.sideW }; Object.assign(state.settings, clone(DEFAULT_SETTINGS), keep); saveSettings(); applySettings(); afterSettings(); closeModal(null); settingsDialog(state.setTab); return false; } }, { label: 'Done', primary: true, value: null }],
    onOpen: m => {
      const live = () => { saveSettings(); applySettings(); afterSettings(); };
      $('#setTabs', m).onclick = e => { const b = e.target.closest('button'); if (!b) return; state.setTab = b.dataset.s; $$('#setTabs button', m).forEach(x => { const on = x === b; x.classList.toggle('on', on); x.setAttribute('aria-selected', on); }); m.querySelectorAll('.setpane').forEach(x => x.hidden = x.dataset.pane !== b.dataset.s); m.querySelector('.mbody').scrollTop = 0; };
      $('#stTb', m).onclick = e => { const b = e.target.closest('button'); if (!b) return; S.toolbarStyle = b.dataset.t; $$('#stTb button', m).forEach(x => x.classList.toggle('on', x === b)); live(); };
      $('#stTheme', m).onclick = e => { const b = e.target.closest('button'); if (!b) return; S.theme = b.dataset.t; $$('#stTheme button', m).forEach(x => x.classList.toggle('on', x === b)); live(); };
      [['stUi', 'uiFont', ' px'], ['stMapF', 'mapFont', ' px'], ['stThick', 'featThick', ' px'], ['stMin', 'minFeat', ' px'], ['stSeqF', 'seqFont', ' px'], ['stTraceH', 'traceH', ' px'], ['stGap', 'lineGap', ' px'], ['stSat', 'satBoost', '×']].forEach(([id, key, unit]) => { const el = $('#' + id, m); el.oninput = () => { S[key] = +el.value; $('#' + id + 'Out', m).textContent = (unit === '×' ? (+el.value).toFixed(2) : el.value) + unit; live(); }; });
      [['stEnzPos', 'enzPos'], ['stBold', 'boldUnique'], ['stGroup', 'group'], ['stComp', 'comp'], ['stCb', 'cbSafe'], ['stAuto', 'autoDetect'], ['stTbt', 'thickByType'], ['stGc', 'gcRing'], ['stHeat', 'heatStrip']].forEach(([id, key]) => { $('#' + id, m).onchange = e => { S[key] = e.target.checked; live(); }; });
      $('#stMini', m).onchange = e => { S.miniMap = e.target.checked; saveSettings(); renderMini(); };
      $('#stBpr', m).onchange = e => { S.bpr = +e.target.value; live(); };
      $('#stChrom', m).onchange = e => { S.chrom = e.target.checked; live(); };
      $('#stTrimQ', m).onchange = e => { S.trimQ = e.target.value; live(); renderAll(); };
      $('#stReadMap', m).onchange = e => { S.readMap = e.target.value; live(); };
      $('#stReadLab', m).onchange = e => { S.readLabels = e.target.value; live(); };
      $('#stLabels', m).onchange = e => { S.labelStyle = e.target.value; live(); syncShowMenu(); };
      $('#stFeatPos', m).onclick = e => { const b = e.target.closest('button'); if (!b) return; S.featPos = b.dataset.p; $$('#stFeatPos button', m).forEach(x => x.classList.toggle('on', x === b)); live(); };
      $('#stLabLay', m).onclick = e => { const b = e.target.closest('button'); if (!b) return; S.labLayout = b.dataset.p; $$('#stLabLay button', m).forEach(x => x.classList.toggle('on', x === b)); live(); };
      $('#stFStyle', m).onclick = e => { const b = e.target.closest('button'); if (!b) return; S.featStyle = b.dataset.p; $$('#stFStyle button', m).forEach(x => x.classList.toggle('on', x === b)); live(); };
      const types = () => { const C = schemeColors(); $('#stTypes', m).innerHTML = COLOR_KEYS.map(([k, l]) => `<label class="ctype"><input type="color" data-ck="${esc(k)}" value="${C[k]}"><span>${l}</span></label>`).join(''); $$('#stTypes [data-ck]', m).forEach(inp => inp.oninput = () => { if (S.colorScheme !== 'custom') { S.customColors = { ...schemeColors() }; S.colorScheme = 'custom'; $('#stScheme', m).value = 'custom'; } S.customColors[inp.dataset.ck] = inp.value; live(); }); };
      types();
      $('#stScheme', m).onchange = e => { const v = e.target.value; if (v === 'custom' && !Object.keys(S.customColors || {}).length) S.customColors = { ...schemeColors() }; S.colorScheme = v; types(); live(); };
      $('#stCMode', m).onclick = e => { const b = e.target.closest('button'); if (!b) return; S.colorMode = b.dataset.m; $$('#stCMode button', m).forEach(x => x.classList.toggle('on', x === b)); live(); };
      $('#stApply', m).onclick = () => { const d = activeDoc(); if (!d || !d.features.length) return toast('This file has no features.'); pushUndo(d, 'Recolor features by type'); d.features.forEach(f => f.color = defaultColor(f.type)); afterEdit(`Recolored ${d.features.length} features with the “${S.colorScheme === 'custom' ? 'Custom' : SCHEMES[S.colorScheme].name}” scheme`); };
    }
  });
}
function afterSettings() { SV.key = ''; renderViews(); if (activeDoc()) renderSide(); }
