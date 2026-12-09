/* ============================================================
   RESTRICTION CLONING AND GOLDEN GATE: THE DIALOG
   cloRunRL / cloRunGG turn the dialog's choices into a ligJob (see 60-ligation-cloning.js) and need no screen,
   so the tests call them directly. cloningDialog() only draws their answers.
   ============================================================ */
const cloName = s => String(s || 'part').replace(/\.[^.]+$/, '').replace(/[^A-Za-z0-9_-]+/g, '_').replace(/^_+|_+$/g, '').slice(0, 24) || 'part';
const cloClean = s => String(s || '').toUpperCase().replace(/[^ACGT]/g, '');
const CLO_COLORS = ['#8fb5de', '#9fcf9a', '#efcf95', '#e3a4a6', '#c4b5e3', '#94d0cb', '#efbfd8'];

// a source chosen in the dialog (an open file, its selection, or a pasted sequence) as something ligJob can use
function cloSource(x) {
  if (x.src === 'paste') return { name: x.name || 'pasted sequence', seq: cloClean(x.paste), circular: false, doc: null, srcStart: 0 };
  const d = state.docs.find(z => z.id === x.src); if (!d) return null;
  const s = d._sel;
  if (x.part === 'sel' && s && s.len) return { name: `${d.name} (selection)`, seq: subseq(d, s.start, s.len), circular: false, doc: d, srcStart: s.start };
  return { name: d.name, seq: d.seq, circular: d.circular, doc: d, srcStart: 0 };
}
// the PCR product of a template with two primer tails, as a stand-in document that keeps the template's features
function cloPcrInput(src, tailF, tailR) {
  const seq = tailF + src.seq + revcomp(tailR); let features = [];
  if (src.doc) features = annotationsInRange(src.doc, { start: src.srcStart, len: src.seq.length }).features.map(f => ({ ...f, start: f.start + tailF.length }));
  return { seq, circular: false, doc: { seq, features, colorRanges: [] }, srcStart: 0 };
}
// a whole circular file is usually a donor plasmid that already carries the sites; a linear file or a selection is a template for PCR
const cloDefMode = x => { const d = state.docs.find(z => z.id === x.src); return d && d.circular && x.part !== 'sel' ? 'ready' : 'primers'; };
const cloPrimer = (name, p, note) => ({ name, seq: p.seq, tail: p.tail, ann: p.ann, tm: p.tm, notes: note });

/* ---- restriction–ligation ---- */
function cloRunRL(C) {
  const v = state.docs.find(d => d.id === C.vecId); if (!v) return { err: 'Open the vector first.' };
  const R = C.rl, X = R.ins, venz = [...new Set([R.e1, R.e2].filter(Boolean))];
  if (!venz.length) return { err: 'Choose the enzyme (or two enzymes) that open the vector.' };
  const src = cloSource(X); if (!src || !src.seq) return { err: 'Choose the insert, or paste its sequence.' };
  const ie = [X.e1 || R.e1, X.e2 || R.e2].filter(Boolean), ienz = [...new Set(ie)];
  let ins = { name: src.name, seq: src.seq, circular: src.circular, doc: src.doc, srcStart: src.srcStart, enzymes: ienz, role: 'insert' }, primers = null;
  if (X.pcr) {
    if (src.circular) return { err: 'To add the sites by PCR, set “Part” to the selection you want to amplify (a whole circular sequence cannot be amplified end to end).' };
    const P = rePrimers(src.seq, ie[0], ie[1] || ie[0], { clamp: cloClean(X.clamp), tm: R.tm }); if (P.err) return { err: P.err };
    const nm = cloName(src.name); primers = [cloPrimer(`${nm}_${ie[0]}_F`, P.fwd, `adds ${ie[0]}`), cloPrimer(`${nm}_${ie[1] || ie[0]}_R`, P.rev, `adds ${ie[1] || ie[0]}`)];
    const pi = cloPcrInput(src, P.fwd.tail, P.rev.tail); ins = { ...ins, seq: pi.seq, circular: false, doc: pi.doc, srcStart: 0 };
  }
  const vec = { name: v.name, seq: v.seq, circular: v.circular, doc: v, srcStart: 0, enzymes: venz, role: 'vector', pick: R.vecPick };
  return { job: ligJob([vec, ins], { mode: 'rl' }), primers, venz, ienz };
}

/* ---- Golden Gate ---- */
function cloRunGG(C) {
  const v = state.docs.find(d => d.id === C.vecId); if (!v) return { err: 'Open the destination vector first.' };
  const G = C.gg, e = ENZ_BY_NAME[G.enz], ohLen = e.bot - e.top, site = e.site, rcs = revcomp(site);
  const free = f => !f.body.includes(site) && !f.body.includes(rcs);       // a piece that still carries the site would be cut again
  const dd = ligDigest(v.seq, v.circular, [G.enz]), back = dd.frags.filter(free);
  if (dd.uncut) return { err: `${v.name} has no ${G.enz} site. A Golden Gate destination carries two ${G.enz} sites with the part region between them; cutting leaves the backbone and releases that region.` };
  if (back.length !== 1) return { err: `${v.name} has ${dd.counts[G.enz]} ${G.enz} site(s). A destination should give exactly one piece without a site (the backbone) when cut with ${G.enz}; it gave ${back.length}.` };
  const bb = back[0], parts = G.parts.map((x, i) => ({ x, i, s: cloSource(x) }));
  if (!parts.length) return { err: 'Add at least one part.' };
  for (const p of parts) if (!p.s || !p.s.seq) return { err: `Part ${p.i + 1}: choose a file, or paste its sequence.` };
  // the overhangs a ready-made part already has (cut it and look)
  const ends = parts.map(p => {
    if (p.x.mode !== 'ready') return null;
    const d = ligDigest(p.s.seq, p.s.circular, [G.enz]); if (d.uncut) return null;
    const fr = d.frags.filter(free).filter(f => p.s.circular || (f.left !== 'end' && f.right !== 'end'));
    return fr.length === 1 ? { L: fr[0].Ls, R: fr[0].Rs } : null;
  });
  const k = parts.length, J = new Array(k + 1).fill(''), auto = new Array(k + 1).fill(false);
  J[0] = bb.Rs; J[k] = bb.Ls;                                           // the backbone decides the two outer overhangs
  for (let i = 1; i < k; i++) J[i] = (ends[i - 1] && ends[i - 1].R) || (ends[i] && ends[i].L) || cloClean(G.junc[i]);
  const blank = []; for (let i = 1; i < k; i++) if (!J[i]) blank.push(i);
  if (blank.length) { const sug = ggSuggestOverhangs(blank.length, ohLen, J.filter(Boolean)); blank.forEach((i, n) => { J[i] = sug[n] || ''; auto[i] = true; }); }
  const jn = J.map((oh, i) => ({ name: i === 0 ? 'Destination → Part 1' : i === k ? `Part ${k} → Destination` : `Part ${i} → Part ${i + 1}`, oh }));
  const check = ggOverhangCheck(jn), bad = [];
  J.forEach((oh, i) => { if (oh && oh.length !== ohLen) bad.push(`${jn[i].name}: ${G.enz} leaves ${ohLen}-nt overhangs, not ${oh.length}.`); });
  parts.forEach((p, i) => { const en = ends[i]; if (!en) return; if (en.L !== J[i]) bad.push(`Part ${i + 1} begins with ${en.L}, but its neighbour on the left ends with ${J[i]}.`); if (en.R !== J[i + 1]) bad.push(`Part ${i + 1} ends with ${en.R}, but its neighbour on the right begins with ${J[i + 1]}.`); });
  const primers = [], inputs = [{ name: v.name, seq: v.seq, circular: v.circular, doc: v, srcStart: 0, enzymes: [G.enz], role: 'vector' }];
  for (const p of parts) {
    const nm = cloName(p.s.name);
    if (p.x.mode === 'primers') {
      if (p.s.circular) return { err: `Part ${p.i + 1}: to design primers, set “Part” to the selection you want to amplify (a whole circular sequence cannot be amplified end to end).` };
      if (!/^[ACGT]+$/.test(J[p.i]) || !/^[ACGT]+$/.test(J[p.i + 1]) || J[p.i].length !== ohLen || J[p.i + 1].length !== ohLen) return { err: `Part ${p.i + 1}: both overhangs must be ${ohLen} letters (A, C, G, T).` };
      const P = ggPrimers(p.s.seq, G.enz, J[p.i], J[p.i + 1], { clamp: cloClean(G.clamp), tm: G.tm }); if (P.err) return { err: P.err };
      primers.push(cloPrimer(`${nm}_${G.enz}_F`, P.fwd, `${G.enz} site + ${J[p.i]} overhang`), cloPrimer(`${nm}_${G.enz}_R`, P.rev, `${G.enz} site + ${J[p.i + 1]} overhang`));
      const pi = cloPcrInput(p.s, P.fwd.tail, P.rev.tail);
      inputs.push({ name: p.s.name, seq: pi.seq, circular: false, doc: pi.doc, srcStart: 0, enzymes: [G.enz], role: 'insert' });
    } else inputs.push({ name: p.s.name, seq: p.s.seq, circular: p.s.circular, doc: p.s.doc, srcStart: p.s.srcStart, enzymes: [G.enz], role: 'insert' });
  }
  return { job: ligJob(inputs, { mode: 'gg' }), e, J, auto, jn, check, bad, primers, ends, bb };
}

/* ---- the new document ---- */
function cloProductDoc(prod, o) {
  const D = newDoc({ name: o.name.slice(0, 120), seq: prod.seq, circular: true });
  D.features = prod.features.slice();
  prod.spans.forEach(sp => { const p = prod.pieces[sp.i]; if (p.role === 'vector') return; D.features.push(mkFeature({ name: p.name, type: 'misc_feature', start: sp.start, len: sp.len, strand: sp.flip ? -1 : 1, notes: 'piece added by cloning' })); });
  if (o.scars) prod.junctions.forEach(j => D.features.push(mkFeature({ name: `${o.scars} overhang ${j.seq}`, type: 'misc_feature', start: j.start, len: j.len, strand: 0, notes: 'junction made by Golden Gate' })));
  D.primers = (o.primers || []).map(p => mkPrimer({ name: p.name, seq: p.seq, notes: p.notes }));
  D.notes = { description: o.desc, fields: {} }; D.dirty = true; return D;
}

/* ---- the dialog ---- */
function cloningDialog(tab) {
  const vec0 = activeDoc(); if (!vec0) return toast('Open the vector first: the file you want to clone into.');
  let C = state.clo;
  if (!C || !state.docs.some(d => d.id === C.vecId)) {
    const other = state.docs.find(d => d.id !== vec0.id);
    const part = () => other ? { src: other.id, part: other._sel?.len ? 'sel' : 'all', paste: '' } : { src: 'paste', paste: '' };
    C = state.clo = { tab: 'rl', vecId: vec0.id, rl: { e1: '', e2: '', vecPick: undefined, tm: 60, ins: { ...part(), e1: '', e2: '', pcr: false, clamp: 'ATACAT' }, sel: 0 },
      gg: { enz: 'BsaI', tm: 60, clamp: 'ATACAT', junc: [], parts: [{ ...part(), mode: 'primers' }], sel: 0 } };
    C.gg.parts[0].mode = cloDefMode(C.gg.parts[0]);
  }
  if (C.vecId !== vec0.id) { C.vecId = vec0.id; C.rl.e1 = C.rl.e2 = ''; C.gg.junc = []; }      // the file in front is the vector, as in the Assembly dialog
  if (tab) C.tab = tab;
  const vecDoc = () => state.docs.find(d => d.id === C.vecId);
  const docOpts = cur => state.docs.map(d => `<option value="${d.id}" ${d.id === cur ? 'selected' : ''}>${esc(d.name)}</option>`).join('') + `<option value="paste" ${cur === 'paste' ? 'selected' : ''}>Paste a sequence…</option>`;
  const partOpts = x => { const d = state.docs.find(z => z.id === x.src); if (!d) return ''; const s = d._sel; return `<option value="all" ${x.part !== 'sel' ? 'selected' : ''}>Whole sequence (${fmt(d.seq.length)} bp)</option><option value="sel" ${x.part === 'sel' ? 'selected' : ''} ${s && s.len ? '' : 'disabled'}>Selection${s && s.len ? ` (${fmt(s.len)} bp)` : ' (select a region on the map first)'}</option>`; };
  const srcRow = (x, key) => `<select data-${key}="src">${docOpts(x.src)}</select>${x.src === 'paste' ? `<input data-${key}="paste" placeholder="Paste DNA here" value="${esc(x.paste || '')}" style="min-width:240px">` : `<select data-${key}="part">${partOpts(x)}</select>`}`;
  const enzOpts = (cnt, cur, first) => {                     // cnt: { name: sites }; grouped by how often they cut
    const all = Object.entries(cnt).filter(([n]) => ENZ_BY_NAME[n] && !isTypeIIS(ENZ_BY_NAME[n]));
    const once = all.filter(([, c]) => c === 1).map(([n]) => n).sort(), few = all.filter(([, c]) => c > 1 && c <= 3).sort((a, b) => a[1] - b[1] || a[0].localeCompare(b[0]));
    const o = (n, t) => `<option value="${n}" ${n === cur ? 'selected' : ''}>${t}</option>`;
    return (first !== undefined ? o('', first) : o('', 'none')) + (once.length ? `<optgroup label="Cut once">${once.map(n => o(n, n)).join('')}</optgroup>` : '') + (few.length ? `<optgroup label="Cut 2–3 times">${few.map(([n, c]) => o(n, `${n} · ${c} sites`)).join('')}</optgroup>` : '');
  };
  const sitesOf = seq => { const s = findEnzymeSites({ seq, circular: false, _ver: 1 }), o = {}; for (const k in s) o[k] = s[k].length; return o; };
  const sitesOfDoc = d => { const s = findEnzymeSites(d), o = {}; for (const k in s) o[k] = s[k].length; return o; };
  let RES = null;
  const body = `<div class="seg" id="clTabs"><button data-tab="rl">Restriction–ligation</button><button data-tab="gg">Golden Gate</button><button data-tab="ae">Allelic exchange</button></div><div id="clBody" style="margin-top:10px"></div>`;
  openModal({ title: 'Cloning with restriction enzymes', wide: true, cls: 'asmmodal', body,
    buttons: [{ label: 'Close', value: null },
      { label: 'Copy primer list', action: () => { const P = RES && RES.primers; if (!P || !P.length) { toast('No primers in this design.'); return false; } copyText(P.map(p => `${p.name}\t${p.seq}`).join('\n'), `Copied ${P.length} primers (name and sequence, tab separated)`); return false; } },
      { label: 'Open the construct', primary: true, action: () => {
        if (!RES || RES.err || !RES.job || !RES.job.products.length) { toast('No construct to open yet.'); return false; }
        const prod = RES.job.products[Math.min(C[C.tab].sel || 0, RES.job.products.length - 1)], v = vecDoc(), gg = C.tab === 'gg';
        const names = RES.job.inputs.slice(1).map(x => x.name).join(' + ');
        const D = cloProductDoc(prod, { name: `${v.name} + ${names}`, scars: gg ? C.gg.enz : '', primers: RES.primers,
          desc: gg ? `Golden Gate assembly designed in pMap with ${C.gg.enz}: ${names} into ${v.name}. Numbering starts at the first base of the destination backbone after its cut.` : `Restriction–ligation designed in pMap: ${names} into ${v.name} cut with ${RES.venz.join(' + ')}. Numbering starts at the first base of the vector piece after its cut.` });
        setTimeout(() => { addDocs([D]); toast(`Opened ${D.name} (${fmt(D.seq.length)} bp)${D.primers.length ? ` with ${D.primers.length} primers` : ''}`); }, 0);
      } }],
    onOpen: m => {
      const tabs = () => m.querySelectorAll('#clTabs button').forEach(b => b.classList.toggle('on', b.dataset.tab === C.tab));
      m.querySelectorAll('#clTabs button').forEach(b => b.onclick = () => { if (b.dataset.tab === 'ae') { closeModal(null); setTimeout(allelicDialog, 0); return; } C.tab = b.dataset.tab; draw(); });
      const vecBlock = () => { const v = vecDoc(); return `<div class="frag"><span class="fn">V</span><div><div class="fsrc"><b>${C.tab === 'gg' ? 'Destination' : 'Vector'}</b> <select data-v="vec">${state.docs.map(d => `<option value="${d.id}" ${d.id === C.vecId ? 'selected' : ''}>${esc(d.name)}</option>`).join('')}</select> <span class="small">${fmt(v.seq.length)} bp${v.circular ? '' : ' · linear'}</span></div>`; };
      const primerTable = P => !P || !P.length ? '' : `<h4 class="ph">Primers</h4><table class="tbl ptbl"><tr><th>Primer</th><th>Sequence 5′→3′ <span class="small">(tail lowercase · annealing part uppercase)</span></th><th>nt</th><th title="Tm of the part that anneals to the template">Tm (anneal)</th></tr>${P.map(p => `<tr><td><b>${esc(p.name)}</b></td><td class="mono"><span class="tail">${esc(p.tail)}</span><span class="ann">${esc(p.ann)}</span></td><td>${p.seq.length}</td><td>${p.tm.toFixed(1)} °C</td></tr>`).join('')}</table><p class="small">Tm uses the settings of the Primers tab (SantaLucia nearest-neighbour, ${state.settings.tm.na} mM Na⁺${state.settings.tm.mg ? `, ${state.settings.tm.mg} mM Mg²⁺` : ''}). The 5′ extra bases help the enzyme cut near the end of a PCR product.</p>`;
      const bar = (prod, gg) => {
        const W = 820, tot = prod.spans.reduce((t, s) => t + s.len, 0) || 1; let x = 0, svg = `<svg class="asmbar" viewBox="0 0 ${W} 62" preserveAspectRatio="none" aria-label="Pieces of the assembled construct">`;
        prod.spans.forEach((s, i) => { const w = Math.max(30, s.len / tot * (W - 10 * prod.spans.length)), p = prod.pieces[s.i], c = p.role === 'vector' ? '#c3cbd6' : CLO_COLORS[i % CLO_COLORS.length];
          svg += `<rect x="${x}" y="18" width="${w}" height="28" rx="5" fill="${c}"/><text x="${x + w / 2}" y="36" text-anchor="middle" font-size="12" fill="#1e2834">${esc((s.flip ? '◂ ' : '') + (p.name.length > w / 7 ? p.name.slice(0, Math.max(3, Math.floor(w / 7) - 1)) + '…' : p.name))}</text>`;
          const j = prod.junctions[i], last = i === prod.spans.length - 1; if (j && gg) svg += `<text x="${last ? W : x + w + 5}" y="12" text-anchor="${last ? 'end' : 'middle'}" font-size="11" fill="#5a6b7d">${esc(j.seq)}</text>`;
          x += w + 10; });
        return svg + '</svg>';
      };
      const productTable = (job, tabKey) => {
        const S = C[tabKey], gg = tabKey === 'gg';
        if (S.sel >= job.products.length) S.sel = 0;
        const rows = job.products.map((p, i) => {
          const ins = p.order.slice(1).map(o => `${o.flip ? '◂ reverse' : 'forward ▸'}`).join(', '), j = p.sites.atJunction.map(x => x.enz), el = Object.entries(p.sites.elsewhere);
          return `<tr class="click ${i === S.sel ? 'on' : ''}" data-prod="${i}"><td><input type="radio" name="clP" ${i === S.sel ? 'checked' : ''}></td><td>${gg ? 'Parts in order, ' : 'Insert '}${esc(ins)}</td><td>${fmt(p.seq.length)} bp</td><td>${j.length ? esc([...new Set(j)].join(', ')) + ' regenerated' : '<span class="chip">no site left at the junctions</span>'}</td><td>${el.length ? el.map(([n, c]) => `<span class="chip warn">${esc(n)} also cuts ${c}× elsewhere</span>`).join(' ') : '<span class="chip good">no other site</span>'}</td></tr>`;
        }).join('');
        const cut = [...new Set(job.products[S.sel].cut || [])];
        return `<table class="tbl"><tr><th></th><th>Orientation</th><th>Size</th><th>Sites at the junctions</th><th>Same enzymes elsewhere</th></tr>${rows}</table>${bar(job.products[S.sel], gg)}${cut.length ? `<p class="small"><span class="chip warn">Cut through</span> ${cut.length} feature${cut.length > 1 ? 's are' : ' is'} interrupted by a cut and not carried over: ${esc(cut.slice(0, 8).join(', '))}${cut.length > 8 ? '…' : ''}. The common-feature search runs on the new file and marks what is left of them.</p>` : ''}`;
      };
      const digestTable = job => `<h4 class="ph">What the enzymes cut out</h4><table class="tbl"><tr><th>File</th><th>Pieces</th></tr>${job.inputs.map((x, i) => `<tr><td>${esc(x.name)}</td><td>${job.digs[i].frags.length ? job.digs[i].frags.map((f, k) => `<span class="chip ${job.products[C[C.tab].sel || 0]?.pieces[i].fragIdx === k ? 'good' : ''}" title="left end ${esc(ohText(f.Ls, f.Lk))}; right end ${esc(ohText(f.Rs, f.Rk))}">${fmt(f.size)} bp · ${esc(f.left)}…${esc(f.right)}</span>`).join(' ') : '<span class="small">not cut</span>'}</td></tr>`).join('')}</table><p class="small">A green piece is the one used in the selected construct. The small ends of a cut PCR product are left out, as they would be after clean-up.</p>`;
      const issuesHtml = job => (job.issues.map(i => `<div class="card"><span class="chip ${i.level === 'error' ? 'bad' : 'warn'}">${i.level === 'error' ? 'Problem' : 'Note'}</span> ${esc(i.msg)}</div>`).join('')) + (!job.products.length && job.diag.length ? `<ul class="small">${job.diag.map(d => `<li>${esc(d)}</li>`).join('')}</ul>` : '');

      /* ---------- restriction–ligation ---------- */
      const drawRL = () => {
        const R = C.rl, X = R.ins, v = vecDoc(), vc = sitesOfDoc(v); let h = `<h4 class="ph">1 · Vector</h4>` + vecBlock();
        h += `<div class="fsrc small" style="margin-top:4px">Open it with <select data-r="e1">${enzOpts(vc, R.e1, 'enzyme…')}</select> and <select data-r="e2">${enzOpts(vc, R.e2, 'second enzyme (optional)')}</select></div></div></div>`;
        h += `<h4 class="ph">2 · Insert</h4><div class="frag"><span class="fn">1</span><div><div class="fsrc">${srcRow(X, 'i')}</div>`;
        const src = cloSource(X), ic = src && src.seq ? sitesOf(src.seq) : {};
        const pcrOpts = cur => { const names = Object.keys(ENZ_BY_NAME).filter(n => !isTypeIIS(ENZ_BY_NAME[n])).sort(); return `<option value="">same as the vector${R.e1 ? ' (' + [R.e1, R.e2].filter(Boolean).join(', ') + ')' : ''}</option>` + names.map(n => `<option value="${n}" ${n === cur ? 'selected' : ''}>${n}${ic[n] ? ` · cuts the insert ${ic[n]}×` : ''}</option>`).join(''); };
        const readyOpts = cur => `<option value="">same as the vector${R.e1 ? ' (' + [R.e1, R.e2].filter(Boolean).join(', ') + ')' : ''}</option>` + Object.entries(ic).filter(([n, c]) => c > 0 && ENZ_BY_NAME[n] && !isTypeIIS(ENZ_BY_NAME[n])).sort((a, b) => a[1] - b[1] || a[0].localeCompare(b[0])).map(([n, c]) => `<option value="${n}" ${n === cur ? 'selected' : ''}>${n} · ${c} site${c > 1 ? 's' : ''}</option>`).join('');
        h += `<div class="fsrc small" style="margin-top:4px">Cut the insert with <select data-i="e1">${X.pcr ? pcrOpts(X.e1) : readyOpts(X.e1)}</select> and <select data-i="e2">${X.pcr ? pcrOpts(X.e2) : readyOpts(X.e2)}</select></div>`;
        h += `<div class="fsrc small" style="margin-top:4px"><label><input type="checkbox" data-i="pcr" ${X.pcr ? 'checked' : ''}> The insert does not have these sites yet: add them by PCR (designs the primers)</label></div>`;
        if (X.pcr) h += `<div class="fsrc small" style="margin-top:4px">Extra 5′ bases <input data-i="clamp" value="${esc(X.clamp)}" style="width:90px" class="mono"> annealing Tm <input type="number" data-r="tm" min="45" max="72" value="${R.tm}" style="width:70px"> °C</div>`;
        h += `</div></div><h4 class="ph">3 · Result</h4><div id="clOut"></div>`;
        $('#clBody', m).innerHTML = h;
        m.querySelectorAll('[data-v=vec]').forEach(s => s.onchange = () => { C.vecId = s.value; C.rl.e1 = C.rl.e2 = ''; draw(); });
        m.querySelectorAll('[data-r]').forEach(c => c.onchange = () => { const k = c.dataset.r; R[k] = k === 'tm' ? clamp(+c.value || 60, 45, 72) : c.value; draw(); });
        m.querySelectorAll('[data-i]').forEach(c => c.onchange = () => { const k = c.dataset.i; X[k] = c.type === 'checkbox' ? c.checked : c.value; if (k === 'src') { const d = state.docs.find(z => z.id === c.value); X.part = d && d._sel?.len ? 'sel' : 'all'; X.e1 = X.e2 = ''; } if (k === 'part') X.e1 = X.e2 = ''; if (k === 'paste') X.e1 = X.e2 = ''; draw(); });
        RES = cloRunRL(C); const o = $('#clOut', m);
        if (RES.err) { o.innerHTML = `<div class="card"><span class="chip warn">Not ready</span> ${esc(RES.err)}</div>`; return; }
        const job = RES.job; let out = issuesHtml(job);
        if (job.products.length) out += `<p class="small" style="margin:0 0 6px">${job.products.length} possible construct${job.products.length > 1 ? 's' : ''}. Click one to see it.</p>` + productTable(job, 'rl');
        out += digestTable(job) + primerTable(RES.primers);
        o.innerHTML = out;
        o.querySelectorAll('[data-prod]').forEach(tr => tr.onclick = () => { R.sel = +tr.dataset.prod; drawRL(); });
      };

      /* ---------- Golden Gate ---------- */
      const drawGG = () => {
        const G = C.gg, v = vecDoc(); let h = `<h4 class="ph">1 · Destination vector and enzyme</h4>` + vecBlock();
        h += `<div class="fsrc small" style="margin-top:4px">Enzyme <select data-g="enz">${GG_ENZYMES.map(n => `<option value="${n}" ${n === G.enz ? 'selected' : ''}>${n} (${ENZ_BY_NAME[n].site}, ${ENZ_BY_NAME[n].bot - ENZ_BY_NAME[n].top}-nt overhangs)</option>`).join('')}</select> primer extra 5′ bases <input data-g="clamp" value="${esc(G.clamp)}" style="width:90px" class="mono"> annealing Tm <input type="number" data-g="tm" min="45" max="72" value="${G.tm}" style="width:70px"> °C</div></div></div>`;
        h += `<h4 class="ph">2 · Parts, in order</h4>` + G.parts.map((x, i) => `<div class="frag" data-part="${i}"><span class="fn">${i + 1}</span><div><div class="fsrc">${srcRow(x, 'p')}</div><div class="fsrc small" style="margin-top:4px"><select data-p="mode" style="max-width:none"><option value="primers" ${x.mode === 'primers' ? 'selected' : ''}>Design PCR primers (adds ${esc(G.enz)} site and overhangs)</option><option value="ready" ${x.mode === 'ready' ? 'selected' : ''}>Already flanked by ${esc(G.enz)} sites (donor plasmid or PCR product)</option></select></div></div><div class="fsrc">${i > 0 ? `<button class="btn sm" data-up="${i}" title="Move up">↑</button>` : ''}<button class="btn sm" data-del="${i}" title="Remove this part">✕</button></div></div>`).join('');
        h += `<button class="btn sm" id="clAdd">+ Add a part</button><h4 class="ph">3 · Overhangs and result</h4><div id="clOut"></div>`;
        $('#clBody', m).innerHTML = h;
        m.querySelectorAll('[data-v=vec]').forEach(s => s.onchange = () => { C.vecId = s.value; draw(); });
        m.querySelectorAll('[data-g]').forEach(c => c.onchange = () => { const k = c.dataset.g; G[k] = k === 'tm' ? clamp(+c.value || 60, 45, 72) : c.value; if (k === 'enz') G.junc = []; draw(); });
        m.querySelectorAll('[data-part]').forEach(row => { const x = G.parts[+row.dataset.part]; row.querySelectorAll('[data-p]').forEach(c => c.onchange = () => { const k = c.dataset.p; x[k] = c.value; if (k === 'src') { const d = state.docs.find(z => z.id === c.value); x.part = d && d._sel?.len ? 'sel' : 'all'; } if (k === 'src' || k === 'part') x.mode = cloDefMode(x); draw(); }); });
        m.querySelectorAll('[data-del]').forEach(b => b.onclick = () => { G.parts.splice(+b.dataset.del, 1); G.junc = []; draw(); });
        m.querySelectorAll('[data-up]').forEach(b => b.onclick = () => { const i = +b.dataset.up; [G.parts[i - 1], G.parts[i]] = [G.parts[i], G.parts[i - 1]]; G.junc = []; draw(); });
        $('#clAdd', m).onclick = () => { const used = new Set(G.parts.map(x => x.src)), d = state.docs.find(z => z.id !== C.vecId && !used.has(z.id)); const np = d ? { src: d.id, part: d._sel?.len ? 'sel' : 'all', paste: '' } : { src: 'paste', paste: '' }; np.mode = cloDefMode(np); G.parts.push(np); G.junc = []; draw(); };
        RES = cloRunGG(C); const o = $('#clOut', m);
        if (RES.err) { o.innerHTML = `<div class="card"><span class="chip warn">Not ready</span> ${esc(RES.err)}</div>`; return; }
        const job = RES.job, k = G.parts.length;
        const jrows = RES.jn.map((j, i) => { const fixed = i === 0 || i === k || (RES.ends[i - 1] && RES.ends[i - 1].R) || (RES.ends[i] && RES.ends[i].L); return `<tr><td>${esc(j.name)}</td><td class="mono">${fixed ? `<b>${esc(j.oh)}</b>` : `<input data-j="${i}" value="${esc(G.junc[i] || '')}" placeholder="${esc(j.oh)}" maxlength="${RES.e.bot - RES.e.top}" style="width:70px" class="mono">`}</td><td class="small">${i === 0 || i === k ? 'set by the destination backbone' : RES.ends[i - 1] && RES.ends[i - 1].R || RES.ends[i] && RES.ends[i].L ? 'read from the ready-made part' : RES.auto[i] && !G.junc[i] ? 'suggested; type your own to change it' : 'your choice'}</td></tr>`; }).join('');
        const rules = RES.check.concat(RES.bad.map(m2 => ({ level: 'error', msg: m2 })));
        let out = `<table class="tbl"><tr><th>Junction</th><th>Overhang</th><th></th></tr>${jrows}</table>` +
          (rules.length ? rules.map(r => `<div class="card"><span class="chip ${r.level === 'error' ? 'bad' : 'warn'}">${r.level === 'error' ? 'Problem' : 'Check'}</span> ${esc(r.msg)}</div>`).join('') : `<p class="small"><span class="chip good">Overhangs pass the checks</span> all different, none palindromic, none one base away from another.</p>`) +
          `<p class="small">These are rules of thumb that avoid the obvious mix-ups. They are not a measured ligation-fidelity table, so for a large assembly check your overhang set against published fidelity data for ${esc(G.enz)} (T4 ligase).</p>` + issuesHtml(job);
        if (job.products.length) out += `<p class="small" style="margin:6px 0">${job.products.length} possible construct${job.products.length > 1 ? 's' : ''}.</p>` + productTable(job, 'gg');
        out += digestTable(job) + primerTable(RES.primers);
        o.innerHTML = out;
        o.querySelectorAll('[data-j]').forEach(c => c.onchange = () => { G.junc[+c.dataset.j] = cloClean(c.value); drawGG(); });
        o.querySelectorAll('[data-prod]').forEach(tr => tr.onclick = () => { G.sel = +tr.dataset.prod; drawGG(); });
      };
      const draw = () => { tabs(); C.tab === 'gg' ? drawGG() : drawRL(); };
      draw();
    } });
}
