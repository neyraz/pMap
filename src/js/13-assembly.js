/* ============================================================
   ASSEMBLY: Gibson / NEBuilder HiFi and In-Fusion cloning.
   The vector is opened (by PCR or with restriction enzymes) and one or more
   inserts are joined into it. Each fragment is amplified with primers whose 5′
   tails carry the overlap (homology) to the neighbouring fragment.
   ============================================================ */
const ASM_METHODS = {
  gibson: { name: 'Gibson / NEBuilder HiFi', ov: 20, note: 'Overlaps of 20–40 bp with a Tm of at least 48–50 °C. When both neighbouring fragments are made by PCR, each primer carries half of the overlap.' },
  infusion: { name: 'In-Fusion', ov: 15, note: 'The insert primers carry 15 bp that match the ends of the linearised vector. The vector primers have no tails.' }
};
function asmAnneal(s, strand, tm, minL = 16, maxL = 40) { // annealing part with a Tm close to the target (a G or C at the 3′ end is preferred)
  let best = null;
  for (let L = minL; L <= Math.min(maxL, s.length); L++) {
    const a = strand === 1 ? s.slice(0, L) : revcomp(s.slice(s.length - L)); if (/[^ACGT]/.test(a)) continue;
    const t = tmNN(a, state.settings.tm), last = a[a.length - 1]; const sc = Math.abs(t - tm) + (t < tm - 1 ? 2 : 0) + ('GC'.includes(last) ? 0 : 0.8) + (/(.)\1{4}/.test(a.slice(-6)) ? 1 : 0);
    if (!best || sc < best.sc) best = { seq: a, tm: t, sc, len: L };
    if (t > tm + 6) break;
  }
  return best || { seq: strand === 1 ? s.slice(0, Math.min(20, s.length)) : revcomp(s.slice(-Math.min(20, s.length))), tm: 0, len: Math.min(20, s.length), sc: 99 };
}
// The fragments in circular order: inserts 1..k, then the vector backbone. Returns the design (or an error message).
function asmDesign(A) {
  const vec = state.docs.find(d => d.id === A.vecId); if (!vec) return { err: 'The vector file is no longer open.' };
  if (!vec.circular) return { err: 'Assembly planning needs a circular vector. Use Edit → Switch circular / linear if this sequence is a plasmid.' };
  const n = vec.seq.length, open = A.open, M = ASM_METHODS[A.method], ov = clamp(+A.ov || M.ov, 10, 60);
  const ins = []; for (const [i, x] of A.inserts.entries()) { const r = asmInsertSeq(x); if (r.err) return { err: `Insert ${i + 1}: ${r.err}` }; if (r.seq.length < 20) return { err: `Insert ${i + 1} is shorter than 20 bp. Add short pieces as primer tails instead.` }; ins.push({ ...r, kind: 'insert', i }); }
  if (!ins.length) return { err: 'Add at least one insert.' };
  const keptLen = n - open.len; if (keptLen < 100) return { err: 'Almost the whole vector would be removed: check the opening.' };
  const vSeq = subseq(vec, open.start + open.len, keptLen);
  const frags = [...ins, { kind: 'vector', name: vec.name, seq: vSeq, doc: vec, pcr: A.vecMode === 'pcr' }];
  frags.forEach(f => { if (f.kind === 'insert') f.pcr = true; });
  const K = frags.length; const tails = frags.map(() => ({ f: '', r: '' })); const junctions = [];
  for (let j = 0; j < K; j++) { // junction between fragment j (left) and j+1 (right), circular
    const X = frags[j], Y = frags[(j + 1) % K]; let left = 0, right = 0; // bases of X added to Y's forward primer, bases of Y added to X's reverse primer
    if (A.method === 'infusion') { if (X.kind === 'vector' || !X.pcr) left = ov; else if (Y.kind === 'vector' || !Y.pcr) right = ov; else left = ov; }
    else if (X.pcr && Y.pcr) { left = Math.floor(ov / 2); right = ov - left; } else if (X.pcr) right = ov; else left = ov;
    const ovSeq = X.seq.slice(X.seq.length - Math.max(left, 0)) + Y.seq.slice(0, right); // the overlap region, top strand
    const full = X.seq.slice(X.seq.length - ov + right) + Y.seq.slice(0, right); // ov bases shared by both fragments after PCR
    tails[(j + 1) % K].f = X.seq.slice(X.seq.length - left); tails[j].r = right ? revcomp(Y.seq.slice(0, right)) : '';
    junctions.push({ left: X, right: Y, seq: full, len: full.length, tm: tmNN(full, state.settings.tm), gc: gcPct(full), shown: ovSeq });
  }
  const primers = []; const short = s => s.replace(/\s+/g, '_').replace(/[^\w.+-]/g, '').slice(0, 18) || 'frag';
  frags.forEach((f, j) => {
    f.label = f.kind === 'vector' ? 'vector' : short(f.name);
    if (!f.pcr) { f.product = f.seq.length; return; }
    const af = asmAnneal(f.seq, 1, A.tm), ar = asmAnneal(f.seq, -1, A.tm);
    const pf = { name: `${A.prefix}${f.label}_F`, tail: tails[j].f.toLowerCase(), ann: af.seq, tmA: af.tm, frag: j, strand: 1 };
    const pr = { name: `${A.prefix}${f.label}_R`, tail: tails[j].r.toLowerCase(), ann: ar.seq, tmA: ar.tm, frag: j, strand: -1 };
    for (const p of [pf, pr]) { p.seq = (p.tail + p.ann).toUpperCase(); const st = primerStats(p.seq, state.settings.tm); p.tmFull = st.tm; p.warn = []; if (p.seq.length > 60) p.warn.push(`${p.seq.length} nt: long (ultramer pricing)`); if (st.hairpin.dG < -3) p.warn.push(`hairpin ${st.hairpin.dG.toFixed(1)} kcal/mol`); if (Math.abs(p.tmA - A.tm) > 3) p.warn.push(`annealing Tm ${p.tmA.toFixed(1)} °C`); primers.push(p); }
    f.fwd = pf; f.rev = pr; f.product = tails[j].f.length + f.seq.length + tails[j].r.length / 1;
  });
  // overlap checks: Tm, and the overlap must not occur elsewhere in the assembled construct
  const prod = ins.map(x => x.seq).join('') + vSeq, pc = prod + prod.slice(0, 80), prc = revcomp(pc);
  junctions.forEach(J => { J.warn = []; if (J.tm < (A.method === 'infusion' ? 40 : 48)) J.warn.push(`overlap Tm ${J.tm.toFixed(1)} °C is low: use a longer overlap`); const count = (h, q) => { let c = 0, i = -1; while ((i = h.indexOf(q, i + 1)) >= 0 && c < 3) c++; return c; }; if (count(pc, J.seq) + count(prc, J.seq) > 1) J.warn.push('the overlap sequence occurs more than once'); if (J.gc < 30 || J.gc > 72) J.warn.push(`GC ${J.gc.toFixed(0)}%`); });
  const pf = primers.filter(p => p.strand === 1); primers.filter(p => p.strand === -1).forEach(r => pf.forEach(f => { if (f.frag !== r.frag) return; const h = bestDuplex(f.seq, r.seq); if (h.dG < -9) r.warn.push(`dimer with ${f.name} (${h.dG.toFixed(1)} kcal/mol)`); }));
  return { vec, frags, primers, junctions, prodLen: prod.length, ov, M };
}
function asmInsertSeq(x) {
  if (x.src === 'paste') { const s = cleanSeq(x.paste || ''); if (!s) return { err: 'paste a sequence, or choose an open file' }; return { seq: x.rc ? revcomp(s) : s, name: x.pname || 'insert', doc: null, range: null }; }
  const d = state.docs.find(z => z.id === x.src); if (!d) return { err: 'its file is no longer open' }; const n = d.seq.length;
  let r = null, name = d.name;
  if (x.part === 'all') r = { start: 0, len: n };
  else if (x.part === 'sel') { if (!d._sel || !d._sel.len) return { err: `select the insert in ${d.name} first, or choose a feature` }; r = { start: d._sel.start, len: d._sel.len }; name = d.name + '_' + (r.start + 1) + '-' + (mod(r.start + r.len - 1, n) + 1); }
  else if (x.part === 'range') { r = { start: mod(x.rstart, n), len: x.rlen }; name = x.pname || d.name; }   // explicit coordinates (used by the allelic-exchange designer)
  else { const f = d.features.find(z => z.id === x.part); if (!f) return { err: 'the chosen feature no longer exists' }; r = { start: f.start, len: f.len }; name = f.name; }
  const s = subseq(d, r.start, r.len); return { seq: x.rc ? revcomp(s) : s, name, doc: d, range: r, rc: !!x.rc };
}
// The assembled construct as a new file: the vector with the opening replaced by the inserts, annotations carried along, primers added
function asmProduct(A, D) {
  const vec = D.vec, P = deserializeDoc(serializeDoc(vec)); P.traces = []; P.view = {}; P.file = null; P.primers = [];
  let p = A.open.len ? applyDelete(P, A.open) : A.open.start;
  for (const f of D.frags) {
    if (f.kind !== 'insert') continue; let ann = null;
    if (f.doc && f.range) { ann = annotationsInRange(f.doc, f.range); if (f.rc) { const L = f.range.len; ann.features.forEach(x => { x.start = L - x.start - x.len; x.strand = -x.strand || 0; flipSegments(x); }); ann.colorRanges.forEach(c => c.start = L - c.start - c.len); } ann.features = ann.features.filter(x => x.type !== 'source'); }
    else ann = { features: [mkFeature({ name: f.name, type: 'misc_feature', start: 0, len: f.seq.length, strand: 1 })], colorRanges: [] };
    applyInsert(P, p, f.seq, ann); p += f.seq.length;
  }
  P.name = `${vec.name} + ${D.frags.filter(f => f.kind === 'insert').map(f => f.name).join(' + ')}`.slice(0, 120);
  P.notes = { description: `${D.M.name} assembly designed in pMap: ${D.frags.filter(f => f.kind === 'insert').map(f => f.name).join(', ')} into ${vec.name} (${fmt(A.open.len)} bp replaced after base ${fmt(A.open.start)}). Overlaps ${D.ov} bp.`, fields: {} };
  D.primers.forEach(x => P.primers.push(mkPrimer({ name: x.name, seq: x.seq, notes: `${D.M.name} primer: ${x.tail ? x.tail.length + '-nt overlap tail + ' : ''}${x.ann.length}-nt annealing part (Tm ${x.tmA.toFixed(1)} °C)` })));
  P.dirty = true; return P;
}
function assemblyDialog() {
  const vec0 = activeDoc(); if (!vec0) return toast('Open the vector first: the file you want to clone into.');
  const A = state.asm && state.docs.some(d => d.id === state.asm.vecId) ? state.asm : (state.asm = { vecId: vec0.id, method: 'gibson', ov: 20, tm: 60, vecMode: 'pcr', prefix: '', inserts: [] });
  if (A.vecId !== vec0.id) { A.vecId = vec0.id; A.open = null; }
  const vecDoc = () => state.docs.find(d => d.id === A.vecId);
  const setOpenFromSel = () => { const v = vecDoc(); const s = v._sel; A.open = s ? { start: s.start, len: s.len } : { start: 0, len: 0 }; };
  if (!A.open) setOpenFromSel();
  if (!A.inserts.length) { const other = state.docs.find(d => d.id !== A.vecId); A.inserts.push(other ? { src: other.id, part: other._sel?.len ? 'sel' : 'all', rc: false } : { src: 'paste', paste: '', rc: false }); }
  const docOpts = cur => state.docs.map(d => `<option value="${d.id}" ${d.id === cur ? 'selected' : ''}>${esc(d.name)}</option>`).join('') + `<option value="paste" ${cur === 'paste' ? 'selected' : ''}>Paste a sequence…</option>`;
  const partOpts = x => { const d = state.docs.find(z => z.id === x.src); if (!d) return ''; return `<option value="all" ${x.part === 'all' ? 'selected' : ''}>Whole sequence (${fmt(d.seq.length)} bp)</option><option value="sel" ${x.part === 'sel' ? 'selected' : ''}>Its current selection${d._sel?.len ? ` (${fmt(d._sel.len)} bp)` : ' (nothing selected)'}</option>${d.features.filter(f => f.type !== 'source').sort((a, b) => a.start - b.start).map(f => `<option value="${f.id}" ${x.part === f.id ? 'selected' : ''}>${esc(f.name)} · ${esc(f.type)} (${fmt(f.len)} bp)</option>`).join('')}`; };
  const uniq = () => { const v = vecDoc(); const s = findEnzymeSites(v); return ENZYMES.filter(e => s[e.name].length === 1).map(e => ({ nm: e.name, cut: s[e.name][0].cut })).sort((a, b) => a.cut - b.cut); };
  let D = null;
  const body = `<div class="grid3">
      <label class="field"><span>Method</span><select id="asM">${Object.entries(ASM_METHODS).map(([k, m]) => `<option value="${k}" ${A.method === k ? 'selected' : ''}>${m.name}</option>`).join('')}</select></label>
      <label class="field"><span>Overlap (bp)</span><input type="number" id="asOv" min="10" max="60" value="${A.ov}"></label>
      <label class="field"><span>Annealing Tm target (°C)</span><input type="number" id="asTm" min="45" max="72" value="${A.tm}"></label></div>
    <p class="small" id="asNote" style="margin-top:-2px"></p>
    <h4 class="ph">1 · Open the vector</h4>
    <div id="asVec"></div>
    <h4 class="ph">2 · Inserts, in order</h4>
    <div id="asIns"></div><button class="btn sm" id="asAdd">+ Add another insert</button>
    <h4 class="ph">3 · Result</h4><div id="asOut"></div>`;
  openModal({ title: 'Plan an assembly', wide: true, cls: 'asmmodal', body,
    buttons: [{ label: 'Close', value: null }, { label: 'Copy primer list', action: () => { if (!D || D.err) return false; copyText(D.primers.map(p => `${p.name}\t${p.seq}`).join('\n'), `Copied ${D.primers.length} primers (name and sequence, tab separated)`); return false; } }, { label: 'Add primers to the template files', action: () => { if (!D || D.err) return false; let k = 0; D.frags.forEach(f => { const d = f.kind === 'vector' ? D.vec : f.doc; if (!d || !f.pcr) return; pushUndo(d, 'Add assembly primers'); [f.fwd, f.rev].forEach(p => { if (!d.primers.some(x => x.seq === p.seq)) { d.primers.push(mkPrimer({ name: p.name, seq: p.seq, notes: `${D.M.name} primer` })); k++; } }); bump(d); d.dirty = true; }); renderAll(); toast(`Added ${k} primer(s) to the template files`); return false; } }, { label: 'Open the assembled construct', primary: true, action: () => { if (!D || D.err) return false; const P = asmProduct(A, D); setTimeout(() => { addDocs([P]); toast(`Opened ${P.name} (${fmt(P.seq.length)} bp) with ${P.primers.length} primers`); }, 0); } }],
    onOpen: m => {
      const draw = () => {
        const v = vecDoc(), n = v.seq.length, M = ASM_METHODS[A.method]; $('#asNote', m).textContent = M.note;
        const u = uniq();
        $('#asVec', m).innerHTML = `<div class="frag"><span class="fn">V</span><div><div><b>${esc(v.name)}</b> · ${fmt(n)} bp${v.circular ? '' : ' · <span class="chip warn">linear</span>'}</div>
          <div class="fsrc small" style="margin-top:4px">Replace bases <input type="number" id="asA" min="1" max="${n}" value="${A.open.start + 1}" style="width:84px"> to <input type="number" id="asB" min="0" max="${n}" value="${A.open.len ? mod(A.open.start + A.open.len - 1, n) + 1 : A.open.start}" style="width:84px"> <span>${A.open.len ? `(${fmt(A.open.len)} bp removed)` : '(nothing removed: inserts go after base ' + fmt(A.open.start) + ')'}</span> <button class="btn xs" id="asSel" title="Use the region selected in ${esc(v.name)}">Use selection</button></div>
          <div class="fsrc small" style="margin-top:4px">Or cut with <select id="asE1"><option value="">enzyme…</option>${u.map(e => `<option value="${e.nm}">${e.nm} (${fmt(e.cut)})</option>`).join('')}</select> and <select id="asE2"><option value="">(none)</option>${u.map(e => `<option value="${e.nm}">${e.nm} (${fmt(e.cut)})</option>`).join('')}</select></div>
          <div class="fsrc small" style="margin-top:4px">Vector made by <label><input type="radio" name="asVm" value="pcr" ${A.vecMode === 'pcr' ? 'checked' : ''}> PCR (primers below)</label> <label><input type="radio" name="asVm" value="cut" ${A.vecMode === 'cut' ? 'checked' : ''}> restriction digest (no vector primers; the inserts carry all of the overlap)</label></div></div><span></span></div>`;
        $('#asIns', m).innerHTML = A.inserts.map((x, i) => `<div class="frag" data-ins="${i}"><span class="fn">${i + 1}</span><div class="fsrc"><select data-k="src">${docOpts(x.src)}</select>${x.src === 'paste' ? `<input type="text" data-k="pname" value="${esc(x.pname || 'insert')}" style="width:110px" title="Name"><textarea data-k="paste" class="seqin" rows="2" style="flex:1 1 100%" placeholder="ACGT…">${esc(x.paste || '')}</textarea>` : `<select data-k="part">${partOpts(x)}</select>`}<label class="small"><input type="checkbox" data-k="rc" ${x.rc ? 'checked' : ''}> reverse complement</label></div><div class="row">${i ? `<button class="btn xs" data-up="${i}" title="Move up">↑</button>` : ''}<button class="btn xs" data-del="${i}" title="Remove this insert" ${A.inserts.length < 2 ? 'disabled' : ''}>×</button></div></div>`).join('');
        // events
        const setOpen = () => { const a = clamp(+$('#asA', m).value || 1, 1, n), b = clamp(+$('#asB', m).value || 0, 0, n); A.open = b >= a ? { start: a - 1, len: b - a + 1 } : b === a - 1 ? { start: a - 1, len: 0 } : { start: a - 1, len: n - a + 1 + b }; draw(); };
        $('#asA', m).onchange = $('#asB', m).onchange = setOpen;
        $('#asSel', m).onclick = () => { setOpenFromSel(); draw(); };
        const cut = () => { const e1 = $('#asE1', m).value, e2 = $('#asE2', m).value; if (!e1) return; const c1 = u.find(e => e.nm === e1).cut, c2 = e2 ? u.find(e => e.nm === e2).cut : c1; A.open = { start: c1, len: mod(c2 - c1, n) }; if (A.vecMode !== 'cut') A.vecMode = 'cut'; draw(); };
        $('#asE1', m).onchange = $('#asE2', m).onchange = cut;
        m.querySelectorAll('[name=asVm]').forEach(r => r.onchange = () => { A.vecMode = r.value; draw(); });
        m.querySelectorAll('[data-ins]').forEach(row => { const x = A.inserts[+row.dataset.ins]; row.querySelectorAll('[data-k]').forEach(c => c.onchange = c.oninput = e => { const k = c.dataset.k; if (k === 'rc') x.rc = c.checked; else x[k] = c.value; if (k === 'src') { const d = state.docs.find(z => z.id === x.src); x.part = d && d._sel?.len ? 'sel' : 'all'; draw(); } else if (e.type === 'change' || k !== 'paste') result(); }); });
        m.querySelectorAll('[data-del]').forEach(b => b.onclick = () => { A.inserts.splice(+b.dataset.del, 1); draw(); });
        m.querySelectorAll('[data-up]').forEach(b => b.onclick = () => { const i = +b.dataset.up; [A.inserts[i - 1], A.inserts[i]] = [A.inserts[i], A.inserts[i - 1]]; draw(); });
        result();
      };
      const result = () => {
        D = asmDesign(A); const o = $('#asOut', m);
        if (D.err) { o.innerHTML = `<div class="card"><span class="chip warn">Not ready</span> ${esc(D.err)}</div>`; return; }
        const cols = ['#8fb5de', '#9fcf9a', '#efcf95', '#e3a4a6', '#c4b5e3', '#94d0cb', '#efbfd8']; const tot = D.frags.reduce((t, f) => t + f.seq.length, 0); let x = 0; const W = 820;
        let bar = `<svg class="asmbar" viewBox="0 0 ${W} 62" preserveAspectRatio="none" aria-label="Fragments in the assembled construct">`;
        D.frags.forEach((f, i) => { const w = Math.max(30, f.seq.length / tot * (W - 10 * D.frags.length)); const c = f.kind === 'vector' ? '#c3cbd6' : cols[i % cols.length]; bar += `<rect x="${x}" y="18" width="${w}" height="22" rx="4" fill="${c}" stroke="rgba(0,0,0,.25)" stroke-width=".8"/><text x="${x + w / 2}" y="33" font-size="11" text-anchor="middle" fill="#1e2834" font-weight="600">${xmlEsc((f.kind === 'vector' ? 'V · ' : i + 1 + ' · ') + f.name).slice(0, Math.max(3, Math.floor(w / 7)))}</text><text x="${x + w / 2}" y="54" font-size="10" text-anchor="middle" fill="currentColor" opacity=".7">${fmt(f.seq.length)} bp</text>`; x += w; const J = D.junctions[i]; bar += `<rect x="${x - 4}" y="12" width="${8 + 10}" height="34" rx="3" fill="${J.warn.length ? '#e0a83c' : '#4f9472'}" opacity=".85"/><text x="${x + 5}" y="9" font-size="9" text-anchor="middle" fill="currentColor">${J.tm.toFixed(0)} °C</text>`; x += 10; });
        bar += '</svg>';
        const pt = p => `<td class="mono"><span class="tail">${esc(p.tail)}</span><span class="ann">${esc(p.ann)}</span></td>`;
        o.innerHTML = `${bar}<p class="small" style="margin:0 0 8px">Assembled construct: <b>${fmt(D.prodLen)} bp</b>, circular · ${D.frags.length} fragments · ${D.M.name}, ${D.ov}-bp overlaps (green blocks; amber means check the warning).</p>
          <table class="tbl ptbl"><tr><th>Primer</th><th>Sequence 5′→3′ <span class="small">(tail lowercase · annealing part uppercase)</span></th><th>nt</th><th title="Tm of the part that anneals to the template in the first PCR cycles">Tm anneal</th><th title="Tm of the whole primer, reached from the third cycle on">Tm full</th><th></th></tr>
          ${D.primers.map(p => `<tr><td><b>${esc(p.name)}</b></td>${pt(p)}<td>${p.seq.length}</td><td>${p.tmA.toFixed(1)} °C</td><td>${p.tmFull.toFixed(1)} °C</td><td>${p.warn.map(w => `<span class="chip warn">${esc(w)}</span>`).join(' ') || '<span class="chip good">ok</span>'}</td></tr>`).join('') || '<tr><td colspan="6" class="small">No primers: every fragment is made without PCR.</td></tr>'}</table>
          <h4 class="ph">Fragments</h4><table class="tbl"><tr><th>#</th><th>Fragment</th><th>Template</th><th>Made by</th><th>Size</th></tr>${D.frags.map((f, i) => `<tr><td>${f.kind === 'vector' ? 'V' : i + 1}</td><td>${esc(f.name)}${f.rc ? ' (reverse complement)' : ''}</td><td>${f.kind === 'vector' ? esc(D.vec.name) : f.doc ? esc(f.doc.name) : 'pasted sequence'}</td><td>${f.pcr ? `PCR with ${esc(f.fwd.name)} + ${esc(f.rev.name)}` : 'restriction digest'}</td><td>${fmt(Math.round(f.product))} bp</td></tr>`).join('')}</table>
          <h4 class="ph">Overlaps</h4><table class="tbl ptbl"><tr><th>Junction</th><th>Overlap sequence</th><th>bp</th><th>Tm</th><th>GC</th><th></th></tr>${D.junctions.map((J, i) => `<tr><td>${J.left.kind === 'vector' ? 'V' : D.frags.indexOf(J.left) + 1} → ${J.right.kind === 'vector' ? 'V' : D.frags.indexOf(J.right) + 1}</td><td class="mono">${esc(J.seq)}</td><td>${J.len}</td><td>${J.tm.toFixed(1)} °C</td><td>${J.gc.toFixed(0)}%</td><td>${J.warn.map(w => `<span class="chip warn">${esc(w)}</span>`).join(' ') || '<span class="chip good">ok</span>'}</td></tr>`).join('')}</table>
          <p class="small">Tm uses the primer settings of the Primers tab (SantaLucia nearest-neighbour, ${state.settings.tm.na} mM Na⁺${state.settings.tm.mg ? `, ${state.settings.tm.mg} mM Mg²⁺` : ''}). Check the assembled construct before ordering: open it, and its primers bind on the map.</p>`;
      };
      $('#asM', m).onchange = e => { A.method = e.target.value; A.ov = ASM_METHODS[A.method].ov; $('#asOv', m).value = A.ov; draw(); };
      $('#asOv', m).onchange = e => { A.ov = clamp(+e.target.value || 20, 10, 60); result(); };
      $('#asTm', m).onchange = e => { A.tm = clamp(+e.target.value || 60, 45, 72); result(); };
      $('#asAdd', m).onclick = () => { const used = new Set(A.inserts.map(x => x.src)); const d = state.docs.find(z => z.id !== A.vecId && !used.has(z.id)); A.inserts.push(d ? { src: d.id, part: d._sel?.len ? 'sel' : 'all', rc: false } : { src: 'paste', paste: '', rc: false }); draw(); };
      draw();
    } });
}
