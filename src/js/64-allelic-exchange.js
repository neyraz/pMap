/* ============================================================
   ALLELIC EXCHANGE: design of a deletion or replacement construct for a suicide vector (such as pK18mobsacB)
   Given a gene (or any region) of a genome file, this designs
     - two homology arms that flank the part to be removed,
     - the assembly of the arms (and an optional insert) into the opened suicide vector, with overlap primers
       (the Gibson / In-Fusion engine of the Assembly dialog does the primer work),
     - two screening primers that lie OUTSIDE the arms, so that they cannot amplify from the plasmid,
     - the expected PCR sizes for the wild type and for the mutant, and a mutant locus file.
   aeDesign() needs no screen; the tests call it directly. allelicDialog() only draws its answer.
   ============================================================ */
const AE_TYPES = new Set(['CDS', 'tRNA', 'rRNA', 'ncRNA', 'misc_RNA', 'tmRNA', 'gene']);
const aeFmt = n => fmt(n);
const aeEnd = r => r.start + r.len;

// features offered as targets: genes and RNAs (a gene feature that repeats a CDS is left out); q filters by name, locus tag, product…
function aeFeatureList(g, q = '', limit = 300) {
  q = String(q || '').trim().toLowerCase();
  const cds = new Set(g.features.filter(f => f.type === 'CDS').map(f => f.start + ':' + f.len)), out = [];
  for (const f of g.features) {
    if (!AE_TYPES.has(f.type) || (f.type === 'gene' && cds.has(f.start + ':' + f.len))) continue;
    if (q && !(f.name + ' ' + Object.values(f.quals || {}).join(' ')).toLowerCase().includes(q)) continue;
    out.push(f); if (out.length >= limit) break;
  }
  return out.sort((a, b) => a.start - b.start);
}
// the part to be removed: a feature, the selection in the genome file, or typed coordinates (1-based, both ends included)
function aeRegion(g, P) {
  const n = g.seq.length, T = P.target || {};
  if (T.kind === 'feat') { const f = g.features.find(z => z.id === T.id); if (!f) return { err: 'Choose the gene to delete.' }; return { start: f.start, len: f.len, strand: f.strand || 1, name: f.name || f.type, type: f.type, feat: f }; }
  if (T.kind === 'sel') { const s = g._sel; if (!s || !s.len) return { err: `Select the region in ${g.name} first (drag on the map or the sequence), or choose a gene.` }; return { start: s.start, len: s.len, strand: 1, name: `${s.start + 1}-${mod(s.start + s.len - 1, n) + 1}`, type: 'region' }; }
  const a = Math.round(+T.a), b = Math.round(+T.b);
  if (!(a >= 1 && b >= a && b <= n)) return { err: `Type the first and last base of the region (1 to ${aeFmt(n)}).` };
  return { start: a - 1, len: b - a + 1, strand: 1, name: `${a}-${b}`, type: 'region' };
}
// a stretch of the genome as {start, len}, or null if it does not fit (a linear sequence has ends)
function aeSpan(g, start, len) {
  const n = g.seq.length; if (len <= 0) return null;
  if (g.circular) return len >= n ? null : { start: mod(start, n), len };
  return start < 0 || start + len > n ? null : { start, len };
}
const aeDist = (g, a, b) => g.circular ? mod(b - a, g.seq.length) : b - a;          // from position a to position b, going rightwards
// does the stretch [s, s+len) of the genome touch the stretch r?
function aeTouch(g, s, len, r) {
  const n = g.seq.length, sh = g.circular ? [0, -n, n] : [0];
  return sh.some(k => s + k < aeEnd(r) && s + k + len > r.start);
}
const aeOcc = (g, q) => findExact(g, q, 50).length;

/* One screening primer. dir +1: forward, lying wholly left of the left arm; dir -1: reverse, wholly right of the right arm.
   `gap` is the distance between its 3′ end and the arm. The window slides away from the arm one base at a time; candidates are scored on Tm,
   GC clamp, GC content, runs and hairpins, and one that matches the donor plasmid (whole primer, or its 3′ end) is never taken. */
function aeCheckPrimer(g, dir, edge, gap, tm, plasmidSeq) {
  const n = g.seq.length, w = 40, cands = [], pl = plasmidSeq ? { seq: plasmidSeq, circular: true } : null;
  for (let k = 0; k < 400; k++) {
    const st = dir > 0 ? edge - gap - w - k : edge + gap + k;               // a forward primer ends at or before edge − gap; a reverse primer starts at or after edge + gap
    if (!g.circular && (st < 0 || st + w > n)) continue;
    const a = asmAnneal(subseq(g, st, w), dir, tm), p0 = dir > 0 ? st : st + w - a.seq.length;     // p0: left end of the binding site on the top strand
    const gc = gcPct(a.seq), score = Math.abs(a.tm - tm) + (/[GC]$/.test(a.seq) ? 0 : 0.8) + (gc < 40 || gc > 60 ? 1 : 0) + (/(.)\1{4}/.test(a.seq) ? 1.5 : 0) + k * 0.02;
    cands.push({ seq: a.seq, tm: a.tm, gc, start: g.circular ? mod(p0, n) : p0, len: a.seq.length, strand: dir, score });
  }
  cands.sort((x, y) => x.score - y.score);
  const good = [];
  for (const c of cands) {                                                   // best first; the costlier checks run only until a handful of candidates pass
    if (pl && (findExact(pl, c.seq, 1).length || findExact(pl, c.seq.slice(-12), 1).length)) continue;
    c.hairpin = primerStats(c.seq, state.settings.tm).hairpin.dG; if (c.hairpin < -3) c.score += 2;
    c.end = g.circular ? mod(c.start + c.len, n) : c.start + c.len; good.push(c);
    if (good.length >= 8) break;
  }
  return good.sort((x, y) => x.score - y.score)[0] || null;
}

/* ---- the design ----
   P: { genomeId, vecId, target: {kind:'feat'|'sel'|'range', id, a, b}, mode: 'delete'|'replace', keep5, keep3, armUp, armDn,
        payload: {src, part, paste, rc}, e1, e2, method, ov, tm, prefix, gap, tmChk } */
function aeDesign(P) {
  const g = state.docs.find(d => d.id === P.genomeId), vec = state.docs.find(d => d.id === P.vecId);
  if (!g) return { err: 'Open the genome (or the sequence that holds the gene) first.' };
  if (!vec) return { err: 'Open the suicide vector first (for example pK18mobsacB).' };
  if (vec.id === g.id) return { err: 'The genome and the vector are the same file: choose two different files.' };
  const n = g.seq.length, reg = aeRegion(g, P); if (reg.err) return reg;
  const strand = reg.strand < 0 ? -1 : 1, k5 = Math.max(0, Math.round(+P.keep5 || 0)), k3 = Math.max(0, Math.round(+P.keep3 || 0));
  const keepL = strand > 0 ? k5 : k3, keepR = strand > 0 ? k3 : k5;       // bases kept at the left and right end of the region (the 5′ end of a minus-strand gene is on the right)
  const del = { start: reg.start + keepL, len: reg.len - keepL - keepR };
  if (del.len < 1) return { err: `Keeping ${k5} + ${k3} bases leaves nothing to delete from a ${aeFmt(reg.len)}-bp region.` };
  const armUp = Math.round(+P.armUp), armDn = Math.round(+P.armDn);
  if (!(armUp >= 100 && armDn >= 100)) return { err: 'Homology arms must be at least 100 bp.' };
  const armLeft = strand > 0 ? armUp : armDn, armRight = strand > 0 ? armDn : armUp;
  const L = aeSpan(g, del.start - armLeft, armLeft), Rr = aeSpan(g, del.start + del.len, armRight);
  if (!L) return { err: g.circular ? 'The arms and the deleted region would cover the whole sequence.' : `Only ${aeFmt(Math.max(0, del.start))} bp lie before the deleted region: the ${strand > 0 ? 'upstream' : 'downstream'} arm does not fit. Make it shorter.` };
  if (!Rr) return { err: g.circular ? 'The arms and the deleted region would cover the whole sequence.' : `Only ${aeFmt(Math.max(0, n - del.start - del.len))} bp lie after the deleted region: the ${strand > 0 ? 'downstream' : 'upstream'} arm does not fit. Make it shorter.` };
  const gene = cloName(reg.name), nameL = `${gene}_${strand > 0 ? 'UP' : 'DN'}`, nameR = `${gene}_${strand > 0 ? 'DN' : 'UP'}`;
  // optional insert between the arms
  let payload = null;
  if (P.mode === 'replace') { payload = asmInsertSeq(P.payload || {}); if (payload.err) return { err: `Insert: ${payload.err}` }; if (payload.seq.length < 20) return { err: 'The insert is shorter than 20 bp.' }; }
  // the vector is opened at one or two unique sites
  const sites = findEnzymeSites(vec), nv = vec.seq.length;
  if (!vec.circular) return { err: `${vec.name} is not circular. Use Edit → Switch circular / linear if it is a plasmid.` };
  if (!P.e1) return { err: 'Choose the enzyme (or two enzymes) that open the vector, a unique cutter in its multiple cloning site.' };
  const cut = nm => { const s = sites[nm] || []; return s.length === 1 ? s[0].cut : -1; };
  let c1 = cut(P.e1), c2 = P.e2 ? cut(P.e2) : c1;
  if (c1 < 0 || c2 < 0) return { err: `${c1 < 0 ? P.e1 : P.e2} does not cut ${vec.name} exactly once.` };
  if (mod(c2 - c1, nv) > nv / 2) [c1, c2] = [c2, c1];
  const open = { start: c1, len: mod(c2 - c1, nv) };
  const A = { vecId: vec.id, method: P.method || 'gibson', ov: P.ov || ASM_METHODS[P.method || 'gibson'].ov, tm: P.tm || 60, vecMode: 'cut', prefix: P.prefix || '', open,
    inserts: [{ src: g.id, part: 'range', rstart: L.start, rlen: L.len, pname: nameL, rc: false }, ...(payload ? [{ ...P.payload, pname: 'insert' }] : []), { src: g.id, part: 'range', rstart: Rr.start, rlen: Rr.len, pname: nameR, rc: false }] };
  const D = asmDesign(A); if (D.err) return { err: D.err };
  const plasmid = asmProduct(A, D);
  // screening primers, outside the arms
  const gap = Math.max(20, Math.round(+P.gap || 100)), tmChk = +P.tmChk || 60;
  const F = aeCheckPrimer(g, 1, L.start, gap, tmChk, plasmid.seq), Rv = aeCheckPrimer(g, -1, aeEnd(Rr), gap, tmChk, plasmid.seq);
  const checks = [], push = (level, msg) => checks.push({ level, msg });
  // ---- checks ----
  const seqL = subseq(g, L.start, L.len), seqR = subseq(g, Rr.start, Rr.len);
  [[nameL, seqL, L], [nameR, seqR, Rr]].forEach(([nm, s, r]) => {
    const gc = gcPct(s);
    if (r.len < 300) push('warn', `${nm} is ${aeFmt(r.len)} bp. Recombination falls off with short homology; many protocols use several hundred bp or more.`);
    if (gc < 30 || gc > 75) push('warn', `${nm} has ${gc.toFixed(0)}% GC, which makes the PCR harder.`);
    const rep = [s.slice(0, 30), s.slice(-30)].filter(q => aeOcc(g, q) > 1).length;
    if (rep) push('bad', `${nm}: the ${rep > 1 ? 'ends of the arm occur' : 'end of the arm occurs'} more than once in the genome, so the plasmid could recombine at another place.`);
  });
  // what the deletion takes with it
  const removed = [], removedGenes = [], cutThrough = [], cdsAt = new Set(g.features.filter(f => f.type === 'CDS').map(f => f.start + ':' + f.len));
  for (const f of g.features) {
    if (f.type === 'source' || (reg.feat && (f.id === reg.feat.id || (f.start === reg.feat.start && f.len === reg.feat.len))) || (f.type === 'gene' && cdsAt.has(f.start + ':' + f.len))) continue;
    const d = mod(f.start - del.start, n), inside = d + f.len <= del.len;
    if (inside) { (AE_TYPES.has(f.type) ? removedGenes : removed).push(f.name || f.type); }
    else if (d < del.len || mod(del.start - f.start, n) < f.len) cutThrough.push(f.name || f.type);
  }
  const tally = L => { const m = new Map(); L.forEach(x => m.set(x, (m.get(x) || 0) + 1)); return [...m].map(([k, v]) => v > 1 ? `${k} ×${v}` : k); };
  if (removedGenes.length) { const t = tally(removedGenes); push('warn', `Other genes or RNAs inside the removed region go with it: ${t.slice(0, 8).join(', ')}${t.length > 8 ? '…' : ''}.`); }
  if (removed.length) { const t = tally(removed); push('info', `Annotations inside the removed region that go with it: ${t.slice(0, 8).join(', ')}${t.length > 8 ? '…' : ''}.`); }
  if (cutThrough.length) { const t = tally(cutThrough); push('warn', `The ${t.length > 1 ? 'ends of these features are' : 'end of this feature is'} cut by the deletion boundary: ${t.slice(0, 8).join(', ')}${t.length > 8 ? '…' : ''}.`); }
  const net = (payload ? payload.seq.length : 0) - del.len;
  if (reg.type === 'CDS') push(net % 3 === 0 ? 'ok' : 'warn', net % 3 === 0 ? `The change is ${net >= 0 ? '+' : '−'}${aeFmt(Math.abs(net))} bp, a multiple of 3: the rest of the gene stays in frame.` : `The change is ${net >= 0 ? '+' : '−'}${aeFmt(Math.abs(net))} bp, not a multiple of 3: the remaining codons are shifted out of frame.`);
  const markers = vec.features.map(f => f.name).join(' ');
  if (!/sacB/i.test(markers)) push('warn', `${vec.name} has no feature named sacB. Sucrose counter-selection of the second crossover needs it (or another counter-selectable marker).`);
  let chk = null;
  if (!F || !Rv) push('bad', `No screening primer fits outside the ${!F ? 'left' : 'right'} arm${g.circular ? '' : ': the sequence ends too soon'}. Shorten the arm or the distance.`);
  else {
    const arms = { start: L.start, len: aeDist(g, L.start, aeEnd(Rr)) };           // the whole stretch from the start of the left arm to the end of the right arm
    const occF = aeOcc(g, F.seq), occR = aeOcc(g, Rv.seq), inF = aeTouch(g, F.start, F.len, arms), inR = aeTouch(g, Rv.start, Rv.len, arms);
    const onPlasmid = [F, Rv].filter(p => findExact({ seq: plasmid.seq, circular: true }, p.seq, 5).length).length;
    const wt = aeDist(g, F.start, Rv.end), mut = wt - del.len + (payload ? payload.seq.length : 0);
    chk = { F, R: Rv, wt, mut, occF, occR, outside: !inF && !inR, onPlasmid };
    push(!inF && !inR ? 'ok' : 'bad', !inF && !inR ? `Both screening primers lie outside the arms (${aeFmt(gap)} bp or more from them), so neither can bind the plasmid copy of the arms.` : 'A screening primer overlaps an arm: it would also amplify from the plasmid.');
    if (occF !== 1 || occR !== 1) push('bad', `The screening primers match the genome ${occF === 1 ? '' : 'forward: ' + occF + '×'} ${occR === 1 ? '' : 'reverse: ' + occR + '×'}, not once.`.replace(/\s+/g, ' '));
    else push('ok', 'Each screening primer matches the genome exactly once.');
    if (onPlasmid) push('bad', `${onPlasmid} screening primer(s) also match the donor plasmid.`); else push('ok', 'Neither screening primer matches the donor plasmid.');
    if (Math.abs(F.tm - Rv.tm) > 3) push('warn', `The screening primers differ by ${Math.abs(F.tm - Rv.tm).toFixed(1)} °C in Tm.`);
    if (Math.abs(wt - mut) < 150) push('warn', `The wild-type (${aeFmt(wt)} bp) and mutant (${aeFmt(mut)} bp) products differ by less than 150 bp: the bands may be hard to tell apart on a gel. Move the primers farther out.`);
  }
  D.primers.forEach(p => p.warn.forEach(w => push('warn', `${p.name}: ${w}`)));
  D.junctions.forEach(J => J.warn.forEach(w => push('warn', `Overlap ${J.left.kind === 'vector' ? 'vector' : J.left.label} → ${J.right.kind === 'vector' ? 'vector' : J.right.label}: ${w}`)));
  return { g, vec, reg, del, armL: L, armR: Rr, nameL, nameR, strand, payload, open, removedGenes, enz: [P.e1, P.e2].filter(Boolean), A, D, plasmid, chk, checks, removed, cutThrough, gene, net };
}

/* ---- the files ---- */
function aePlasmidDoc(R) {
  const P = asmProduct(R.A, R.D);                                      // a fresh copy each time, so opening it twice does not stack features
  const arms = [[R.nameL, R.armL], [R.nameR, R.armR]], hay = P.seq + P.seq;
  arms.forEach(([nm, r]) => {
    const s = subseq(R.g, r.start, r.len), i = hay.indexOf(s); if (i < 0) return;
    P.features.push(mkFeature({ name: `${nm} arm`, type: 'misc_feature', start: i % P.seq.length, len: r.len, strand: 1, notes: `homology arm: ${R.g.name} ${aeFmt(r.start + 1)}..${aeFmt(mod(aeEnd(r) - 1, R.g.seq.length) + 1)}` }));
  });
  if (R.payload) { const i = hay.indexOf(R.payload.seq); if (i >= 0) P.features.push(mkFeature({ name: R.payload.name || 'insert', type: 'misc_feature', start: i % P.seq.length, len: R.payload.seq.length, strand: 1, notes: 'inserted between the arms' })); }
  P.name = `${R.vec.name}_${R.payload ? R.gene + '::' + cloName(R.payload.name) : 'Δ' + R.gene}`.slice(0, 120);
  P.notes = { description: `Allelic-exchange construct designed in pMap: ${R.payload ? `${R.gene} (${aeFmt(R.del.len)} bp) replaced by ${aeFmt(R.payload.seq.length)} bp` : `${aeFmt(R.del.len)} bp of ${R.gene} deleted`}. Arms ${aeFmt(R.armL.len)} and ${aeFmt(R.armR.len)} bp from ${R.g.name}, assembled into ${R.vec.name} opened with ${R.enz.join(' + ')} (${R.D.M.name}).`, fields: {} };
  P.dirty = true; return P;
}
// the locus as it looks after the exchange: the stretch between the screening primers, with the region removed (and the insert put in)
function aeMutantDoc(R) {
  const g = R.g, n = g.seq.length, c = R.chk; if (!c) return null;
  const span = aeDist(g, c.F.start, c.R.end), ann = annotationsInRange(g, { start: c.F.start, len: span });
  const loc = newDoc({ name: `${R.gene} ${R.payload ? 'replacement' : 'deletion'} locus`, seq: subseq(g, c.F.start, span), circular: false });
  loc.features = ann.features.filter(f => f.type !== 'source').map(f => mkFeature({ ...f, id: uid() }));
  const rel = { start: aeDist(g, c.F.start, R.del.start), len: R.del.len };
  applyDelete(loc, rel);
  if (R.payload) { applyInsert(loc, rel.start, R.payload.seq, null); loc.features.push(mkFeature({ name: R.payload.name || 'insert', type: 'misc_feature', start: rel.start, len: R.payload.seq.length, strand: 1 })); }
  loc.primers = [mkPrimer({ name: `${R.gene}_chkF`, seq: c.F.seq, notes: 'screening primer, outside the arms' }), mkPrimer({ name: `${R.gene}_chkR`, seq: c.R.seq, notes: 'screening primer, outside the arms' })];
  loc.notes = { description: `Mutant locus after allelic exchange (${R.gene}). Screening PCR: wild type ${aeFmt(c.wt)} bp, mutant ${aeFmt(c.mut)} bp.`, fields: {} };
  loc.dirty = true; return loc;
}

/* ---- the dialog ---- */
function allelicDialog() {
  if (!state.docs.length) return toast('Open the genome and the suicide vector first.');
  let E = state.ae;
  if (!E || !state.docs.some(d => d.id === E.genomeId)) {
    const isVec = d => /pK18|sacB|suicide|mobsac|pEX|pJQ|pNPTS/i.test(d.name);                 // a name that looks like a suicide vector is the vector, the largest of the others is the genome
    const rest = state.docs.filter(d => !isVec(d)), big = (rest.length ? rest : state.docs).slice().sort((a, b) => b.seq.length - a.seq.length)[0];
    const vec = state.docs.find(d => d.id !== big.id && isVec(d)) || state.docs.filter(d => d.id !== big.id && d.circular).sort((a, b) => a.seq.length - b.seq.length)[0] || state.docs.find(d => d.id !== big.id);
    E = state.ae = { genomeId: big.id, vecId: vec ? vec.id : '', q: '', target: { kind: big._sel && big._sel.len ? 'sel' : 'feat', id: '', a: '', b: '' }, mode: 'delete', keep5: 0, keep3: 0, armUp: 800, armDn: 800,
      payload: { src: 'paste', part: 'all', paste: '', rc: false }, e1: '', e2: '', method: 'gibson', ov: 20, tm: 60, prefix: '', gap: 100, tmChk: 60 };
  }
  if (!state.docs.some(d => d.id === E.vecId)) E.vecId = (state.docs.find(d => d.id !== E.genomeId) || {}).id || '';
  const gdoc = () => state.docs.find(d => d.id === E.genomeId), vdoc = () => state.docs.find(d => d.id === E.vecId);
  const docSel = (key, cur) => `<select data-a="${key}">${state.docs.map(d => `<option value="${d.id}" ${d.id === cur ? 'selected' : ''}>${esc(d.name)} · ${aeFmt(d.seq.length)} bp</option>`).join('')}</select>`;
  let R = null;
  const body = `<div class="seg" id="aeTabs"><button data-tab="rl">Restriction–ligation</button><button data-tab="gg">Golden Gate</button><button data-tab="ae" class="on">Allelic exchange</button></div><div id="aeBody" style="margin-top:10px"></div>`;
  openModal({ title: 'Allelic exchange: deletion or replacement construct', wide: true, cls: 'asmmodal', body,
    buttons: [{ label: 'Close', value: null },
      { label: 'Copy primer list', action: () => { if (!R || R.err) { toast('Nothing to copy yet.'); return false; } const L = [...R.D.primers.map(p => `${p.name}\t${p.seq}`)]; if (R.chk) L.push(`${R.gene}_chkF\t${R.chk.F.seq}`, `${R.gene}_chkR\t${R.chk.R.seq}`); copyText(L.join('\n'), `Copied ${L.length} primers (name and sequence, tab separated)`); return false; } },
      { label: 'Open the mutant locus', action: () => { if (!R || R.err || !R.chk) { toast('No locus to open yet.'); return false; } const loc = aeMutantDoc(R); setTimeout(() => { addDocs([loc]); toast(`Opened ${loc.name} (${aeFmt(loc.seq.length)} bp)`); }, 0); } },
      { label: 'Open the suicide plasmid', primary: true, action: () => { if (!R || R.err) { toast('No construct to open yet.'); return false; } const P = aePlasmidDoc(R); setTimeout(() => { addDocs([P]); toast(`Opened ${P.name} (${aeFmt(P.seq.length)} bp) with ${P.primers.length} primers`); }, 0); } }],
    onOpen: m => {
      m.querySelectorAll('#aeTabs button').forEach(b => b.onclick = () => { if (b.dataset.tab === 'ae') return; closeModal(null); setTimeout(() => cloningDialog(b.dataset.tab), 0); });
      const draw = () => {
        const g = gdoc(), v = vdoc(); if (!g) return;
        const T = E.target, feats = aeFeatureList(g, E.q), s = g._sel, sites = v ? findEnzymeSites(v) : {};
        const uniq = ENZYMES.filter(e => (sites[e.name] || []).length === 1 && !isTypeIIS(e)).map(e => ({ nm: e.name, cut: sites[e.name][0].cut })).sort((a, b) => a.cut - b.cut);
        if (!E.e1 && uniq.length) { const has = n => uniq.some(u => u.nm === n); if (has('EcoRI') && has('HindIII')) { E.e1 = 'EcoRI'; E.e2 = 'HindIII'; } else { E.e1 = uniq[0].nm; E.e2 = ''; } }
        if (T.kind === 'feat' && !feats.some(f => f.id === T.id)) T.id = feats.length === 1 ? feats[0].id : '';      // a lone match is taken; otherwise the person chooses
        const enzOpt = (cur, first) => `<option value="">${first}</option>` + uniq.map(u => `<option value="${u.nm}" ${u.nm === cur ? 'selected' : ''}>${u.nm} (${aeFmt(u.cut)})</option>`).join('');
        const num = (k, w = 76, min = 0, max = 100000) => `<input type="number" data-a="${k}" min="${min}" max="${max}" value="${E[k]}" style="width:${w}px">`;
        const pay = E.payload, pd = state.docs.find(d => d.id === pay.src);
        let h = `<h4 class="ph">1 · Genome and the part to remove</h4><div class="frag"><span class="fn">G</span><div><div class="fsrc"><b>Genome</b> ${docSel('genomeId', E.genomeId)}${g.circular ? '' : ' <span class="chip warn">linear</span>'}</div>
          <div class="fsrc small" style="margin-top:4px">Part to remove <select data-t="kind"><option value="feat" ${T.kind === 'feat' ? 'selected' : ''}>a gene or feature</option><option value="sel" ${T.kind === 'sel' ? 'selected' : ''} ${s && s.len ? '' : 'disabled'}>the selection in the genome${s && s.len ? ` (${aeFmt(s.len)} bp)` : ' (select first)'}</option><option value="range" ${T.kind === 'range' ? 'selected' : ''}>typed coordinates</option></select>
          ${T.kind === 'feat' ? `<input data-a="q" placeholder="filter by name or locus tag" value="${esc(E.q)}" style="width:190px"><select data-t="id" style="max-width:330px"><option value="">${feats.length ? `choose a gene… (${feats.length}${feats.length >= 300 ? '+' : ''} listed)` : 'no match'}</option>${feats.length ? feats.map(f => `<option value="${f.id}" ${f.id === T.id ? 'selected' : ''}>${esc(f.name || f.type)} · ${esc(f.type)} · ${aeFmt(f.start + 1)}..${aeFmt(f.start + f.len)}${f.strand < 0 ? ' (−)' : ''}</option>`).join('') : ''}</select>` : T.kind === 'range' ? `from <input type="number" data-t="a" min="1" value="${esc(T.a)}" style="width:100px"> to <input type="number" data-t="b" min="1" value="${esc(T.b)}" style="width:100px">` : ''}</div>
          <div class="fsrc small" style="margin-top:4px">Change <select data-a="mode"><option value="delete" ${E.mode === 'delete' ? 'selected' : ''}>delete it</option><option value="replace" ${E.mode === 'replace' ? 'selected' : ''}>replace it with a sequence</option></select>
          keep the first ${num('keep5', 60)} bp and the last ${num('keep3', 60)} bp of the gene <button class="btn sm" data-a="inframe" title="Leave three codons at each end, a common way to keep a deletion in frame">3 codons each end</button></div>
          ${E.mode === 'replace' ? `<div class="fsrc small" style="margin-top:4px">Insert <select data-p="src">${state.docs.filter(d => d.id !== E.genomeId && d.id !== E.vecId).map(d => `<option value="${d.id}" ${d.id === pay.src ? 'selected' : ''}>${esc(d.name)}</option>`).join('')}<option value="paste" ${pay.src === 'paste' ? 'selected' : ''}>Paste a sequence…</option></select>${pay.src === 'paste' ? `<input data-p="paste" placeholder="Paste DNA here" value="${esc(pay.paste || '')}" style="min-width:260px">` : (pd ? `<select data-p="part"><option value="all" ${pay.part !== 'sel' ? 'selected' : ''}>Whole sequence (${aeFmt(pd.seq.length)} bp)</option><option value="sel" ${pay.part === 'sel' ? 'selected' : ''} ${pd._sel && pd._sel.len ? '' : 'disabled'}>Selection${pd._sel && pd._sel.len ? ` (${aeFmt(pd._sel.len)} bp)` : ''}</option></select>` : '')}</div>` : ''}
          <div class="fsrc small" style="margin-top:4px">Upstream arm ${num('armUp')} bp · downstream arm ${num('armDn')} bp · screening primers ${num('gap', 60, 20, 2000)} bp beyond the arms</div></div></div>
          <h4 class="ph">2 · Suicide vector</h4><div class="frag"><span class="fn">V</span><div><div class="fsrc"><b>Vector</b> ${docSel('vecId', E.vecId)}</div>
          <div class="fsrc small" style="margin-top:4px">Open it with <select data-a="e1">${enzOpt(E.e1, 'enzyme…')}</select> and <select data-a="e2">${enzOpt(E.e2, 'second enzyme (optional)')}</select> <select data-a="method">${Object.entries(ASM_METHODS).map(([k, M]) => `<option value="${k}" ${E.method === k ? 'selected' : ''}>${M.name}</option>`).join('')}</select> overlap ${num('ov', 56, 10, 60)} bp · Tm ${num('tm', 56, 45, 72)} °C</div></div></div>
          <h4 class="ph">3 · Result</h4><div id="aeOut"></div>`;
        $('#aeBody', m).innerHTML = h;
        // events
        const inf = m.querySelector('#aeBody button[data-a=inframe]'); if (inf) inf.onclick = () => { E.keep5 = E.keep3 = 9; draw(); };
        m.querySelectorAll('#aeBody [data-a]:not(button)').forEach(c => c.onchange = () => {
          const k = c.dataset.a;
          E[k] = c.type === 'number' ? (+c.value || 0) : c.value;
          if (k === 'genomeId') { E.target = { kind: 'feat', id: '', a: '', b: '' }; E.q = ''; }
          if (k === 'vecId') { E.e1 = E.e2 = ''; }
          if (k === 'method') E.ov = ASM_METHODS[E.method].ov;
          draw();
        });
        m.querySelectorAll('#aeBody [data-t]').forEach(c => c.onchange = () => { E.target[c.dataset.t] = c.value; draw(); });
        m.querySelectorAll('#aeBody [data-p]').forEach(c => c.onchange = () => { E.payload[c.dataset.p] = c.value; draw(); });
        const o = $('#aeOut', m);
        try { R = aeDesign({ ...E, genomeId: E.genomeId, vecId: E.vecId }); } catch (err) { R = { err: 'Something went wrong while designing: ' + err.message }; }
        if (R.err) { o.innerHTML = `<div class="card"><span class="chip warn">Not ready</span> ${esc(R.err)}</div>`; return; }
        o.innerHTML = result(R);
      };
      const result = R => {
        const c = R.chk, n = R.g.seq.length, W = 820;
        // locus schematic from the forward screening primer to the end of the reverse one
        let svg = '';
        if (c) {
          const span = aeDist(R.g, c.F.start, c.R.end) || 1, X = p => Math.max(0, Math.min(W, aeDist(R.g, c.F.start, p) / span * W));
          const box = (a, b, fill, label, y = 22, hgt = 26, extra = '') => `<rect x="${X(a)}" y="${y}" width="${Math.max(2, X(b) - X(a))}" height="${hgt}" rx="4" fill="${fill}" ${extra}/><text x="${(X(a) + X(b)) / 2}" y="${y + hgt / 2 + 4}" text-anchor="middle" font-size="12" fill="#1e2834">${esc(label)}</text>`;
          const aL = R.armL.start, aR = aeEnd(R.armR);
          svg = `<svg class="asmbar" viewBox="0 0 ${W} 84" preserveAspectRatio="none" aria-label="Locus: screening primers, homology arms and the removed region">
            <line x1="0" y1="35" x2="${W}" y2="35" stroke="#9aa7b4" stroke-width="2"/>
            ${box(R.armL.start, aeEnd(R.armL), '#8fb5de', R.nameL)}${box(R.del.start, R.del.start + R.del.len, '#f1d9d9', 'removed', 22, 26, 'stroke="#c77" stroke-dasharray="4 3"')}${box(R.armR.start, aeEnd(R.armR), '#9fcf9a', R.nameR)}
            <path d="M${X(c.F.start)} 62 h${Math.max(10, X(c.F.end) - X(c.F.start))} m-6 -4 l6 4 l-6 4" stroke="#e08a1e" stroke-width="3" fill="none"/><text x="${X(c.F.start)}" y="80" font-size="11" fill="#5a6b7d">chkF</text>
            <path d="M${X(c.R.end)} 62 h${-Math.max(10, X(c.R.end) - X(c.R.start))} m6 -4 l-6 4 l6 4" stroke="#e08a1e" stroke-width="3" fill="none"/><text x="${X(c.R.end)}" y="80" text-anchor="end" font-size="11" fill="#5a6b7d">chkR</text></svg>`;
        }
        const pt = p => `<td class="mono"><span class="tail">${esc(p.tail || '')}</span><span class="ann">${esc(p.ann)}</span></td>`;
        const armRow = (nm, r, s) => `<tr><td><b>${esc(nm)}</b></td><td>${aeFmt(r.start + 1)}..${aeFmt(mod(aeEnd(r) - 1, n) + 1)}</td><td>${aeFmt(r.len)} bp</td><td>${gcPct(s).toFixed(0)}% GC</td></tr>`;
        const lvl = { ok: 'good', warn: 'warn', bad: 'bad', info: '' }, lab = { ok: 'Good', warn: 'Check', bad: 'Problem', info: 'Note' };
        let out = `<p class="small" style="margin:0 0 6px"><b>${esc(R.reg.name)}</b> ${aeFmt(R.reg.len)} bp${R.reg.strand < 0 ? ' on the minus strand' : ''}: ${aeFmt(R.del.len)} bp removed${R.payload ? `, ${aeFmt(R.payload.seq.length)} bp put in` : ''}. Plasmid ${aeFmt(R.plasmid.seq.length)} bp.</p>${svg}`;
        if (c) out += `<table class="tbl"><tr><th>Screening PCR</th><th>Size</th></tr><tr><td>wild type: one band of</td><td><b>${aeFmt(c.wt)} bp</b></td></tr><tr><td>after the exchange: one band of</td><td><b>${aeFmt(c.mut)} bp</b></td></tr></table>`;
        out += `<div style="margin-top:8px">${R.checks.map(k => `<div class="card"><span class="chip ${lvl[k.level]}">${lab[k.level]}</span> ${esc(k.msg)}</div>`).join('')}</div>`;
        out += `<h4 class="ph">Homology arms</h4><table class="tbl"><tr><th>Arm</th><th>${esc(R.g.name)}</th><th>Length</th><th>GC</th></tr>${armRow(R.nameL, R.armL, subseq(R.g, R.armL.start, R.armL.len))}${armRow(R.nameR, R.armR, subseq(R.g, R.armR.start, R.armR.len))}</table>`;
        out += `<h4 class="ph">Primers</h4><table class="tbl ptbl"><tr><th>Primer</th><th>Sequence 5′→3′ <span class="small">(tail lowercase · annealing part uppercase)</span></th><th>nt</th><th>Tm (anneal)</th></tr>${R.D.primers.map(p => `<tr><td><b>${esc(p.name)}</b></td>${pt(p)}<td>${p.seq.length}</td><td>${p.tmA.toFixed(1)} °C</td></tr>`).join('')}` +
          (c ? [[`${R.gene}_chkF`, c.F], [`${R.gene}_chkR`, c.R]].map(([nm, p]) => `<tr><td><b>${esc(nm)}</b> <span class="chip">screening</span></td><td class="mono">${esc(p.seq)}</td><td>${p.seq.length}</td><td>${p.tm.toFixed(1)} °C</td></tr>`).join('') : '') + `</table>`;
        out += `<p class="small">How the construct is used: move the plasmid into the recipient, where it cannot replicate, and select the antibiotic resistance it carries (the first crossover puts the whole plasmid into the chromosome). Grow without the antibiotic, then plate on sucrose: a second crossover loses the plasmid and its sacB gene. Screen the sucrose-resistant, antibiotic-sensitive colonies with the two screening primers. Half of the second crossovers restore the wild type, half give the mutant.</p>`;
        return out;
      };
      draw();
    } });
}
