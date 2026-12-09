/* ============================================================
   MUTATIONS: every difference between the sequencing reads and the
   reference, with its effect on coding sequences (c. and p. notation),
   quality support, and a way to mark intended (expected) mutations.
   ============================================================ */
const AA3N = { A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', E: 'Glu', Q: 'Gln', G: 'Gly', H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'Ter', X: 'Xaa' };
// effect of one difference: { cls, feat, c, p, text } — cls: missense, silent, nonsense, stop-loss, frameshift, inframe, noncoding, intergenic, unclear
function variantInfo(doc, d) {
  const n = doc.seq.length, fs = featuresAt(doc, d.pos).filter(f => f.type !== 'source');
  const cds = fs.find(f => f.type === 'CDS' || f.translate), other = fs.filter(f => f !== cds);
  if (!cds) return { cls: fs.length ? 'noncoding' : 'intergenic', feat: fs[0] || null, c: '', p: '', text: fs.length ? `in ${fs.map(f => f.name).join(', ')}` : 'between features' };
  const cp = cdsPhase(cds), off = (cds.strand === -1 ? mod(cds.start + cds.len - 1 - d.pos, n) : mod(d.pos - cds.start, n)); const dd = off - cp; const k = Math.floor(dd / 3), ph = mod(dd, 3);
  const base = { feat: cds, also: other };
  const cOf = b => cds.strand === -1 ? (COMP[b] || 'N') : b;
  if (d.kind === 'amb' || d.kind === 'conflict') return { ...base, cls: 'unclear', c: `c.${off + 1}`, p: '', text: `${cds.name}: reads disagree or the call is ambiguous` };
  if (d.kind === 'ins' || d.kind === 'del') {
    const L = d.kind === 'ins' ? d.readB.length : 1, inframe = L % 3 === 0;
    const c = d.kind === 'del' ? `c.${off + 1}del${cOf(d.refB)}` : `c.${cds.strand === -1 ? off + 1 : off}_${cds.strand === -1 ? off + 2 : off + 1}ins${cds.strand === -1 ? revcomp(d.readB) : d.readB}`;
    const aa = k >= 0 ? codonAA(cdsCodon(doc, cds, k)) : '?';
    return { ...base, cls: inframe ? 'inframe' : 'frameshift', c, p: k >= 0 ? (inframe ? `p.(${AA3N[aa] || aa}${k + 1}, ${d.kind === 'del' ? '−' : '+'}${L / 3} aa)` : `p.${AA3N[aa] || aa}${k + 1}fs`) : '', text: `${cds.name}: ${inframe ? 'in-frame ' + (d.kind === 'ins' ? 'insertion' : 'deletion') : 'frameshift'}${k >= 0 ? ` at codon ${k + 1}` : ''}` };
  }
  if (dd < 0 || cp + k * 3 + 3 > cds.len) return { ...base, cls: 'noncoding', c: `c.${off + 1}${cOf(d.refB)}>${cOf(d.readB)}`, p: '', text: `${cds.name}: outside the reading frame` };
  const c1 = cdsCodon(doc, cds, k), c2 = c1.slice(0, ph) + cOf(d.readB) + c1.slice(ph + 1), a1 = codonAA(c1), a2 = codonAA(c2);
  const START = ['ATG', 'GTG', 'TTG', 'CTG', 'ATT', 'ATC', 'ATA'], isStart = k === 0 && !cp && START.includes(c1); // the first codon is read as Met (bacterial alternative starts too)
  const start = isStart ? 'M' : a1;
  const cls = isStart ? (START.includes(c2) ? 'silent' : 'start-loss') : a1 === a2 ? 'silent' : a2 === '*' ? 'nonsense' : a1 === '*' ? 'stop-loss' : 'missense';
  const p = cls === 'silent' ? `p.(${AA3N[start]}${k + 1}=)` : cls === 'start-loss' ? 'p.Met1?' : `p.${AA3N[start] || start}${k + 1}${AA3N[a2] || a2}`;
  return { ...base, cls, c: `c.${off + 1}${cOf(d.refB)}>${cOf(d.readB)}`, p, short: cls === 'silent' ? `${start}${k + 1}=` : `${start}${k + 1}${a2}`, codon: `${c1}→${c2}`, text: `${cds.name}: ${cls === 'silent' ? 'silent' : cls === 'nonsense' ? 'premature stop' : cls === 'stop-loss' ? 'stop codon lost' : cls === 'start-loss' ? 'start codon lost' : 'amino-acid change'} (${cls === 'start-loss' ? `${c1}→${c2}` : `${start}${k + 1}${cls === 'silent' ? '=' : a2}`})` };
}
function cdsCodon(doc, f, k) { const cp = cdsPhase(f), n = doc.seq.length; let c = subseq(doc, f.strand === -1 ? mod(f.start + f.len - cp - 3 * k - 3, n) : mod(f.start + cp + 3 * k, n), 3); return f.strand === -1 ? revcomp(c) : c; }
const VCLS = { 'start-loss': ['Start codon lost', 'bad'], missense: ['Amino-acid change', 'bad'], nonsense: ['Premature stop', 'bad'], 'stop-loss': ['Stop lost', 'bad'], frameshift: ['Frameshift', 'bad'], inframe: ['In-frame indel', 'warn'], silent: ['Silent', 'good'], noncoding: ['Non-coding', ''], intergenic: ['Between features', ''], unclear: ['Unclear', 'warn'] };
const varKey = d => d.pos + ':' + d.kind + ':' + d.readB;
function isExpected(doc, d) { return (doc.expectedVariants || []).includes(varKey(d)); }
function variantsList(doc) { const S = traceSummary(doc); return S.diffs.map((d, i) => ({ d, i, v: variantInfo(doc, d), exp: isExpected(doc, d) })); }
function variantsDialog(doc) {
  doc = doc || activeDoc(); if (!doc) return;
  if (!(doc.traces || []).length) return openModal({ title: 'Mutations and differences', body: `<p>Add Sanger reads (.ab1) of <b>${esc(doc.name)}</b> first. pMap aligns them and lists every difference here, with its effect on the protein.</p>`, buttons: [{ label: 'Add .ab1 files…', action: () => { closeModal(null); openFilePicker('.ab1,.abi', handleFiles); return false; } }, { label: 'Close', primary: true, value: null }] });
  const F = state.varF || (state.varF = { show: 'sure', coding: false, q: '' });
  openModal({ title: `Mutations and differences · ${esc(doc.name)}`, wide: true, cls: 'varmodal', body: `<div class="vfilters">
      <div class="seg" id="vShow">${[['sure', 'Confirmed'], ['check', 'Confirmed + reads disagree'], ['all', 'All, with low quality']].map(([k, l]) => `<button data-v="${k}" class="${F.show === k ? 'on' : ''}">${l}</button>`).join('')}</div>
      <label class="small"><input type="checkbox" id="vCod" ${F.coding ? 'checked' : ''}> Only changes in coding sequences</label>
      <input type="search" id="vQ" placeholder="Filter: feature, K41E, c.121…" value="${esc(F.q)}" style="flex:1;min-width:160px"></div>
    <div id="vSum" class="cmpsum"></div><div class="cmpdiffs" style="max-height:min(56vh,560px)" id="vTbl"></div>
    <p class="small">Positions are on the reference (${esc(doc.name)}). c. counts bases from the first base of the coding sequence on its own strand; p. names the codon and amino acids (three-letter code, Ter = stop). <b>Expected</b> marks a mutation you made on purpose (for example by site-directed mutagenesis): it is kept with the file and no longer counted as unexpected. Double-click a row to open the best trace at that base.</p>`,
    buttons: [{ label: 'Save as CSV', action: () => { const L = variantsList(doc); download(safeName(doc.name) + '_mutations.csv', 'position,change,type,status,reads_agree,reads_total,both_strands,QV,feature,cDNA,protein,effect,expected\n' + L.map(({ d, v, exp }) => [d.pos + 1, diffText(d), diffKind(d), d.status, d.agree, d.total, d.strands > 1 ? 'yes' : 'no', d.q, v.feat ? v.feat.name : '', v.c, v.p, v.text, exp ? 'yes' : ''].map(csvCell).join(',')).join('\n')); toast('Saved the mutation table'); return false; } },
      { label: 'Add unexpected ones as comments', action: () => { const L = variantsList(doc).filter(x => x.d.sure && !x.exp); if (!L.length) return toast('No unexpected confirmed changes.'), false; pushUndo(doc, 'Add mutation comments'); L.forEach(({ d, v }) => { if (!doc.comments.some(c => c.pos === d.pos && /^Read difference/.test(c.text))) doc.comments.push({ id: uid(), pos: Math.min(d.pos, doc.seq.length - 1), text: `Read difference ${diffText(d)}${v.p ? ' · ' + v.p : ''}${v.feat ? ' · ' + v.feat.name : ''}`, date: new Date().toISOString() }); }); afterEdit(`Added ${L.length} comment(s)`); return false; } },
      { label: 'Close', primary: true, value: null }],
    onOpen: m => {
      const draw = () => {
        const all = variantsList(doc), q = F.q.trim().toLowerCase();
        const L = all.filter(({ d, v }) => (F.show === 'all' || d.sure || (F.show === 'check' && d.status === 'conflict')) && (!F.coding || v.c) && (!q || [v.feat?.name, v.c, v.p, v.short, diffText(d), String(d.pos + 1), v.text].some(t => t && String(t).toLowerCase().includes(q))));
        const sure = all.filter(x => x.d.sure), unexp = sure.filter(x => !x.exp), bad = unexp.filter(x => ['missense', 'nonsense', 'frameshift', 'stop-loss', 'start-loss', 'inframe'].includes(x.v.cls));
        const S = traceSummary(doc);
        $('#vSum', m).innerHTML = `${S.reads.length} read${S.reads.length > 1 ? 's' : ''} · ${Math.round(100 * (S.cnt[COV.ONE] + S.cnt[COV.BOTH]) / S.n)}% of the sequence covered · ${unexp.length ? `<span class="chip ${bad.length ? 'bad' : 'warn'}">${unexp.length} unexpected confirmed change${unexp.length > 1 ? 's' : ''}${bad.length ? `, ${bad.length} changing a protein` : ''}</span>` : '<span class="chip good">no unexpected confirmed changes</span>'}${sure.length - unexp.length ? ` <span class="chip">${sure.length - unexp.length} expected</span>` : ''}${all.filter(x => x.d.status === 'conflict').length ? ` <span class="chip warn">${all.filter(x => x.d.status === 'conflict').length} where reads disagree</span>` : ''}`;
        $('#vTbl', m).innerHTML = L.length ? `<table class="tbl vtbl cmptbl"><tr><th>Position</th><th>Change</th><th>Where</th><th>cDNA</th><th>Protein</th><th>Effect</th><th title="Reads that agree / reads covering the base">Reads</th><th>QV</th><th></th></tr>${L.map(({ d, i, v, exp }) => { const [lab, chip] = VCLS[v.cls] || ['', '']; return `<tr data-v="${i}" class="${exp ? 'exp' : ''}" title="${esc(v.text)}${v.codon ? ' · codon ' + v.codon : ''}"><td>${fmt(d.pos + 1)}</td><td class="mono">${esc(diffText(d))}</td><td>${v.feat ? `<span class="swatch" style="display:inline-block;width:10px;height:10px;vertical-align:-1px;background:${featColor(v.feat)}"></span> ${esc(v.feat.name)}` : '<span class="small">—</span>'}</td><td class="mono">${esc(v.c) || '—'}</td><td class="mono">${esc(v.p) || '—'}</td><td>${exp ? '<span class="chip">Expected</span>' : `<span class="chip ${chip}">${lab}</span>`}${d.status === 'conflict' ? ' <span class="chip warn">reads disagree</span>' : !d.sure ? ' <span class="chip">low quality</span>' : ''}</td><td>${d.kind === 'conflict' ? `${d.total - d.agree}/${d.total} ref` : `${d.agree}/${d.total}`}${d.strands > 1 && d.kind !== 'conflict' ? ' ⇄' : ''}</td><td>${d.q}</td><td style="white-space:nowrap"><button class="btn xs" data-vt="${i}" title="Open the best trace at this base">Trace</button> <button class="btn xs" data-ve="${i}" title="${exp ? 'Count it as unexpected again' : 'Mark as an intended mutation'}">${exp ? 'Unmark' : 'Expected'}</button>${d.kind === 'amb' || d.kind === 'conflict' ? '' : ` <button class="btn xs" data-va="${i}" title="Change the reference to match the reads">Accept</button>`}</td></tr>`; }).join('')}</table>` : emptyHTML(EICO.find, all.length ? 'No difference matches the filters' : 'No differences', all.length ? 'Change the filters above to see more.' : 'All reads agree with the reference wherever they cover it.');
        const D = S.diffs;
        m.querySelectorAll('tr[data-v]').forEach(r => { const d = D[+r.dataset.v]; r.onclick = e => { if (e.target.closest('button')) return; m.querySelectorAll('tr.on').forEach(x => x.classList.remove('on')); r.classList.add('on'); setSel(doc, { start: d.pos, len: d.kind === 'ins' ? 0 : 1 }, 'panel'); }; r.ondblclick = e => { if (e.target.closest('button')) return; const b = d.reads[0]; if (b) { closeModal(null); openTraceViewer(doc, b.t, null, d.pos); } }; });
        m.querySelectorAll('[data-vt]').forEach(b => b.onclick = () => { const d = D[+b.dataset.vt], best = d.reads[0]; if (best) { closeModal(null); openTraceViewer(doc, best.t, null, d.pos); } });
        m.querySelectorAll('[data-ve]').forEach(b => b.onclick = () => { const d = D[+b.dataset.ve], k = varKey(d); const L2 = new Set(doc.expectedVariants || []); L2.has(k) ? L2.delete(k) : L2.add(k); doc.expectedVariants = [...L2]; doc.dirty = true; doc._mod = (doc._mod || 0) + 1; renderTabs(); scheduleAutosave(); draw(); });
        m.querySelectorAll('[data-va]').forEach(b => b.onclick = () => { const d = D[+b.dataset.va]; closeModal(null); acceptDiffs(doc, [d]); });
      };
      $('#vShow', m).onclick = e => { const b = e.target.closest('button'); if (!b) return; F.show = b.dataset.v; $$('#vShow button', m).forEach(x => x.classList.toggle('on', x === b)); draw(); };
      $('#vCod', m).onchange = e => { F.coding = e.target.checked; draw(); };
      $('#vQ', m).oninput = e => { F.q = e.target.value; draw(); };
      draw();
    } });
}
