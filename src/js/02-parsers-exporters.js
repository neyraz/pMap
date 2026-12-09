/* ============================================================
   PARSERS & EXPORTERS: SnapGene .dna, GenBank, EMBL, FASTA, CSV
   ============================================================ */
const dec = new TextDecoder('utf-8');
const xmlParse = s => new DOMParser().parseFromString(s, 'text/xml');

function parseSnapGene(buf, fileName) {
  const u8 = new Uint8Array(buf), dv = new DataView(buf);
  if (u8[0] !== 9 || dec.decode(u8.subarray(5, 13)) !== 'SnapGene') throw new Error('This is not a SnapGene .dna file.');
  const doc = newDoc({ name: fileName.replace(/\.[^.]+$/, '') });
  let i = 0, featXml = null, primerXml = null, notesXml = null, colorXml = null;
  while (i + 5 <= u8.length) {
    const t = u8[i], L = dv.getUint32(i + 1);
    if (i + 5 + L > u8.length) throw new Error('This .dna file is incomplete or damaged: it ends in the middle of its data. Download or copy it again.');
    const body = u8.subarray(i + 5, i + 5 + L); i += 5 + L;
    if (t === 0) { doc.circular = !!(body[0] & 1); doc.seq = cleanSeq(dec.decode(body.subarray(1))); }
    else if (t === 1) { /* protein sequence file — not supported */ }
    else if (t === 10) featXml = dec.decode(body);
    else if (t === 5) primerXml = dec.decode(body);
    else if (t === 6) notesXml = dec.decode(body);
    else if (t === 20) colorXml = dec.decode(body);
  }
  if (!doc.seq) throw new Error('No DNA sequence found in this .dna file.');
  const n = doc.seq.length;
  if (featXml) {
    const x = xmlParse(featXml);
    for (const F of x.querySelectorAll('Feature')) {
      const segs = [...F.querySelectorAll('Segment')].map(S => {
        const [a, b] = (S.getAttribute('range') || '1-1').split('-').map(Number);
        return { a: clamp(a || 1, 1, n), b: clamp(b || 1, 1, n), name: S.getAttribute('name') || '', color: S.getAttribute('color'), translated: S.getAttribute('translated') === '1', gap: S.getAttribute('type') === 'gap' };
      });
      if (!segs.length) continue;
      // segments are listed along the top strand: the feature runs from the first segment to the last one,
      // across the origin when a segment wraps or a segment starts before the previous one
      const first = segs[0], last = segs[segs.length - 1];
      const wraps = segs.some((s, k) => s.b < s.a || (k > 0 && s.a < segs[k - 1].a));
      const start = first.a - 1, len = Math.min(n, wraps ? (n - first.a + 1) + last.b : Math.max(1, last.b - first.a + 1));
      const dir = +(F.getAttribute('directionality') || 0);
      const quals = {};
      for (const Q of F.querySelectorAll(':scope > Q')) {
        const V = Q.querySelector('V'); if (!V) continue;
        quals[Q.getAttribute('name')] = V.hasAttribute('text') ? stripHtml(V.getAttribute('text')) : (V.getAttribute('int') ?? V.getAttribute('predef') ?? '');
      }
      const type = F.getAttribute('type') || 'misc_feature';
      const f = mkFeature({
        name: F.getAttribute('name') || quals.label || type, type, start, len,
        strand: dir === 1 ? 1 : dir === 2 ? -1 : 0, color: toHex(first.color) || defaultColor(type),
        notes: quals.note || '', quals, translate: segs.some(s => s.translated) || type === 'CDS'
      });
      delete f.quals.note; delete f.quals.translation;
      if (segs.length > 1) f.segments = segs.map(s => ({ off: mod(s.a - 1 - start, n), len: s.b >= s.a ? s.b - s.a + 1 : n - s.a + 1 + s.b, name: s.name, color: toHex(s.color), ...(s.gap ? { gap: true } : {}) }));
      if (type === 'source') f.visible = false; // whole-sequence 'source' features are hidden, as in SnapGene
      doc.features.push(f);
    }
  }
  if (primerXml) {
    const x = xmlParse(primerXml);
    for (const P of x.querySelectorAll('Primer')) {
      doc.primers.push(mkPrimer({ name: P.getAttribute('name') || 'primer', seq: cleanSeq(P.getAttribute('sequence')), color: toHex(P.getAttribute('color')), notes: stripHtml(P.getAttribute('description')), date: P.getAttribute('dateAdded') || '' }));
    }
  }
  if (notesXml) {
    const x = xmlParse(notesXml); const root = x.documentElement;
    if (root) for (const el of root.children) {
      if (el.tagName === 'Description') doc.notes.description = stripHtml(el.textContent);
      else if (el.tagName === 'UUID' || el.tagName === 'References') continue;
      else if (el.children.length === 0 && el.textContent.trim()) doc.notes.fields[el.tagName.replace(/([a-z])([A-Z])/g, '$1 $2')] = stripHtml(el.textContent);
    }
  }
  if (colorXml) {
    const x = xmlParse(colorXml);
    for (const C of x.querySelectorAll('TopStrand ColorRange')) {
      const col = C.getAttribute('colors'); if (!col || /^black$/i.test(col)) continue;
      const [a, b] = (C.getAttribute('range') || '0..0').split('..').map(Number);
      doc.colorRanges.push({ start: a, len: b - a + 1, color: toHex(col) || col });
    }
  }
  return [doc];
}

/* ---------- GenBank ---------- */
function parseLocation(loc, n, circular) {
  const strand = /complement/.test(loc) ? -1 : 1;
  const ranges = [];
  const re = /<?(\d+)(?:\.\.>?(\d+)|\^(\d+))?/g; let m;
  const clean = loc.replace(/[A-Za-z_]+\.\d+:<?\d+(\.\.>?\d+)?/g, ''); // remote refs
  while ((m = re.exec(clean))) { const a = +m[1], b = m[2] ? +m[2] : a; ranges.push([a, b]); }
  if (!ranges.length) return null;
  let a = Math.min(...ranges.map(r => r[0])), b = Math.max(...ranges.map(r => r[1]));
  let start = a - 1, len = b - a + 1;
  if (ranges.length > 1 && n) {
    const endsAtN = ranges.find(r => r[1] === n), startsAt1 = ranges.find(r => r[0] === 1);
    if (endsAtN && startsAt1 && endsAtN !== startsAt1) { start = endsAtN[0] - 1; len = (n - endsAtN[0] + 1) + startsAt1[1]; }
  }
  if (ranges.length === 1 && ranges[0][1] < ranges[0][0] && n) { start = ranges[0][0] - 1; len = n - ranges[0][0] + 1 + ranges[0][1]; }
  return { start, len, strand, parts: ranges.length };
}
function featureName(type, q) {
  const v = q.label || q.gene || q.product || q.locus_tag || q.standard_name || q.name || (q.note && q.note.length < 40 ? q.note : '') || type;
  return String(v).replace(/\\/g, ' ').trim();
}
function parseGenBank(text) {
  const docs = [];
  const recs = text.replace(/\r/g, '').split(/^\/\/\s*$/m).filter(r => /LOCUS|ORIGIN|FEATURES/.test(r));
  for (const rec of recs) {
    const lines = rec.split('\n');
    const doc = newDoc(); let section = '', defn = [], featLines = [], seqParts = [], comment = [], keywords = '', accession = '', organism = '';
    for (const ln of lines) {
      if (/^LOCUS/.test(ln)) { const t = ln.split(/\s+/); doc.name = t[1] || 'Untitled'; doc.circular = /\bcircular\b/i.test(ln); section = 'LOCUS'; continue; }
      if (/^[A-Z]/.test(ln)) {
        section = ln.slice(0, 12).trim();
        const rest = ln.slice(12).trim();
        if (section === 'DEFINITION') defn.push(rest);
        else if (section === 'ACCESSION') accession = rest;
        else if (section === 'KEYWORDS') keywords = rest;
        else if (section === 'COMMENT') comment.push(rest);
        else if (section.startsWith('ORIGIN')) section = 'ORIGIN';
        else if (section.startsWith('FEATURES')) section = 'FEATURES';
        continue;
      }
      if (section === 'DEFINITION') defn.push(ln.trim());
      else if (section === 'COMMENT') comment.push(ln.trim());
      else if (section === 'SOURCE' && /^\s+ORGANISM/.test(ln)) organism = ln.replace(/^\s+ORGANISM\s+/, '').trim();
      else if (section === 'FEATURES') featLines.push(ln);
      else if (section === 'ORIGIN') seqParts.push(ln.replace(/[\d\s/]/g, ''));
    }
    doc.seq = cleanSeq(seqParts.join(''));
    const n = doc.seq.length;
    const d = defn.join(' ').replace(/\.$/, '').trim();
    if (d && d !== '.') doc.notes.description = d;
    if (accession && accession !== '.') doc.notes.fields.Accession = accession;
    if (organism && organism !== '.') doc.notes.fields.Organism = organism;
    if (keywords && keywords !== '.') doc.notes.fields.Keywords = keywords.replace(/\.$/, ''); // the final period ends the KEYWORDS line
    if (comment.length) doc.notes.fields.Comment = comment.join(' ').slice(0, 2000);
    // features
    const feats = []; let cur = null, lastQ = null;
    for (const ln of featLines) {
      if (/^ {5}\S/.test(ln)) {
        const key = ln.slice(5, 21).trim(), loc = ln.slice(21).trim();
        cur = { type: key, loc, q: {} }; feats.push(cur); lastQ = null;
      } else if (cur && /^ {21}\//.test(ln)) {
        const m = ln.trim().match(/^\/([^=]+)(?:=(.*))?$/); if (!m) continue;
        lastQ = m[1]; let v = m[2] === undefined ? '' : m[2];
        cur.q[lastQ] = cur.q[lastQ] ? cur.q[lastQ] + '; ' + v : v;
        cur._open = /^"/.test(v) && !(/"$/.test(v) && v.length > 1);
      } else if (cur && /^ {21}/.test(ln)) {
        const t = ln.trim();
        if (lastQ) { const sep = (lastQ === 'translation' || /^[A-Z]+$/.test(t)) ? '' : ' '; cur.q[lastQ] += sep + t; }
        else cur.loc += t;
      }
    }
    for (const F of feats) {
      for (const k in F.q) F.q[k] = F.q[k].replace(/^"|"$/g, '').replace(/""/g, '"');
      if (F.type === 'source') {
        if (F.q.organism && !doc.notes.fields.Organism) doc.notes.fields.Organism = F.q.organism; continue;
      }
      const L = parseLocation(F.loc, n, doc.circular); if (!L) continue;
      const q = F.q;
      let color = q.ApEinfo_fwdcolor || q.ApEinfo_revcolor || q.color || q.colour || null;
      if (!color && q.note) { const m = q.note.match(/color:\s*(#[0-9a-fA-F]{3,6})/); if (m) color = m[1]; }
      if (F.type === 'primer_bind' || F.type === 'primer') {
        let s = subseq(doc, L.start, L.len); if (L.strand === -1) s = revcomp(s);
        if (s && s.length <= 200) { doc.primers.push(mkPrimer({ name: featureName('primer', q), seq: s, notes: q.note || '', color: toHex(color) })); continue; }
      }
      const name = featureName(F.type, q);
      let notes = q.note || '';
      notes = notes.replace(/color:\s*#[0-9a-fA-F]{3,6};?\s*/g, '').replace(/direction:\s*(LEFT|RIGHT|BOTH|NONE);?\s*/gi, '').trim();
      const quals = { ...q }; ['label', 'note', 'translation', 'ApEinfo_fwdcolor', 'ApEinfo_revcolor', 'ApEinfo_graphicformat', 'color'].forEach(k => delete quals[k]);
      let strand = L.strand;
      if (q.note && /direction:\s*NONE/i.test(q.note)) strand = 0;
      doc.features.push(mkFeature({ name, type: F.type, start: L.start, len: L.len, strand, color: toHex(color) || defaultColor(F.type), notes, quals, translate: F.type === 'CDS' }));
    }
    if (!doc.seq) continue;
    docs.push(doc);
  }
  if (!docs.length) throw new Error('No GenBank record with a sequence was found.');
  return docs;
}
function emblToGenBank(text) {
  const out = []; const recs = text.replace(/\r/g, '').split(/^\/\/\s*$/m);
  for (const rec of recs) {
    if (!/^ID /m.test(rec)) continue;
    const id = (rec.match(/^ID\s+(\S+?);/m) || [])[1] || 'EMBL';
    const circ = /^ID .*circular/m.test(rec);
    const de = (rec.match(/^DE\s+(.*)$/gm) || []).map(s => s.slice(5)).join(' ');
    const ft = (rec.match(/^FT.*$/gm) || []).map(s => '  ' + s.slice(2));
    const sq = rec.split(/^SQ.*$/m)[1] || '';
    out.push(`LOCUS       ${id} ${circ ? 'circular' : 'linear'}\nDEFINITION  ${de}\nFEATURES             Location/Qualifiers\n${ft.join('\n')}\nORIGIN\n${sq}\n//`);
  }
  return out.join('\n');
}
function parseFasta(text) {
  const docs = []; let cur = null;
  for (const ln of text.replace(/\r/g, '').split('\n')) {
    if (ln.startsWith('>')) { const h = ln.slice(1).trim(); cur = newDoc({ name: (h.split(/\s+/)[0] || 'sequence').slice(0, 60), circular: /circular/i.test(h) }); cur.notes.description = h; cur._parts = []; docs.push(cur); }
    else if (cur) cur._parts.push(ln);
  }
  docs.forEach(d => { d.seq = cleanSeq(d._parts.join('')); delete d._parts; });
  return docs.filter(d => d.seq.length);
}
function parseCSV(text) {
  const rows = []; let row = [], cell = '', q = false;
  const delim = (text.split('\n')[0].match(/\t/g) || []).length > (text.split('\n')[0].match(/,/g) || []).length ? '\t' : ',';
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    if (q) { if (c === '"') { if (text[i + 1] === '"') { cell += '"'; i++; } else q = false; } else cell += c; }
    else if (c === '"') q = true;
    else if (c === delim) { row.push(cell); cell = ''; }
    else if (c === '\n') { row.push(cell); rows.push(row); row = []; cell = ''; }
    else if (c !== '\r') cell += c;
  }
  if (cell || row.length) { row.push(cell); rows.push(row); }
  return rows.filter(r => r.some(x => x.trim()));
}
/* feature table CSV (pLannotate report, or any table with name/start/end or name/sequence) */
function parseFeatureTable(text) {
  const rows = parseCSV(text); if (rows.length < 2) throw new Error('The table is empty.');
  const H = rows[0].map(h => h.trim().toLowerCase());
  const col = (...names) => { for (const nm of names) { const i = H.indexOf(nm); if (i >= 0) return i; } return -1; };
  const cName = col('feature', 'name', 'label', 'sseqid'), cType = col('type', 'kind'), cS = col('qstart', 'start', 'begin'), cE = col('qend', 'end', 'stop'),
    cStr = col('sframe', 'strand', 'direction'), cNote = col('description', 'note', 'notes'), cSeq = col('qseq', 'sequence', 'seq'), cCol = col('color', 'colour');
  if (cName < 0) throw new Error('No "name" or "Feature" column found.');
  const items = [];
  for (const r of rows.slice(1)) {
    const strandRaw = cStr >= 0 ? r[cStr].trim() : '1';
    const strand = /^(-|-1|minus|reverse|rev|<)/i.test(strandRaw) ? -1 : /^(0|none|\.)$/i.test(strandRaw) ? 0 : 1;
    let type = cType >= 0 ? r[cType].trim() : 'misc_feature'; if (/^(cds|swissprot)$/i.test(type)) type = 'CDS';
    items.push({ name: r[cName].trim(), type: type || 'misc_feature', start: cS >= 0 ? +r[cS] : null, end: cE >= 0 ? +r[cE] : null, strand, notes: cNote >= 0 ? r[cNote].trim() : '', seq: cSeq >= 0 ? cleanSeq(r[cSeq]) : '', color: cCol >= 0 ? toHex(r[cCol].trim()) : null });
  }
  return items;
}
async function parseFile(file) {
  const name = file.name, ext = (name.match(/\.([^.]+)$/) || [])[1]?.toLowerCase() || '';
  const buf = await file.arrayBuffer(); const u8 = new Uint8Array(buf);
  if (!u8.length) throw new Error('The file is empty.');
  if (u8[0] === 9 && dec.decode(u8.subarray(5, 13)) === 'SnapGene') return { docs: parseSnapGene(buf, name) };
  if (isABIF(u8)) return { trace: parseAB1(buf, name) };
  if (/^(ab1|abi|scf)$/.test(ext)) throw new Error('This trace file could not be read. pMap reads ABI .ab1 files.');
  // text files: UTF-8, or UTF-16 with a byte-order mark (Windows Notepad “Unicode”)
  const text = u8[0] === 0xFF && u8[1] === 0xFE ? new TextDecoder('utf-16le').decode(u8) : u8[0] === 0xFE && u8[1] === 0xFF ? new TextDecoder('utf-16be').decode(u8) : dec.decode(u8);
  try { return parseText(text, name, ext); }
  catch (e) { if (ext === 'dna') throw new Error('This is not a SnapGene .dna file, or the file is damaged.'); throw e; }
}
function parseText(text, name = 'sequence', ext = '') {
  const t = text.replace(/^﻿/, '').trimStart();
  if (t.startsWith('{')) { let j; try { j = JSON.parse(t); } catch (e) { throw new Error('This JSON file could not be read: it is not valid JSON (it may be incomplete).'); } if ((j.app === 'pMap' || j.app === 'Vectra') && j.docs) return { session: j }; if (Array.isArray(j.library) || Array.isArray(j)) return { library: j.library || j }; throw new Error('Unknown JSON file.'); }
  const base = name.replace(/\.[^.]+$/, '');
  const named = docs => { if (docs.length === 1 && base && !/^(pasted|sequence)$/i.test(base) && !/^https?:/.test(name)) docs[0].name = base; return docs; };
  if (/^LOCUS/m.test(t.slice(0, 2000))) return { docs: named(parseGenBank(t)) };
  if (/^ID\s/.test(t)) return { docs: named(parseGenBank(emblToGenBank(t))) };
  if (t.startsWith('>')) { const d = parseFasta(t); if (!d.length) throw new Error('FASTA file has no sequence.'); return { docs: d }; }
  if (ext === 'csv' || ext === 'tsv' || /^[^\n]*(,|\t)[^\n]*\n/.test(t) && /feature|name|label/i.test(t.split('\n')[0])) return { table: parseFeatureTable(t) };
  // plain bases (position numbers are ignored)
  const s = cleanSeq(t); if (s.length && s.length >= t.replace(/[\s\d\/]/g, '').length * 0.9) return { docs: [newDoc({ name: name.replace(/\.[^.]+$/, ''), seq: s })] };
  throw new Error('Unrecognised file format.');
}

/* ---------- exporters ---------- */
function gbLocation(r, n, strand) {
  let loc;
  if (r.start + r.len <= n) loc = r.len === 1 ? `${r.start + 1}` : `${r.start + 1}..${r.start + r.len}`;
  else loc = `join(${r.start + 1}..${n},1..${r.start + r.len - n})`;
  return strand === -1 ? `complement(${loc})` : loc;
}
function gbQual(key, val) {
  const raw = val === true ? `/${key}` : /^\d+$/.test(String(val)) && key !== 'label' && key !== 'note' ? `/${key}=${val}` : `/${key}="${String(val).replace(/"/g, '""').replace(/\s*\n\s*/g, ' ')}"`;
  const out = []; let s = raw; const pad = ' '.repeat(21);
  while (s.length > 58) { let cut = s.lastIndexOf(' ', 58); if (cut < 20) cut = 58; out.push(pad + s.slice(0, cut)); s = s.slice(cut).replace(/^ /, ''); }
  out.push(pad + s); return out.join('\n');
}
function toGenBank(doc) {
  const n = doc.seq.length; const d = new Date();
  const mon = ['JAN', 'FEB', 'MAR', 'APR', 'MAY', 'JUN', 'JUL', 'AUG', 'SEP', 'OCT', 'NOV', 'DEC'][d.getMonth()];
  const date = `${String(d.getDate()).padStart(2, '0')}-${mon}-${d.getFullYear()}`;
  const locus = (doc.name.replace(/\s+/g, '_').slice(0, 16)).padEnd(16);
  const L = [];
  L.push(`LOCUS       ${locus} ${String(n).padStart(11)} bp    DNA     ${(doc.circular ? 'circular' : 'linear').padEnd(8)} SYN ${date}`);
  L.push(`DEFINITION  ${(doc.notes.description || doc.name).replace(/\s*\n\s*/g, ' ')}.`);
  L.push('ACCESSION   .', 'VERSION     .', 'KEYWORDS    ' + (doc.notes.fields.Keywords ? doc.notes.fields.Keywords.replace(/\.?$/, '.') : '.'), 'SOURCE      ' + (doc.notes.fields.Organism || 'synthetic DNA construct'), '  ORGANISM  ' + (doc.notes.fields.Organism || 'synthetic DNA construct'));
  const com = [];
  for (const [k, v] of Object.entries(doc.notes.fields || {})) if (!['Keywords', 'Organism'].includes(k)) com.push(`${k}: ${v}`);
  doc.comments.forEach(c => com.push(`Comment at ${c.pos + 1}: ${c.text}`));
  com.push('Exported from pMap');
  com.forEach((c, i) => L.push((i === 0 ? 'COMMENT     ' : '            ') + c.replace(/\s*\n\s*/g, ' ')));
  L.push('FEATURES             Location/Qualifiers');
  L.push(`     source          1..${n}`); L.push(gbQual('mol_type', 'other DNA'));
  for (const f of doc.features) {
    L.push(`     ${f.type.replace(/\s+/g, '_').padEnd(16)}${gbLocation(f, n, f.strand)}`);
    L.push(gbQual('label', f.name));
    for (const [k, v] of Object.entries(f.quals || {})) if (v !== '' && v != null && k !== 'label') L.push(gbQual(k, v));
    if (f.notes) L.push(gbQual('note', f.notes));
    if (f.type === 'CDS' && f.translate) { const P = proteinOf(doc, f); if (P.full && !P.full.includes('*')) L.push(gbQual('translation', P.full)); } // honours codon_start; an alternative start codon reads as Met
    L.push(gbQual('ApEinfo_fwdcolor', f.color)); L.push(gbQual('ApEinfo_revcolor', f.color));
    if (f.strand === 0) L.push(gbQual('note', 'direction: NONE'));
  }
  const sites = primerSitesAll(doc);
  for (const { p, site } of sites) {
    L.push(`     primer_bind     ${gbLocation(site, n, site.strand)}`);
    L.push(gbQual('label', p.name)); L.push(gbQual('note', `sequence: ${p.seq}${p.notes ? '; ' + p.notes : ''}`));
  }
  L.push('ORIGIN');
  const s = doc.seq.toLowerCase();
  for (let i = 0; i < n; i += 60) { let line = String(i + 1).padStart(9) + ' '; const chunk = s.slice(i, i + 60); line += chunk.match(/.{1,10}/g).join(' '); L.push(line); }
  L.push('//');
  return L.join('\n') + '\n';
}
/* ---------- SnapGene .dna writer ----------
   Packets: 9 file header, 0 DNA (topology flags + bases), 8 extra properties, 10 features,
   5 primers, 6 notes, 20 base colors. SnapGene recalculates enzymes and history itself. */
function toSnapGene(doc) {
  const enc = new TextEncoder(); const n = doc.seq.length; const parts = [];
  const X = s => String(s ?? '').replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  const html = s => X(`<html><body>${X(String(s || '')).replace(/\n/g, '<br>')}</body></html>`);
  const packet = (type, body) => { const b = typeof body === 'string' ? enc.encode(body) : body; const h = new Uint8Array(5); h[0] = type; new DataView(h.buffer).setUint32(1, b.length); parts.push(h, b); };
  const hdr = new Uint8Array(14); hdr.set(enc.encode('SnapGene'), 0); const hv = new DataView(hdr.buffer); hv.setUint16(8, 1); hv.setUint16(10, 15); hv.setUint16(12, 20);
  packet(9, hdr);
  const sq = new Uint8Array(n + 1); sq[0] = (doc.circular ? 1 : 0) | 0x02 | 0x04 | 0x08 | 0x10; sq.set(enc.encode(doc.seq), 1); // circular, double-stranded, dam/dcm/EcoKI methylation (E. coli host)
  packet(0, sq);
  packet(8, '<AdditionalSequenceProperties><UpstreamStickiness>0</UpstreamStickiness><DownstreamStickiness>0</DownstreamStickiness><UpstreamModification>FivePrimePhosphorylated</UpstreamModification><DownstreamModification>FivePrimePhosphorylated</DownstreamModification></AdditionalSequenceProperties>');
  const rng = (start, len) => `${start + 1}-${mod(start + len - 1, n) + 1}`; // 1-based, end < start when crossing the origin
  const feats = doc.features.map((f, i) => {
    const dir = f.strand === 1 ? ' directionality="1"' : f.strand === -1 ? ' directionality="2"' : '';
    const tr = f.translate ? ' translated="1"' : '';
    // segments kept from a SnapGene file keep their own colors unless the feature has been recolored since
    const multi = segmentsOK(f, n), ownCol = multi && toHex(f.color) === toHex(f.segments[0].color);
    const segs = (multi ? f.segments : [{ off: 0, len: f.len, name: '' }])
      .map(s => `<Segment${s.name ? ` name="${X(s.name)}"` : ''} range="${rng(f.start + s.off, s.len)}" color="${X((ownCol && toHex(s.color)) || toHex(f.color) || '#c3cbd6')}" type="${s.gap ? 'gap' : 'standard'}"${s.gap ? '' : tr}/>`).join('');
    const quals = Object.entries(f.quals || {}).filter(([k, v]) => v !== '' && v != null && !['label', 'note', 'translation'].includes(k))
      .map(([k, v]) => `<Q name="${X(k)}">${/^-?\d+$/.test(String(v)) && k !== 'gene' ? `<V int="${v}"/>` : `<V text="${html(v)}"/>`}</Q>`).join('');
    const note = f.notes ? `<Q name="note"><V text="${html(f.notes)}"/></Q>` : '';
    return `<Feature recentID="${i}" name="${X(f.name)}"${dir} type="${X(f.type)}" allowSegmentOverlaps="0" consecutiveTranslationNumbering="1">${segs}${quals}${note}</Feature>`;
  });
  packet(10, `<?xml version="1.0"?><Features nextValidID="${feats.length}">${feats.join('')}</Features>`);
  const now = new Date(); const iso = d => (d && !isNaN(new Date(d)) ? new Date(d) : now).toISOString().replace(/\.\d+Z$/, 'Z');
  const prims = doc.primers.map((p, i) => {
    // primer binding sites are written 0-based ("start-end", inclusive), unlike feature segments, as SnapGene itself writes them
    const sites = primerSites(doc, p.seq).map(s => { const ann = p.seq.slice(p.seq.length - s.len).toUpperCase(); const tm = Math.round(tmNN(ann, state.settings.tm)); const loc = `${s.start}-${mod(s.start + s.len - 1, n)}`; const one = simp => `<BindingSite${simp ? ' simplified="1"' : ''} location="${loc}" boundStrand="${s.strand === 1 ? 0 : 1}" annealedBases="${ann}" meltingTemperature="${tm}"><Component hybridizedRange="${loc}" bases="${ann}"/></BindingSite>`; return one(false) + one(true); }).join('');
    return `<Primer recentID="${i}" name="${X(p.name)}" sequence="${X(p.seq.toUpperCase())}" description="${html(p.notes)}" dateAdded="${iso(p.date)}">${sites}</Primer>`;
  });
  packet(5, `<?xml version="1.0"?><Primers nextValidID="${prims.length}"><HybridizationParams minContinuousMatchLen="10" allowMismatch="1" minMeltingTemperature="40" showAdditionalFivePrimeMatches="1" minimumFivePrimeAnnealing="${state.settings.minAnneal || 15}"/>${prims.join('')}</Primers>`);
  const F = doc.notes.fields || {}; const day = d => `${d.getUTCFullYear()}.${d.getUTCMonth() + 1}.${d.getUTCDate()}`, tim = d => `${d.getUTCHours()}:${String(d.getUTCMinutes()).padStart(2, '0')}:${String(d.getUTCSeconds()).padStart(2, '0')}`;
  const created = doc.created && !isNaN(new Date(doc.created)) ? new Date(doc.created) : now;
  let desc = doc.notes.description || ''; const extra = [];
  const known = { Type: 'Type', 'Created By': 'CreatedBy', 'Last Modified By': 'LastModifiedBy', Organism: 'Organism', 'Sequence Class': 'SequenceClass', 'Transformed Into': 'TransformedInto', Accession: 'AccessionNumber', 'Accession Number': 'AccessionNumber', 'Custom Map Label': 'CustomMapLabel', Comments: 'Comments' };
  let tags = ''; let hasType = false;
  for (const [k, v] of Object.entries(F)) { if (/^(Created|Last Modified|Confirmed Experimentally|Use Custom Map Label)$/.test(k)) continue; const tag = known[k]; if (tag) { if (tag === 'Type') hasType = true; tags += `<${tag}>${X(v)}</${tag}>`; } else extra.push(`${k}: ${v}`); }
  doc.comments.forEach(c => extra.push(`Comment at ${c.pos + 1}: ${c.text}`));
  if (extra.length) desc += (desc ? '\n\n' : '') + extra.join('\n');
  packet(6, `<Notes><UUID>${(crypto.randomUUID && crypto.randomUUID()) || uid() + uid()}</UUID>${hasType ? '' : '<Type>Synthetic</Type>'}<ConfirmedExperimentally>0</ConfirmedExperimentally><Description>${html(desc)}</Description><Created UTC="${tim(created)}">${day(created)}</Created><LastModified UTC="${tim(now)}">${day(now)}</LastModified>${tags}</Notes>`);
  if (doc.colorRanges.length) { // base colors: SnapGene expects the whole top strand to be covered
    const col = new Array(n).fill(null); doc.colorRanges.forEach(c => { for (let k = 0; k < c.len; k++) col[mod(c.start + k, n)] = toHex(c.color) || c.color; });
    let x = '', i = 0; while (i < n) { let j = i; while (j + 1 < n && col[j + 1] === col[i]) j++; x += `<ColorRange range="${i}..${j}" colors="${col[i] || 'black'}"/>`; i = j + 1; }
    packet(20, `<StrandColors><TopStrand>${x}</TopStrand></StrandColors>`);
  }
  const total = parts.reduce((s, p) => s + p.length, 0); const out = new Uint8Array(total); let o = 0; for (const p of parts) { out.set(p, o); o += p.length; }
  return out;
}
function toFasta(name, seq, desc = '') { return `>${name.replace(/\s+/g, '_')}${desc ? ' ' + desc.replace(/\s*\n\s*/g, ' ') : ''}\n${seq.match(/.{1,70}/g)?.join('\n') || ''}\n`; }
function csvCell(v) { const s = String(v ?? ''); return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s; }
function serializeDoc(doc) { const o = {}; for (const k in doc) if (!k.startsWith('_')) o[k] = doc[k]; return clone(o); }
function deserializeDoc(o) {
  const d = newDoc(clone(o)); d.id = uid(); d._undo = []; d._redo = []; d._ver = 1; d.dirty = false; const n = d.seq.length || 1;
  d.features.forEach(f => {
    if (f.type === 'source' && !f.userShown) f.visible = false;
    // segments saved by earlier versions used absolute positions
    if (Array.isArray(f.segments) && f.segments.length && typeof f.segments[0].off !== 'number') f.segments = f.segments.map(s => ({ name: s.name || '', color: s.color, off: mod((s.start || 0) - f.start, n), len: s.len > 0 ? s.len : s.len + n }));
  });
  return d;
}
