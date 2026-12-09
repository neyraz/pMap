/* ---------- save in place and reopen files from disk (File System Access API) ----------
   Chrome and Edge can give a web page a handle to a file, so Ctrl+S can write back to the file that was opened, instead of
   downloading a copy every time. Handles are kept in this browser (IndexedDB, next to the recent-file copies) so a recent file
   can be reopened from disk. Browsers without the API (Firefox, Safari) keep the old behaviour: Save downloads a GenBank file. */
const FSA_SAVE = () => typeof window.showSaveFilePicker === 'function';
const FSA_OPEN = () => typeof window.showOpenFilePicker === 'function';
const fileFmt = name => /\.dna$/i.test(name) ? 'dna' : /\.(fa|fasta|fna|ffn|faa)$/i.test(name) ? 'fasta' : 'gb';
const SAVE_TYPES = [
  { description: 'GenBank', accept: { 'text/plain': ['.gb', '.gbk', '.genbank'] } },
  { description: 'SnapGene (.dna)', accept: { 'application/octet-stream': ['.dna'] } },
  { description: 'FASTA (sequence only)', accept: { 'text/plain': ['.fasta', '.fa'] } }
];
function docBlob(doc, fmt) {
  if (fmt === 'dna') return new Blob([toSnapGene(doc)], { type: 'application/octet-stream' });
  if (fmt === 'fasta') return new Blob([toFasta(doc.name, doc.seq, `${doc.circular ? 'circular' : 'linear'} ${doc.notes.description || ''}`)], { type: 'text/plain' });
  return new Blob([toGenBank(doc)], { type: 'text/plain' });
}
async function ensureWrite(h) {                      // must run from a click or key press when the browser has to ask
  const o = { mode: 'readwrite' };
  if (!h.queryPermission) return true;
  if ((await h.queryPermission(o)) === 'granted') return true;
  return (await h.requestPermission(o)) === 'granted';
}
// Writes the document to the handle. Returns false when the person chose not to overwrite.
async function writeHandle(doc, h) {
  const fmt = fileFmt(h.name);
  if (!(await ensureWrite(h))) throw Object.assign(new Error('permission to write to ' + h.name + ' was not given'), { denied: true });
  if (doc._fhMod) {                                  // changed by another program since pMap read or wrote it?
    let cur = 0; try { cur = (await h.getFile()).lastModified; } catch (e) { }
    if (cur && cur !== doc._fhMod && !(await confirmBox(`<b>${esc(h.name)}</b> was changed outside pMap after it was opened here. Replace it with the version in pMap?`, 'Replace file'))) return false;
  }
  if (fmt === 'dna' && !doc._dnaOK) {
    if (!(await confirmBox(`Saving writes <b>${esc(h.name)}</b> with pMap’s own SnapGene writer. Sequence, features, primers and notes are kept; anything only SnapGene stores (such as its history or display settings) may not be. Save over it?`, 'Save'))) return false;
    doc._dnaOK = true;
  }
  if (fmt === 'fasta' && !doc._faOK && (doc.features.some(f => f.type !== 'source') || doc.primers.length)) {
    if (!(await confirmBox(`A FASTA file holds the sequence only. The features and primers of this file will not be written to <b>${esc(h.name)}</b>. Save anyway?`, 'Save'))) return false;
    doc._faOK = true;
  }
  const w = await h.createWritable();
  try { await w.write(docBlob(doc, fmt)); await w.close(); } catch (e) { try { await w.abort(); } catch (e2) { } throw e; }
  try { doc._fhMod = (await h.getFile()).lastModified; } catch (e) { doc._fhMod = Date.now(); }
  doc.file = h.name; doc.dirty = false; renderTabs();
  return true;
}
/* Ctrl+S: write to the linked file; the first time (or "Save as…") ask where. */
async function saveDoc(doc, saveAs) {
  if (!FSA_SAVE()) {                                 // no file access in this browser: download a GenBank file as before
    download(safeName(doc.name) + '.gb', toGenBank(doc)); doc.dirty = false; renderTabs(); toast('Downloaded a GenBank file (this browser cannot save over the original)'); return;
  }
  let h = saveAs ? null : doc._fh, fresh = false;
  try {
    if (!h) {
      const base = (doc.file && /\.[A-Za-z]+$/.test(doc.file)) ? doc.file.replace(/\.[A-Za-z]+$/, '') : safeName(doc.name);
      const ext = doc._fh ? doc._fh.name.match(/\.[A-Za-z]+$/)?.[0] || '.gb' : '.gb';
      const o = { suggestedName: base + ext, types: SAVE_TYPES, excludeAcceptAllOption: true };
      if (doc._fh) o.startIn = doc._fh;
      h = await showSaveFilePicker(o); fresh = true;
    }
    const prev = doc._fhMod; if (fresh) doc._fhMod = 0;           // a file the person just chose needs no change check
    const ok = await writeHandle(doc, h);
    if (!ok) { if (fresh) doc._fhMod = prev; return; }
    doc._fh = h; rememberDoc(doc);
    toast(`Saved ${h.name}${fileFmt(h.name) === 'fasta' ? ' (sequence only)' : ''}`);
  } catch (e) {
    if (e && e.name === 'AbortError') return;       // the person closed the picker
    console.error(e); toast(`Could not save${h ? ' ' + h.name : ''}: ${e.message || e}`, true);
  }
}
/* Ctrl+O: the browser's own file picker when it can give handles, so Save can write back to what was opened. */
async function openFiles() {
  if (!FSA_OPEN()) return openFilePicker(null, handleFiles);
  const accept = ($('#fileInput').dataset.accept || $('#fileInput').getAttribute('accept') || '').split(',').map(s => s.trim()).filter(s => /^\.\w+$/.test(s));
  try {
    const hs = await showOpenFilePicker({ multiple: true, types: accept.length ? [{ description: 'Sequences, traces and sessions', accept: { 'application/octet-stream': accept } }] : undefined, excludeAcceptAllOption: false });
    const files = [];
    for (const h of hs) { const f = await h.getFile(); f._handle = h; files.push(f); }
    if (files.length) handleFiles(files);
  } catch (e) { if (!e || e.name !== 'AbortError') { console.error(e); openFilePicker(null, handleFiles); } }
}
/* Files dropped on the window: Chrome can hand over a handle for each. Must be called while the drop event is still being handled. */
function dropFiles(dt) {
  const files = [...(dt?.files || [])];
  const hs = [...(dt?.items || [])].filter(i => i.kind === 'file').map(i => typeof i.getAsFileSystemHandle === 'function' ? i.getAsFileSystemHandle().catch(() => null) : Promise.resolve(null));
  return Promise.all(hs).then(r => { files.forEach((f, i) => { if (r[i] && r[i].kind === 'file') f._handle = r[i]; }); return files; });
}
/* A recent file with a handle: reopen it from disk. If the file changed outside pMap, ask which version to open. */
async function recentLink(r) {
  if (!r.fh) return null;
  let h = null; try { h = await IDB.get('fh:' + r.key); } catch (e) { }
  if (!h) return null;
  try {
    if (!(await ensureWrite(h))) return null;
    const file = await h.getFile();
    if (!r.fhMod || file.lastModified === r.fhMod) return { h, file, choice: 'copy' };
    const pick = await openModal({
      title: 'The file changed on disk', body: `<p><b>${esc(h.name)}</b> was changed outside pMap after pMap last saved or opened it (${esc(new Date(file.lastModified).toLocaleString())}).</p><p class="small">The copy kept in this browser has your latest work in pMap.</p>`,
      buttons: [{ label: 'Cancel', value: null }, { label: 'Open the kept copy', value: 'copy' }, { label: 'Open the version on disk', primary: true, value: 'disk' }]
    });
    return { h, file, choice: pick || 'cancel' };
  } catch (e) { return null; }                      // moved, deleted or not allowed: fall back to the kept copy
}
