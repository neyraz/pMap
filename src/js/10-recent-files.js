/* ============================================================
   RECENT FILES: a copy of each recently opened document is kept in
   this browser (IndexedDB, or localStorage without traces as a fallback)
   so it can be reopened from the home screen with its latest changes.
   ============================================================ */
const RECENT_MAX = 12;
const IDB = (() => {
  let dbp = null;
  const open = () => dbp || (dbp = new Promise((res, rej) => {
    try {
      const r = indexedDB.open('pmap', 1);
      r.onupgradeneeded = () => { if (!r.result.objectStoreNames.contains('docs')) r.result.createObjectStore('docs'); };
      r.onsuccess = () => res(r.result); r.onerror = () => rej(r.error || new Error('IndexedDB is not available')); r.onblocked = () => rej(new Error('IndexedDB is blocked'));
    } catch (e) { rej(e); }
  }));
  const run = (mode, fn) => open().then(db => new Promise((res, rej) => {
    const tx = db.transaction('docs', mode); const req = fn(tx.objectStore('docs'));
    tx.oncomplete = () => res(req ? req.result : undefined); tx.onerror = () => rej(tx.error); tx.onabort = () => rej(tx.error || new Error('aborted'));
  }));
  return { get: k => run('readonly', st => st.get(k)), put: (k, v) => run('readwrite', st => { st.put(v, k); return null; }), del: k => run('readwrite', st => { st.delete(k); return null; }) };
})();
const recentList = () => { const l = LS.get('pmap.recent', []); return Array.isArray(l) ? l : []; };
function saveRecentList(l) { LS.set('pmap.recent', l); if (!activeDoc()) renderRecent(); }
function rememberDoc(doc) {
  if (!doc || !doc.seq || !doc.seq.length) return;
  if (!doc.rk) { const ex = recentList().find(r => doc.file && r.file === doc.file && r.name === doc.name); doc.rk = ex ? ex.key : 'r' + uid() + uid(); }
  doc._rmod = doc._mod || 0;
  const data = serializeDoc(doc);
  const meta = { key: doc.rk, name: doc.name, file: doc.file || '', bp: doc.seq.length, circular: !!doc.circular, nf: doc.features.filter(f => f.type !== 'source').length, nt: (doc.traces || []).length, at: new Date().toISOString(), fh: doc._fh ? doc._fh.name : '', fhMod: doc._fhMod || 0 };
  if (doc._fh) IDB.put('fh:' + doc.rk, doc._fh).catch(() => { });
  const store = where => { const l = recentList().filter(r => r.key !== meta.key); l.unshift({ ...meta, where }); l.splice(RECENT_MAX).forEach(forgetStore); saveRecentList(l); };
  IDB.put(doc.rk, data).then(() => store('idb')).catch(() => { const d2 = { ...data }; delete d2.traces; if (LS.set('pmap.rdoc.' + doc.rk, d2)) { meta.nt = 0; store('ls'); } });
}
function forgetStore(r) { if (r.where === 'ls') LS.del('pmap.rdoc.' + r.key); else IDB.del(r.key).catch(() => { }); IDB.del('fh:' + r.key).catch(() => { }); }
function forgetRecent(key) { const l = recentList(); const r = l.find(x => x.key === key); if (r) forgetStore(r); saveRecentList(l.filter(x => x.key !== key)); }
async function openRecent(key) {
  const already = state.docs.find(d => d.rk === key); if (already) return setActive(already.id);
  const r = recentList().find(x => x.key === key); if (!r) return;
  let data = null; try { data = r.where === 'ls' ? LS.get('pmap.rdoc.' + key, null) : await IDB.get(key); } catch (e) { data = null; }
  if (!data) { toast(`The saved copy of ${r.name} is no longer in this browser.`, true); forgetRecent(key); return; }
  const link = await recentLink(r);                // a file linked to disk: reopen it from there
  if (link && link.choice === 'cancel') return;
  if (link && link.choice === 'disk') { link.file._handle = link.h; await handleFiles([link.file]); return; }
  const d = deserializeDoc(data); d.rk = key; d._rmod = d._mod = 0;
  if (link) { d._fh = link.h; d._fhMod = r.fhMod || link.file.lastModified; d.file = link.h.name; }
  addDocs([d], true);
  toast(link ? `Opened ${d.name}, linked to ${link.h.name} on disk: Ctrl+S saves over it` : `Opened ${d.name}: the copy kept in this browser (${ago(r.at)})`);
}
function ago(iso) {
  const s = (Date.now() - new Date(iso)) / 1000;
  if (s < 60) return 'just now'; if (s < 3600) return `${Math.round(s / 60)} min ago`; if (s < 86400) return `${Math.round(s / 3600)} h ago`;
  if (s < 86400 * 7) { const d = Math.round(s / 86400); return `${d} day${d > 1 ? 's' : ''} ago`; } return new Date(iso).toLocaleDateString();
}
function renderRecent() {
  const box = $('#recentBox'); if (!box) return; const l = recentList();
  box.hidden = !l.length; if (!l.length) { box.innerHTML = ''; return; }
  const ico = c => c ? '<svg viewBox="0 0 24 24" width="22" height="22"><circle cx="12" cy="12" r="8" fill="none" stroke="currentColor" stroke-width="1.8"/><path d="M12 4a8 8 0 0 1 7.4 5" fill="none" stroke="var(--accent)" stroke-width="3.2" stroke-linecap="round"/></svg>' : '<svg viewBox="0 0 24 24" width="22" height="22"><path d="M3 12h18" stroke="currentColor" stroke-width="1.8"/><path d="M6 12h7" stroke="var(--accent)" stroke-width="3.6" stroke-linecap="round"/></svg>';
  box.innerHTML = `<div class="recent-head"><h2>Recent files</h2><span class="small">Copies kept in this browser, including your latest changes</span><span class="grow"></span><button class="linkbtn small" id="recentClear">Clear list</button></div>
  <div class="recent-grid">${l.slice(0, 9).map(r => `<div class="recent-item" data-rk="${r.key}" role="button" tabindex="0" title="${esc(r.file ? 'From ' + r.file : r.name)}">
    <span class="recent-ico">${ico(r.circular)}</span>
    <span class="recent-txt"><b>${esc(r.name)}</b><span>${fmt(r.bp)} bp · ${r.circular ? 'circular' : 'linear'} · ${r.nf} feature${r.nf === 1 ? '' : 's'}${r.nt ? ` · ${r.nt} trace${r.nt > 1 ? 's' : ''}` : ''}${r.fh ? ' · linked to a file' : ''}</span><span class="recent-when">${ago(r.at)}</span></span>
    <button class="recent-x" data-rx="${r.key}" title="Remove from this list" aria-label="Remove ${esc(r.name)} from recent files">×</button></div>`).join('')}</div>`;
  box.querySelectorAll('[data-rk]').forEach(it => { it.onclick = e => { if (!e.target.closest('[data-rx]')) openRecent(it.dataset.rk); }; it.onkeydown = e => { if (e.key === 'Enter') openRecent(it.dataset.rk); }; });
  box.querySelectorAll('[data-rx]').forEach(b => b.onclick = e => { e.stopPropagation(); forgetRecent(b.dataset.rx); });
  $('#recentClear', box).onclick = () => { recentList().forEach(forgetStore); saveRecentList([]); };
}
