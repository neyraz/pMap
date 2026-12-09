/* ============================================================
   PRIMER FORGE IN pMAP
   Primer Forge itself is in pf_bundle.js (generated from PrimerForge_vX.html by tools/import_pf.py) and runs unchanged
   in a shadow DOM, so its styles and pMap's cannot touch each other. This file:
     - starts it once; its Tm and folding code is also pMap's engine (tmNN, hairpin and bestDuplex in bio.js call it),
     - gives it pMap's colours and a pMap header, and opens it as a window over pMap that can be moved, resized or
       maximized (pMap stays usable behind it), or full size on its own from the home screen or in a browser tab,
     - draws a map of the template with the file's features and primers,
     - sends it the open file, with the selection as the PCR target or the region to sequence, and remembers where the
       template came from (rotated or windowed templates have an offset),
     - shares one set of buffer conditions with the Primers tab,
     - adds "Add to file" and "Show on map" to its results.
   ============================================================ */
const PF = { host: null, shadow: null, root: null, api: null, open: false, failed: false, link: null, res: {}, bootMs: 0, saveT: 0, uiT: 0 };
const PF_LIMIT = 60000;          // the longest template Primer Forge designs on
const PF_KEEP = ['presetSelect', 'lenMin', 'lenOpt', 'lenMax', 'tmMin', 'tmOpt', 'tmMax', 'gcMin', 'gcOpt', 'gcMax', 'maxPolyX', 'maxHairpin',
  'maxSelfDimer', 'maxSelfDimer3', 'maxCrossDimer', 'maxTmDiff', 'flank', 'prodMin', 'prodOpt', 'prodMax', 'sSpacing', 'sWindow', 'sLead',
  'sReadLen', 'sStrand', 'chkUse', 'chkProdMin', 'chkProdMax', 'oaOligoType', 'oaTargetType', 'oaTmMethod', 'oaTemp', 'oaMaxMM', 'oa5p'];
const PF_BUFFER = { naConc: 'na', mgConc: 'mg', dntpConc: 'dntp', primerConc: 'oligo', dmsoPct: 'dmso', fmdPct: 'fmd', saltMethod: 'salt' };
const PF_TAIL_ENZ = ['', 'EcoRI', 'BamHI', 'HindIII', 'XbaI', 'XhoI', 'NdeI', 'NcoI', 'KpnI', 'SacI', 'SalI', 'PstI', 'SpeI', 'NotI', 'BglII', 'NheI', 'BsaI', 'BsmBI'];

/* Primer Forge's own colour names, in pMap's colours. The F/R tags, error boxes and logo have no pMap equivalent, so they
   get a light and a dark version that follow pMap's theme (data-theme on the host mirrors the one on <html>). */
const PF_DARK = '--f-tag-bg:#16324f;--f-tag-fg:#6cb6ff;--r-tag-bg:#3a1f3f;--r-tag-fg:#e08fe8;--err-bg:#2a1416;--err-border:#4d2020;'
  + '--logo-steel:#93a7bd;--hot-1:#ff5a1f;--hot-2:#ff8f1f;--hot-3:#ffd166;--spark:#ffc94d;--logo-glow:.6;';
const PF_TOKENS = `:host{display:block;
  --panel:var(--surface);--panel2:var(--surface2);--border:var(--line);--text:var(--ink);--accent:var(--accent-strong);--accent-dim:var(--accent-soft);--accent-text:var(--read-ink);
  --green:var(--good-ink);--amber:var(--warn-ink);--red:var(--bad-ink);
  --bg-results:var(--surface2);--header-from:var(--surface);--header-to:var(--surface);--input-bg:var(--surface);
  --panel-hover:var(--surface3);--panel-hover-border:var(--line2);--row-divider:var(--line);--td-border:var(--line);--td-hover:var(--hover);
  --empty-track:var(--surface3);--scroll-thumb:var(--line2);--scroll-thumb-hover:var(--faint);
  --f-tag-bg:#ddf4ff;--f-tag-fg:#0969da;--r-tag-bg:#ffeff7;--r-tag-fg:#bf3989;--err-bg:#ffebe9;--err-border:#ff818266;
  --logo-steel:#55687d;--hot-1:#f0520f;--hot-2:#f97f0a;--hot-3:#fbb432;--spark:#f59f00;--logo-glow:.35}
:host([data-theme="dark"]){${PF_DARK}}
@media (prefers-color-scheme: dark){:host(:not([data-theme="light"])){${PF_DARK}}}
`;
/* pMap's look for the parts pMap adds (header, link card, add buttons), and a few Primer Forge controls in pMap's style. */
const PF_PMAP_CSS = `
.pfbody{height:100%;display:flex;flex-direction:column;overflow:hidden;font-family:var(--font);transition:none}
.pfbody > .app{flex:1;min-height:0;height:auto}
.pfhead{position:relative;top:auto;z-index:2;display:flex;align-items:center;gap:12px;flex-wrap:wrap;flex:none;padding:6px 14px;background:var(--surface);border-bottom:1px solid var(--line);transition:none}
.pftitle{display:flex;align-items:center;gap:7px;font-family:var(--display);font-size:16px;font-weight:700;letter-spacing:-.01em;white-space:nowrap;color:var(--ink)}
.pftitle .logo-mark{width:31px;height:24px;flex:none}
.pftitle em{font-style:normal;color:var(--logo-steel)}
.pfhead .modes{gap:2px;padding:2px;border:0;border-radius:8px;background:var(--surface3)}
.pfhead .mode{padding:5px 13px;border-radius:6px;font-size:13px;color:var(--muted)}
.pfhead .mode:hover{color:var(--ink)}
.pfhead .mode.active{background:var(--surface);color:var(--ink);box-shadow:0 1px 2px rgba(0,0,0,.12)}
.pfsrc{flex:1 1 160px;min-width:0;font-size:12.5px;color:var(--muted);white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
.pfsrc b{color:var(--ink);font-weight:600}
.pfsrc .warn{color:var(--warn-ink)}
.pfhead .header-right{gap:6px}
.pfhead .icon-btn{height:30px;border-radius:7px;border-color:var(--line2);background:var(--surface);color:var(--ink2);font-size:13px}
.pfhead .icon-btn:hover{background:var(--surface2);border-color:var(--accent-line)}
.pfclose{display:inline-flex;align-items:center;gap:6px;height:30px;padding:0 12px;border:1px solid var(--line2);border-radius:7px;background:var(--surface);color:var(--ink2);cursor:pointer;font:inherit;font-size:13px;font-weight:600}
.pfclose:hover{background:var(--surface2);border-color:var(--accent-line)}
.pfclose span{font-size:17px;line-height:1;font-weight:400}
.btn.primary{background:var(--accent-strong);border-color:var(--accent-strong);color:var(--accent-ink)}
.btn.primary:hover{background:var(--accent-strong);filter:brightness(1.07)}
.dtab.on,.oa-pick .copy.on{background:var(--accent-strong);border-color:var(--accent-strong);color:var(--accent-ink)}
.pflink{border-color:var(--accent-line);background:color-mix(in srgb,var(--accent-soft) 60%,var(--surface))}
.pflink h3 .tag{text-transform:none}
.pflink h3 .tag.ok{color:var(--good-ink);border-color:currentColor}
.pflink h3 .tag.warn{color:var(--warn-ink);border-color:currentColor}
.pflink-body{font-size:12.5px;line-height:1.5;color:var(--ink2)}
.pflink-body p{margin:0 0 6px}
.pflink-body b{color:var(--ink);font-weight:600;overflow-wrap:anywhere}
.pflink-body .hint{color:var(--muted)}
.pflink .row{margin-top:4px}
.pflink .btn{width:auto}
.pftails{display:flex;align-items:center;gap:6px 10px;flex-wrap:wrap;margin:0 0 12px;padding:8px 12px;border:1px solid var(--line);border-radius:10px;background:var(--panel);font-size:12.5px;color:var(--muted)}
.pftails b{color:var(--ink);font-weight:600}
.pftails label{display:inline-flex;align-items:center;gap:5px;margin:0;font-size:12.5px;color:var(--muted)}
.pftails select,.pftails input{width:auto;padding:3px 6px;font-size:12px}
.pftails input{width:88px;font-family:var(--mono);text-transform:uppercase}
.pftails input::placeholder{text-transform:none}
.dtab:not(.on) .cnt{color:var(--ink2)}
.dtab.on .cnt{background:color-mix(in srgb,var(--ink) 22%,transparent)}
.pftails .hint{flex-basis:100%;font-size:11.5px}
.rchead .pf-add,.rchead .pf-show,.ck-head .pf-add,.ck-head .pf-show{flex:none}
.pf-add.done{color:var(--good-ink);border-color:currentColor;opacity:1}
.pf-in{display:inline-flex;align-items:center;font-size:11.5px;font-weight:600;color:var(--good-ink);border:1px solid currentColor;border-radius:999px;padding:1px 8px;white-space:nowrap}
.dir-tabs .pf-addall,.summary .pf-addall{margin-left:auto}
.summary .pf-addall + .btn.toolbar{margin-left:0}
td.pfacts{white-space:nowrap}
td.pfacts .copy{margin-left:4px}
/* the window: move by the title bar, resize by the corner, maximize */
.pfbody{position:relative}
.pfhead{cursor:move;user-select:none;-webkit-user-select:none}
:host(.max) .pfhead{cursor:default}
.pfhead button,.pfhead .modes{cursor:pointer}
.pfwin{display:inline-grid;place-items:center;width:30px;height:30px;padding:0;border:1px solid var(--line2);border-radius:7px;background:var(--surface);color:var(--ink2);cursor:pointer}
.pfwin:hover{background:var(--surface2);border-color:var(--accent-line)}
.pfwin svg{width:16px;height:16px;display:block}
.pfgrip{position:absolute;right:0;bottom:0;width:18px;height:18px;cursor:nwse-resize;z-index:60;touch-action:none;
  background:linear-gradient(135deg,transparent 0 52%,var(--line2) 52% 60%,transparent 60% 70%,var(--line2) 70% 78%,transparent 78%)}
:host(.max) .pfgrip{display:none}
/* the template map */
.pfmap{margin:0 0 16px;border:1px solid var(--line);border-radius:12px;background:var(--panel);padding:8px 12px 8px}
.pfmap-head{display:flex;align-items:center;gap:6px 10px;flex-wrap:wrap;font-size:12px;color:var(--muted)}
.pfmap-head > b{font-size:11px;letter-spacing:.9px;text-transform:uppercase;font-weight:700}
.pfmap-head .rng{color:var(--ink2)}
.pfmap-head .sp{flex:1}
.pfmap-head .seg{display:inline-flex;gap:2px;padding:2px;border-radius:7px;background:var(--surface3)}
.pfmap-head .seg button{border:0;background:transparent;padding:2px 9px;border-radius:5px;font:inherit;font-size:11.5px;color:var(--muted);cursor:pointer}
.pfmap-head .seg button.on{background:var(--surface);color:var(--ink);box-shadow:0 1px 2px rgba(0,0,0,.12)}
.pfmap-tog{margin-left:auto;border:0;background:transparent;color:var(--muted);cursor:pointer;font:inherit;font-size:12px;padding:2px 6px;border-radius:5px}
.pfmap-tog:hover{color:var(--ink);background:var(--surface2)}
.pfmap svg{display:block;margin-top:6px;overflow:hidden}
.pfmap .ft{cursor:pointer}
.pfmap .ft:hover path{filter:brightness(1.1)}
.pfmap-key{font-size:11px;color:var(--muted);margin-top:4px}
.pfmap.closed svg,.pfmap.closed .pfmap-key,.pfmap.closed .seg{display:none}
@media (max-width:880px){ .pfbody{overflow:auto} .pfbody > .app{flex:none} }
@media (max-width:560px){ .pftitle span{display:none} .pfsrc{flex-basis:100%;order:5} }
`;

const pf$ = id => PF.shadow ? PF.shadow.getElementById(id) : null;
function pfSaved() { const S = state.settings; if (!S.pf || typeof S.pf !== 'object') S.pf = {}; if (!S.pf.fields) S.pf.fields = {}; return S.pf; }

/* ---------- start ---------- */
function pfEngine() { return PF.api || (PF.failed ? null : pfStart()); }
function pfStart() {
  const t0 = performance.now();
  try {
    const host = document.createElement('div'); host.id = 'pfHost'; host.hidden = true;
    host.setAttribute('role', 'region'); host.setAttribute('aria-label', 'Primer Forge');
    ($('#app') || document.body).appendChild(host);
    const shadow = host.attachShadow({ mode: 'open' });
    shadow.innerHTML = `<style>${PF_TOKENS}${PF_CSS}${PF_PMAP_CSS}</style><div class="pfbody" data-mode="pcr">${PF_HTML.replace('%%HEADER%%', pfHeaderHTML())}</div>`;
    PF.host = host; PF.shadow = shadow; PF.root = shadow.querySelector('.pfbody');
    PF.api = pfBoot(shadow, PF.root, { isOpen: () => PF.open, version: PF_VERSION, after: pfAfter });
    pfSetup();
  } catch (err) {
    console.error('Primer Forge could not start:', err); PF.failed = true; PF.api = null;
    if (PF.host) PF.host.remove(); PF.host = PF.shadow = PF.root = null;
  }
  PF.bootMs = performance.now() - t0;
  return PF.api;
}
const PF_ICON = {
  moon: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M20 14.5A8 8 0 0 1 9.5 4a8 8 0 1 0 10.5 10.5z"/></svg>',
  sun: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" aria-hidden="true"><circle cx="12" cy="12" r="4"/><path d="M12 2.5v2M12 19.5v2M4.6 4.6 6 6M18 18l1.4 1.4M2.5 12h2M19.5 12h2M4.6 19.4 6 18M18 6l1.4-1.4"/></svg>',
  max: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round" aria-hidden="true"><rect x="4" y="4" width="16" height="16" rx="2"/></svg>',
  restore: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round" aria-hidden="true"><rect x="4" y="8" width="12" height="12" rx="2"/><path d="M8 8V6a2 2 0 0 1 2-2h8a2 2 0 0 1 2 2v8a2 2 0 0 1-2 2h-2"/></svg>'
};
function pfHeaderHTML(standalone) {
  return `<header class="pfhead">
    <div class="pftitle" title="Primer Forge ${esc(PF_VERSION)}: primer design and checking, built into pMap"><svg class="logo-mark" viewBox="2.5 5 38 29.5" aria-hidden="true"><use href="#pfMark"/></svg><span>Primer<em>Forge</em></span></div>
    <div class="modes" aria-label="Primer Forge tools">
      <button class="mode active" data-mode="pcr" title="Design PCR primer pairs">PCR Pairs</button>
      <button class="mode" data-mode="seq" title="Design primers to sequence a region">Sequencing</button>
      <button class="mode" data-mode="check" title="Score, rate and analyse oligos you already have">Oligo Check</button>
    </div>
    <div class="pfsrc" id="pfSrc">${standalone ? 'Runs offline in this browser tab' : ''}</div>
    <div class="header-right">
      <button class="pfwin" id="pfTheme" title="Switch between the light and the dark theme" aria-label="Switch between the light and the dark theme"></button>
      ${standalone ? '' : `<button class="pfwin" id="pfMax" title="Fill the window (or double-click the title bar)" aria-label="Fill the window">${PF_ICON.max}</button>`}
      <button class="icon-btn help-btn" id="helpBtn" title="How to use Primer Forge: every tab and setting explained">? Help</button>
      ${standalone ? '' : '<button class="pfclose" id="pfClose" title="Back to the map and sequence (Esc)"><span aria-hidden="true">×</span> Close</button>'}
    </div>
  </header>`;
}
function pfSetup() {
  const side = PF.shadow.querySelector('.sidebar');
  const card = document.createElement('section'); card.className = 'card pflink'; card.id = 'pfLink';
  card.innerHTML = `<h3>From pMap <span class="tag" id="pfLinkTag"></span></h3><div class="pflink-body" id="pfLinkBody"></div>
    <div class="row"><button id="pfReload" class="btn ghost" title="Send the file open in pMap, and its selection, to Primer Forge again">↻ Reload from pMap</button></div>`;
  side.prepend(card);
  // the settings you chose last time (the buffer is shared with the Primers tab)
  const F = pfSaved().fields;
  for (const id of PF_KEEP) { const el = pf$(id); if (!el || !(id in F)) continue; if (el.type === 'checkbox') el.checked = !!F[id]; else el.value = F[id]; }
  pfPushBuffer(); pfTheme();
  pf$('pfClose').addEventListener('click', () => pfClose(true));
  pf$('pfReload').addEventListener('click', () => pfOpen(PF.api.mode, { load: true }));
  pf$('pfTheme').addEventListener('click', () => toggleTheme());
  pf$('pfMax').addEventListener('click', () => pfToggleMax());
  pfWindowSetup();
  // the template map, above the results of every tab
  const map = document.createElement('section'); map.className = 'pfmap'; map.id = 'pfMap'; map.hidden = true;
  pf$('results').prepend(map);
  map.addEventListener('click', pfMapClick);
  if ('ResizeObserver' in window) new ResizeObserver(() => { if (PF.open && !map.hidden) { clearTimeout(PF.mapT); PF.mapT = setTimeout(pfDrawMap, 80); } }).observe(map);
  PF.shadow.addEventListener('mouseover', pfMapHover);
  PF.shadow.addEventListener('input', pfOnInput); PF.shadow.addEventListener('change', pfOnInput);
  PF.shadow.addEventListener('click', e => { const b = e.target.closest('.pf-add,.pf-show,.pf-addall'); if (b && !b.disabled) { e.preventDefault(); pfAction(b); } });
  // Esc in Primer Forge closes it (its own help, a pMap dialog and an open drop-down list close first); keys pressed in pMap behind it stay pMap's
  window.addEventListener('keydown', e => {
    if (!pfOwns(e) || e.key !== 'Escape' || e.defaultPrevented || PF.api.isHelpOpen() || !$('#modalback').hidden) return;
    e.preventDefault(); e.stopPropagation(); pfClose(true);
  }, true);
  window.addEventListener('resize', () => { if (PF.open) pfPlace(); });
  document.addEventListener('pointerdown', e => { if (PF.open) PF.lastInside = e.composedPath().includes(PF.host); }, true);
}
function pfTheme() {
  if (!PF.host) return; const t = state.settings.theme; if (t === 'light' || t === 'dark') PF.host.dataset.theme = t; else delete PF.host.dataset.theme;
  const b = pf$('pfTheme'); if (b) { const dark = isDarkTheme(); b.innerHTML = dark ? PF_ICON.sun : PF_ICON.moon; b.title = dark ? 'Switch to the light theme' : 'Switch to the dark theme'; }
}
// the key was pressed in Primer Forge: focus is inside it, or on nothing (a button that was just disabled) after you last clicked in it
const pfOwns = e => PF.open && !!PF.host && typeof e.composedPath === 'function' && (e.composedPath().includes(PF.host) || (PF.lastInside && (e.target === document.body || e.target === document.documentElement)));

/* ---------- the window ---------- */
function pfPlace() {
  const h = PF.host, S = pfSaved(), W = innerWidth, H = innerHeight;
  const top = Math.round($('.topbar')?.getBoundingClientRect().bottom || 52), bot = Math.round($('#status')?.getBoundingClientRect().height || 0);
  const max = PF.tmpMax || S.winMax || W < 760 || H < 480;
  h.classList.toggle('max', !!max);
  const mb = pf$('pfMax'); if (mb) { mb.innerHTML = max ? PF_ICON.restore : PF_ICON.max; mb.title = max ? 'Back to a window (or double-click the title bar)' : 'Fill the window (or double-click the title bar)'; mb.hidden = W < 760 || H < 480; }
  if (max) { Object.assign(h.style, { left: '0px', top: top + 'px', width: W + 'px', height: Math.max(200, H - top - bot) + 'px' }); return; }
  const g = S.win || {}, w = clamp(g.w || Math.min(1280, W - 48), 560, W - 8), hh = clamp(g.h || Math.min(880, H - top - 28), 380, H - 8);
  const x = clamp(g.x ?? Math.round((W - w) / 2), Math.min(0, W - w), Math.max(0, W - w)), y = clamp(g.y ?? top + 10, 0, Math.max(0, H - hh));
  Object.assign(h.style, { left: x + 'px', top: y + 'px', width: w + 'px', height: hh + 'px' });
}
function pfSaveGeom() { const r = PF.host.getBoundingClientRect(); pfSaved().win = { x: Math.round(r.left), y: Math.round(r.top), w: Math.round(r.width), h: Math.round(r.height) }; saveSettings(); }
function pfToggleMax() { const S = pfSaved(), was = PF.host.classList.contains('max'); PF.tmpMax = false; S.winMax = !was; saveSettings(); pfPlace(); }
function pfWindowSetup() {
  const head = PF.shadow.querySelector('.pfhead'), skip = t => t.closest('button,select,input,a,.modes,.pfsrc b');
  const drag = (el, onMove) => el.addEventListener('pointerdown', e => {
    if (e.button !== 0 || PF.host.classList.contains('max') || (el === head && skip(e.target))) return;
    e.preventDefault(); const r = PF.host.getBoundingClientRect(), x0 = e.clientX, y0 = e.clientY;
    try { el.setPointerCapture(e.pointerId); } catch (_) { }
    const mv = ev => onMove(r, ev.clientX - x0, ev.clientY - y0);
    const up = () => { el.removeEventListener('pointermove', mv); el.removeEventListener('pointerup', up); el.removeEventListener('pointercancel', up); pfSaveGeom(); };
    el.addEventListener('pointermove', mv); el.addEventListener('pointerup', up); el.addEventListener('pointercancel', up);
  });
  drag(head, (r, dx, dy) => { PF.host.style.left = clamp(r.left + dx, Math.min(0, innerWidth - r.width), Math.max(0, innerWidth - r.width)) + 'px'; PF.host.style.top = clamp(r.top + dy, 0, Math.max(0, innerHeight - r.height)) + 'px'; });
  head.addEventListener('dblclick', e => { if (!skip(e.target)) pfToggleMax(); });
  const grip = document.createElement('div'); grip.className = 'pfgrip'; grip.title = 'Drag to resize'; PF.root.appendChild(grip);
  drag(grip, (r, dx, dy) => { PF.host.style.width = clamp(r.width + dx, 560, innerWidth - r.left - 4) + 'px'; PF.host.style.height = clamp(r.height + dy, 380, innerHeight - r.top - 4) + 'px'; });
}

/* ---------- open and close ---------- */
// mode: 'pcr' | 'seq' | 'check' (or empty for the last one).
// opts: { load, sel, run, all (Oligo Check: every primer, not only those in the selection), analyze: primer id, standalone (no file: full size) }
function pfOpen(mode, opts = {}) {
  const api = pfEngine(); if (!api) return toast('Primer Forge could not start in this browser.', true);
  hideMenus(); $('#ctxmenu').hidden = true;
  const doc = activeDoc(), L = PF.link;
  mode = ['pcr', 'seq', 'check'].includes(mode) ? mode : (pfSaved().mode || api.mode);
  if (opts.standalone && !doc) {
    // on its own: a template that came from a file is cleared; one you pasted yourself stays
    if (L) { PF.link = null; pf$('seqInput').value = ''; api.updateStats(); }
    PF.tmpMax = !PF.open || PF.tmpMax;
  }
  // a plain "open" keeps what Primer Forge has, unless the file or its selection changed since it was sent
  // (a selection made by "Show on map" does not count as a change)
  const cur = pfSelOf(doc, opts.sel), selChanged = !!L && !pfSameSel(L.sel, cur) && !(PF.shownSel && pfSameSel(PF.shownSel, cur));
  const fresh = !!doc && (opts.load === true || (opts.load !== false && (!L || L.docId !== doc.id || selChanged || !pfSeqSame(L, doc))));
  if (fresh) { PF.shownSel = null; pfLoad(doc, mode, opts); }
  pfPushBuffer();
  const was = PF.open;
  PF.host.hidden = false; PF.open = true; PF.lastInside = true; document.body.classList.add('pf-open');   // shown before switching tabs, so each tab's scroll position comes back
  if (!was) pfPlace();
  api.switchMode(mode);
  let refilled = false;
  if (mode === 'check' && doc && (fresh || opts.run)) refilled = pfCheckPrefill(doc, !!opts.run, !!opts.all);
  pfLinkUI();
  if (mode === 'check' && refilled && !opts.run) opts = { ...opts, run: true };   // a new selection: check the primers in it straight away
  if (opts.run) setTimeout(() => {
    if (opts.analyze && doc) { const i = doc.primers.findIndex(p => p.id === opts.analyze); api.runCheck(Math.max(0, Math.min(i, 49)), null, true); }
    else api.run();
  }, 30);
  else setTimeout(() => pf$('runBtn')?.focus({ preventScroll: true }), 30);
}
function pfClose(refocus) {
  if (!PF.open) return;
  PF.open = false; PF.host.hidden = true; PF.tmpMax = false; document.body.classList.remove('pf-open'); pfSaveFields();
  hideMenus(); SV.key = ''; renderAll();
  if (refocus) $('#btnPF')?.focus({ preventScroll: true });
}
const pfIsOpen = () => PF.open;

/* ---------- the template: which part of which file, and where position 1 is ---------- */
function pfSelOf(doc, sel) { const s = sel || doc?._sel; return doc && s && s.len > 0 && s.len < doc.seq.length ? { start: s.start, len: s.len } : null; }
function pfSameSel(a, b) { return (!a && !b) || (!!a && !!b && a.start === b.start && a.len === b.len); }
function pfSlice(doc, off, len) { const n = doc.seq.length; return off + len <= n ? doc.seq.slice(off, off + len) : doc.seq.slice(off) + doc.seq.slice(0, off + len - n); }
function pfSeqSame(L, doc) { return !!L && !!doc && doc.seq.length === L.n && (!L.len || pfSlice(doc, L.off, L.len) === L.raw); }
function pfMakeLink(doc, sel, mode) {
  const n = doc.seq.length, circ = !!doc.circular, design = mode !== 'check';
  const L = { docId: doc.id, name: doc.name, n, circular: circ, sel, mode, off: 0, len: n, rotated: false, window: false, tooBig: false, raw: '', seq: '', text: '' };
  if (!n) L.len = 0;
  else if (design && n > PF_LIMIT) {
    if (!sel || sel.len > PF_LIMIT - 400) { L.tooBig = true; L.len = 0; }
    else {
      const pad = Math.min(10000, Math.floor((PF_LIMIT - sel.len) / 2));
      if (circ) { L.off = mod(sel.start - pad, n); L.len = sel.len + 2 * pad; }
      else { const a = Math.max(0, sel.start - pad), b = Math.min(n, sel.start + sel.len + pad); L.off = a; L.len = b - a; }
      L.window = true;
    }
  } else if (design && circ && sel) {
    // rotate a circular file when the selection crosses the origin or sits too close to it for primers to fit around it
    const p = PF.api.readParams(), need = Math.max(100, (mode === 'seq' ? p.lead + p.window : p.flank) + p.lenMax + 5), end = sel.start + sel.len;
    if (end > n || sel.start < need || n - end < need) { L.off = mod(sel.start - Math.floor((n - sel.len) / 2), n); L.rotated = L.off !== 0; }
  }
  if (L.len) {
    L.raw = pfSlice(doc, L.off, L.len);
    L.text = `>${doc.name.replace(/\s+/g, ' ')}${L.off ? ` (from base ${L.off + 1})` : ''}\n` + L.raw.replace(/.{1,80}/g, '$&\n');
    L.seq = PF.api.parseSequence(L.text).seq;
    if (sel) { const from = mod(sel.start - L.off, n) + 1; L.t = { from, to: from + sel.len - 1 }; }
  }
  return L;
}
function pfLoad(doc, mode, opts) {
  const api = PF.api, sel = pfSelOf(doc, opts.sel);
  const L = PF.link = doc ? pfMakeLink(doc, sel, mode) : null;
  if (L) pf$('seqInput').value = L.text;          // with no file open, whatever was pasted stays
  api.updateStats();
  const ws = pf$('wholeSeq');
  if (L && L.t) { pf$('tStart').value = L.t.from; pf$('tEnd').value = L.t.to; pf$('sStart').value = L.t.from; pf$('sEnd').value = L.t.to; ws.checked = false; }
  else if (L) { ws.checked = true; pf$('sStart').value = 1; pf$('sEnd').value = 0; }
  ws.dispatchEvent(new Event('change', { bubbles: true }));   // Primer Forge enables or disables the target boxes
  if (L) pf$('chkCircular').checked = L.circular && !L.window;
  api.updateStale();
}
/* Oligo Check: the file's primers (a 5′ tail that does not anneal in lowercase, which is how Primer Forge marks tails).
   With a selection, only the primers that bind inside it (all: every primer). They are still checked against the whole
   file, so binding elsewhere is found. Oligos you pasted yourself are only replaced when you ask for a check from pMap (force).
   Returns true when the list was filled in. */
function pfPrimersIn(doc, sel) {
  const n = doc.seq.length;
  return doc.primers.filter(p => primerSites(doc, p.seq).some(s => mod(s.start - sel.start, n) + s.len <= sel.len));
}
function pfCheckPrefill(doc, force, all) {
  const box = pf$('chkInput'); if (!doc.primers.length || (!force && box.value.trim() && box.value !== PF.prefill)) return false;
  const sel = !all && PF.link && PF.link.docId === doc.id ? PF.link.sel : null, list = sel ? pfPrimersIn(doc, sel) : doc.primers;
  PF.chk = { docId: doc.id, sel, n: list.length, total: doc.primers.length };
  box.value = PF.prefill = list.map(p => {
    const sites = primerSites(doc, p.seq), ann = sites.length ? Math.max(...sites.map(s => s.len)) : p.seq.length, t = p.seq.length - ann;
    return `>${p.name.replace(/\s+/g, ' ')}\n${p.seq.slice(0, t).toLowerCase()}${p.seq.slice(t).toUpperCase()}`;
  }).join('\n');
  if (PF.link && PF.link.docId === doc.id) pf$('chkCircular').checked = PF.link.circular && !PF.link.window;
  PF.api.updateStale(); if (PF.open) pfLinkUI();
  return true;
}

/* ---------- the "From pMap" card and the header line ---------- */
function pfLinkState() {
  const L = PF.link, doc = activeDoc();
  if (!L) return doc ? 'none' : 'nofile';
  const ld = state.docs.find(d => d.id === L.docId);
  if (!ld) return 'closed';
  if (doc && doc.id !== L.docId) return 'other';
  if (L.tooBig) return 'big';
  if (L.len && PF.api.parseSequence(pf$('seqInput').value).seq !== L.seq) return 'edited';
  if (!pfSeqSame(L, ld)) return 'changed';
  return 'linked';
}
function pfLinkUI() {
  if (!PF.api) return;
  const st = pfLinkState(), L = PF.link, doc = activeDoc(), B = s => `<b>${esc(s)}</b>`;
  const tags = { linked: ['linked', 'ok'], big: ['too long', 'warn'], edited: ['edited', 'warn'], changed: ['out of date', 'warn'], other: ['other file', 'warn'], closed: ['file closed', 'warn'], none: ['not sent', 'warn'], nofile: ['no file', 'warn'] };
  let body = '', src = '';
  if (st === 'linked') {
    const what = L.window ? `The file is longer than ${fmt(PF_LIMIT)} bp, so ${fmt(L.len)} bp around the selection were sent: position 1 here is base ${fmt(L.off + 1)} of the file.`
      : L.rotated ? `Sent rotated so that the selected region does not cross the origin: position 1 here is base ${fmt(L.off + 1)} of the file.`
      : 'The whole file is the template, so positions here are positions in the file.';
    const mode = PF.api.mode, here = L.off ? ` (${fmt(L.t.from)}–${fmt(L.t.to)} here)` : '', C = PF.chk && PF.chk.docId === L.docId ? PF.chk : null;
    const sel = mode === 'check'
      ? (C ? (C.sel ? `<p>Oligo Check: the ${C.n ? fmt(C.n) : 'no'} primer${C.n === 1 ? '' : 's'} of the file that bind${C.n === 1 ? 's' : ''} inside the selection ${pfRange(C.sel, L.n)} (of ${fmt(C.total)}), checked against the whole file. <button class="btn ghost" id="pfChkAll" style="padding:2px 8px;font-size:12px">Check all ${fmt(C.total)}</button></p>`
        : `<p>Oligo Check: all ${fmt(C.total)} primers of the file${L.sel ? ` (selection ${pfRange(L.sel, L.n)} ignored). <button class="btn ghost" id="pfChkSel" style="padding:2px 8px;font-size:12px">Only those in the selection</button>` : '. Select a region in pMap to check only the primers inside it.'}</p>`)
        : '<p class="hint">Select a region in pMap to check only the primers that bind inside it.</p>')
      : L.sel ? `<p>Selection ${pfRange(L.sel, L.n)} (${fmt(L.sel.len)} bp) is the ${mode === 'seq' ? 'region to sequence' : 'PCR target'}${here}.</p>`
      : `<p class="hint">Nothing was selected, so ${mode === 'seq' ? 'sequencing covers the whole sequence' : 'PCR uses the whole sequence'}. Select a region in pMap (or click a feature on the map) to aim at it.</p>`;
    const ld = state.docs.find(d => d.id === L.docId), now = pfSelOf(ld), moved = !pfSameSel(now, L.sel) && !(PF.shownSel && pfSameSel(PF.shownSel, now));
    const news = moved ? `<p class="newsel">${now ? `The selection in pMap is now ${pfRange(now, L.n)} (${fmt(now.len)} bp).` : 'Nothing is selected in pMap now.'} <button class="btn ghost" id="pfUseSel" style="padding:2px 8px;font-size:12px">${now ? 'Use it' : 'Use the whole sequence'}</button></p>` : '';
    body = `<p>${B(L.name)} · ${fmt(L.n)} bp · ${L.circular ? 'circular' : 'linear'}</p><p>${what}</p>${sel}${news}<p class="hint"><b>+ Add</b> on a result puts the primers into the file (pMap finds where they bind); <b>Show on map</b> selects them there.</p>`;
    src = `Template: ${B(L.name)}${L.window ? ' · window from base ' + fmt(L.off + 1) : L.rotated ? ' · rotated, starts at base ' + fmt(L.off + 1) : ''}${L.sel ? ' · selection ' + pfRange(L.sel, L.n) : ''}`;
  } else if (st === 'big') {
    body = `<p>${B(L.name)} is ${fmt(L.n)} bp. Primer Forge designs on up to ${fmt(PF_LIMIT)} bp at a time: select the region you want primers for in pMap, then click Reload. Oligo Check works on the whole file.</p>`;
    src = `<span class="warn">${esc(L.name)} is too long to design on: select a region in pMap</span>`;
  } else if (st === 'edited') {
    body = `<p>The template was changed here, so it no longer matches ${B(L.name)}. <b>+ Add</b> still works (primers find their own sites in the file) and <b>Show on map</b> searches the file for them. Click Reload to send the file again.</p>`;
    src = '<span class="warn">Template edited here</span>';
  } else if (st === 'changed') {
    body = `<p>${B(L.name)} was edited in pMap after it was sent here. Click Reload to send the current sequence.</p>`;
    src = `<span class="warn">${esc(L.name)} changed since it was sent</span>`;
  } else if (st === 'other') {
    body = `<p>The template is from ${B(L.name)}; the file open in pMap is now ${B(doc.name)}.</p>`;
    src = `Template: ${B(L.name)} <span class="warn">· pMap shows ${esc(doc.name)}</span>`;
  } else if (st === 'closed') {
    body = `<p>${B(L.name)} was closed in pMap.${doc ? '' : ' Paste a template below, or open a file in pMap and click Reload.'}</p>`;
    src = '<span class="warn">Template file closed</span>';
  } else {
    body = doc ? `<p>${B(doc.name)} has not been sent yet.</p>` : '<p>No file is open in pMap. Paste a template below, or open a file in pMap and click Reload.</p>';
    src = doc ? '' : 'No file open in pMap';
  }
  const tag = pf$('pfLinkTag'); tag.textContent = tags[st][0]; tag.className = 'tag ' + tags[st][1];
  pf$('pfLinkBody').innerHTML = body; pf$('pfSrc').innerHTML = src;
  const rb = pf$('pfReload'); rb.hidden = !doc; rb.textContent = st === 'other' || st === 'closed' ? `↻ Use ${doc ? doc.name : 'the open file'}` : '↻ Reload from pMap';
  rb.title = doc ? `Send ${doc.name}${pfSelOf(doc) ? ' and its selection' : ''} to Primer Forge` : '';
  const bt = (id, fn) => { const b = pf$(id); if (b) b.onclick = fn; };
  bt('pfUseSel', () => pfOpen(PF.api.mode, { load: true }));
  bt('pfChkAll', () => { const d = state.docs.find(x => x.id === PF.link?.docId); if (d && pfCheckPrefill(d, true, true)) PF.api.run(); });
  bt('pfChkSel', () => { const d = state.docs.find(x => x.id === PF.link?.docId); if (d && pfCheckPrefill(d, true, false)) PF.api.run(); });
  pfDrawMap();
}
function pfAfterRender() { if (PF.open) { clearTimeout(PF.uiT); PF.uiT = setTimeout(pfLinkUI, 60); } }

/* ---------- shared buffer conditions and remembered settings ---------- */
function pfPushBuffer() {
  if (!PF.api) return;
  const T = { ...TM_DEFAULTS, ...state.settings.tm }, set = (id, v) => { const el = pf$(id); if (el) el.value = v; };
  set('naConc', T.na); set('mgConc', T.mg); set('dntpConc', +(T.dntp / 4).toFixed(4)); set('primerConc', T.oligo); set('dmsoPct', T.dmso); set('fmdPct', T.fmd);
  const sm = pf$('saltMethod'); if (sm && [...sm.options].some(o => o.value === T.salt)) sm.value = T.salt;
}
function pfPullBuffer() {
  const T = state.settings.tm, num = (id, d) => { const v = parseFloat(pf$(id)?.value); return isFinite(v) ? v : d; };
  T.na = Math.max(0, num('naConc', 50)); T.mg = Math.max(0, num('mgConc', 0)); T.dntp = +(Math.max(0, num('dntpConc', 0)) * 4).toFixed(4);
  T.oligo = Math.max(0.001, num('primerConc', 500)); T.dmso = Math.max(0, num('dmsoPct', 0)); T.fmd = Math.max(0, num('fmdPct', 0)); T.salt = pf$('saltMethod')?.value || 'SL98';
  saveSettings();
}
function pfSaveFields() {
  if (!PF.api) return;
  const S = pfSaved(), F = S.fields;
  for (const id of PF_KEEP) { const el = pf$(id); if (el) F[id] = el.type === 'checkbox' ? el.checked : el.value; }
  S.mode = PF.api.mode; saveSettings();
}
function pfOnInput(e) {
  const id = e.target && e.target.id; if (!id) return;
  if (id in PF_BUFFER || id === 'presetSelect') pfPullBuffer();
  if (id === 'pfTailF' || id === 'pfTailR' || id === 'pfPad') { const S = pfSaved(); S.tailF = pf$('pfTailF')?.value || ''; S.tailR = pf$('pfTailR')?.value || ''; S.tailPad = cleanSeq(pf$('pfPad')?.value || ''); saveSettings(); return; }
  clearTimeout(PF.saveT); PF.saveT = setTimeout(() => { pfSaveFields(); if (id === 'seqInput') pfLinkUI(); }, 300);
}

/* ---------- results: Add to file, Show on map ---------- */
function pfAfter(kind, data) {
  try {
    if (kind === 'mode') { pfSaved().mode = data.mode; const doc = activeDoc(); if (data.mode === 'check' && doc && PF.link && PF.link.docId === doc.id) pfCheckPrefill(doc, false); if (PF.open) pfLinkUI(); return; }
    if (kind !== 'pcr' && kind !== 'seq' && kind !== 'check') return;
    const L = PF.link, tpl = kind === 'check' ? (data.check && data.check.T ? data.check.T.seq : '') : PF.api.template;
    PF.res[kind] = { L, linked: !!(L && L.seq && tpl === L.seq), data };
    pfDecorate(kind);
  } catch (err) { console.error('pMap could not add its buttons to the Primer Forge results:', err); }
}
function pfDocFor(R) { return (R && R.L && state.docs.find(d => d.id === R.L.docId)) || activeDoc(); }
// template positions → file positions, only while the file still holds exactly the sequence that was sent
function pfToFile(R, doc, t0, len) {
  const L = R && R.L;
  if (!L || !R.linked || L.docId !== doc.id || !pfSeqSame(L, doc)) return null;
  return { start: mod(L.off + t0, L.n), len };
}
const pfRange = (r, n) => `${fmt(r.start + 1)}–${fmt(mod(r.start + r.len - 1, n) + 1)}`;
function pfShort(name) { return name.length > 22 ? name.slice(0, 20) + '…' : name; }
function pfBase(doc) { return doc.name.replace(/\.(dna|gbk?|genbank|gbff|fasta|fas|fna|fa|embl|txt|seq)$/i, '').replace(/\s+/g, '_').slice(0, 12); }
function pfHas(doc, seq) { const s = seq.toUpperCase(); return doc.primers.some(p => p.seq.toUpperCase().endsWith(s)); }
function pfTails() {
  const S = pfSaved(), pad = cleanSeq(S.tailPad || '');
  const site = nm => { const z = ENZ_BY_NAME[nm]; return z ? pad + z.site + (/^Bs[am]/.test(z.name) ? 'A' : '') : pad; };
  return { F: site(S.tailF), R: site(S.tailR) };
}
function pfDecorate(kind) {
  const R = PF.res[kind], doc = pfDocFor(R), pane = PF.shadow.querySelector(`.pane[data-mode="${kind}"] .pane-body`); if (!pane) return;
  // without a file in pMap, "+ Add" makes a new pMap file from the template and adds the primers to it
  const has = seq => !!doc && pfHas(doc, seq), dn = doc ? esc(doc.name) : 'a new pMap file made from this template', nm = doc ? esc(pfShort(doc.name)) : 'a new pMap file made from this template';
  const toF = doc ? 'to file' : 'to a new file';
  const add = (k, i, extra = '', label = '+ Add ' + toF) => `<button class="btn toolbar pf-add" data-kind="${k}" data-i="${i}"${extra} title="Add to ${dn}">${label}</button>`;
  const show = (k, i, extra = '') => doc ? `<button class="btn toolbar pf-show" data-kind="${k}" data-i="${i}"${extra} title="Select on the map of ${dn}">Show on map</button>` : '';
  if (kind === 'pcr') {
    const S = pfSaved(), opt = v => PF_TAIL_ENZ.map(e => `<option value="${e}"${e === (v || '') ? ' selected' : ''}>${e || 'none'}</option>`).join('');
    pane.querySelector('.summary')?.insertAdjacentHTML('afterend', `<div class="pftails"><span><b>+ Add ${toF}</b> puts a pair into ${nm}, with these 5′ tails:</span>
      <label>F <select id="pfTailF">${opt(S.tailF)}</select></label><label>R <select id="pfTailR">${opt(S.tailR)}</select></label>
      <label>extra 5′ bases <input id="pfPad" value="${esc(S.tailPad || '')}" placeholder="e.g. GCGC" spellcheck="false" autocomplete="off"></label>
      <span class="hint">A restriction site plus a few extra bases lets the enzyme cut near the end of the product. BsaI and BsmBI get one spacer base.</span></div>`);
    pane.querySelectorAll('.rcard').forEach((card, i) => {
      const pr = R.data.pairs[i]; if (!pr) return; const cb = card.querySelector('.rchead .collapse-btn'); if (!cb) return;
      const inFile = has(pr.f.seq) && has(pr.r.seq);
      cb.insertAdjacentHTML('beforebegin', (inFile ? '<span class="pf-in">✓ in file</span>' : add('pcr', i)) + show('pcr', i));
    });
  } else if (kind === 'seq') {
    const res = R.data.res, all = res.fwd.length + res.rev.length;
    pane.querySelector('.dir-tabs')?.insertAdjacentHTML('beforeend', `<button class="btn toolbar pf-addall" data-kind="seq" title="Add every primer listed to ${dn}">+ Add all ${all} ${toF}</button>`);
    pane.querySelectorAll('.dir-tbl').forEach(tb => {
      const d = tb.dataset.dir, list = d === 'F' ? res.fwd : res.rev;
      tb.querySelectorAll('tbody tr[data-hl]').forEach((tr, k) => {
        const p = list[k], td = tr.lastElementChild; if (!p || !td) return; td.classList.add('pfacts');
        td.insertAdjacentHTML('beforeend', (has(p.seq) ? ' <span class="pf-in" title="Already in the file">✓</span>' : `<button class="copy pf-add" data-kind="seq" data-dir="${d}" data-i="${k}" title="Add this primer to ${dn}">+ Add</button>`)
          + (doc ? `<button class="copy pf-show" data-kind="seq" data-dir="${d}" data-i="${k}" title="Select it on the map">Show</button>` : ''));
      });
    });
  } else if (kind === 'check') {
    const C = R.data.check; if (!C || !C.results) return;
    const fresh = C.results.filter(r => !has(r.full)).length;
    if (fresh) pane.querySelector('.summary .spacer')?.insertAdjacentHTML('afterend', `<button class="btn toolbar pf-addall" data-kind="check" title="Add the oligos that are not in ${dn} yet">+ Add ${fresh} ${doc ? 'new to file' : 'to a new file'}</button>`);
    C.results.forEach(r => {
      const head = pane.querySelector(`#ck-${r.idx} .ck-head .spacer`); if (!head) return;
      head.insertAdjacentHTML('afterend', (has(r.full) ? '<span class="pf-in">✓ in file</span>' : add('check', r.idx, '', '+ Add')) + (r.main ? show('check', r.idx) : ''));
    });
  }
}
function pfAction(b) {
  const kind = b.dataset.kind, R = PF.res[kind]; if (!R) return;
  let doc = pfDocFor(R);
  if (!doc) { if (b.classList.contains('pf-show') || !(doc = pfNewDocFromTemplate())) return; }
  const i = +b.dataset.i, n = doc.seq.length, base = pfBase(doc), isAdd = b.classList.contains('pf-add'), done = () => { b.textContent = '✓ Added'; b.classList.add('done'); b.disabled = true; };
  if (kind === 'pcr') {
    const pr = R.data.pairs[i]; if (!pr) return;
    if (isAdd) {
      const t = pfTails(), fr = pfToFile(R, doc, pr.f.start, pr.f.len), rr = pfToFile(R, doc, pr.r.start, pr.r.len);
      const fPos = fr ? fr.start + 1 : pr.f.pos, rPos = rr ? mod(rr.start + rr.len - 1, n) + 1 : pr.r.end + 1;
      const note = `Primer Forge PCR pair #${i + 1}: ${pr.prod} bp product (without tails), Tm ${pr.f.tm.toFixed(1)} / ${pr.r.tm.toFixed(1)} °C`;
      if (pfAddPrimers(doc, [{ name: `${base}_F${fPos}`, seq: t.F + pr.f.seq, notes: note }, { name: `${base}_R${rPos}`, seq: t.R + pr.r.seq, notes: note }], `Added pair #${i + 1} to ${doc.name}`)) done();
    } else pfShow(doc, pfToFile(R, doc, pr.f.start, pr.r.end - pr.f.start + 1) || pfFind(doc, pr.f.seq, pr.r.seq), `Pair #${i + 1}: the ${fmt(pr.prod)} bp product is selected`);
  } else if (kind === 'seq') {
    const res = R.data.res, rows = b.classList.contains('pf-addall') ? res.fwd.concat(res.rev) : [(b.dataset.dir === 'F' ? res.fwd : res.rev)[i]].filter(Boolean);
    if (!rows.length) return;
    if (isAdd || b.classList.contains('pf-addall')) {
      const list = rows.map(p => { const fp = pfToFile(R, doc, p.start, p.len), three = fp ? (p.dir === 'F' ? mod(fp.start + fp.len - 1, n) : fp.start) + 1 : (p.dir === 'F' ? p.end : p.start) + 1;
        const rf = pfToFile(R, doc, p.covFrom, p.covTo - p.covFrom + 1), reads = rf ? pfRange(rf, n) : `${p.covFrom + 1}–${p.covTo + 1} of the template`;
        return { name: `${base}_seq${p.dir}${three}`, seq: p.seq, notes: `Primer Forge sequencing primer (${p.dir === 'F' ? 'forward' : 'reverse'}), Tm ${p.tm.toFixed(1)} °C, reads ≈ ${reads}` }; });
      const k = pfAddPrimers(doc, list, list.length > 1 ? `Added ${list.length} sequencing primers to ${doc.name}` : `Added ${list[0].name} to ${doc.name}`);
      if (k) { done(); if (b.classList.contains('pf-addall')) PF.shadow.querySelectorAll('.pane[data-mode="seq"] .pf-add').forEach(x => { x.textContent = '✓'; x.classList.add('done'); x.disabled = true; }); }
    } else { const p = rows[0]; pfShow(doc, pfToFile(R, doc, p.start, p.len) || pfFind(doc, p.seq), `${p.dir === 'F' ? 'Forward' : 'Reverse'} sequencing primer selected`); }
  } else if (kind === 'check') {
    const C = R.data.check, rs = b.classList.contains('pf-addall') ? C.results.filter(r => !pfHas(doc, r.full)) : C.results.filter(r => r.idx === i);
    if (!rs.length) return;
    if (isAdd || b.classList.contains('pf-addall')) {
      const k = pfAddPrimers(doc, rs.map(r => ({ name: r.name, seq: r.full, notes: `Checked in Primer Forge: score ${r.score} (${r.grade.label})` })), rs.length > 1 ? `Added ${rs.length} oligos to ${doc.name}` : `Added ${rs[0].name} to ${doc.name}`);
      if (k) done();
    } else { const r = rs[0], m = r.main; if (!m) return; pfShow(doc, pfToFile(R, doc, m.start - 1, m.end - m.start + 1) || pfFind(doc, r.full), `${r.name} is selected where it binds`); }
  }
}
function pfAddPrimers(doc, list, label) {
  const fresh = list.filter(p => !doc.primers.some(x => x.seq.toUpperCase() === cleanSeq(p.seq)));
  if (!fresh.length) { toast(`Already in ${doc.name}`); return 0; }
  pushUndo(doc, fresh.length > 1 ? 'Add primers' : 'Add primer');
  fresh.forEach(p => doc.primers.push(mkPrimer({ name: p.name, seq: cleanSeq(p.seq), notes: p.notes || '' })));
  bump(doc);
  if (doc === activeDoc()) { afterEdit(); toast(label, false, { label: 'Undo', fn: () => { if (activeDoc() === doc) doUndo(); } }); }
  else { doc.dirty = true; doc._mod = (doc._mod || 0) + 1; renderTabs(); scheduleAutosave(); toast(label); }
  return fresh.length;
}
// where primers bind in the file, when the template positions cannot be used (the template or the file changed)
function pfFind(doc, a, b) {
  if (b) { const r = simulatePCR(doc, { seq: a, name: 'F' }, { seq: b, name: 'R' }); return r ? r.region : null; }
  const s = primerSites(doc, a); return s.length ? { start: s[0].start, len: s[0].len } : null;
}
function pfShow(doc, region, label) {
  if (!region) return toast(`Not found in ${doc.name}: it does not bind there with its 3′ end.`, true);
  pfClose(false);
  if (doc !== activeDoc()) setActive(doc.id);
  PF.shownSel = { start: mod(region.start, doc.seq.length), len: region.len };
  setSel(doc, { start: region.start, len: region.len }, 'panel');
  toast(label, false, { label: 'Back to Primer Forge', fn: () => pfOpen(null, { load: false }) });
}

/* ---------- without a file: a new pMap file from the template ---------- */
function pfNewDocFromTemplate() {
  const P = PF.api.parseSequence(pf$('seqInput').value);
  if (P.seq.length < 20) { toast('Paste a template in Primer Forge first.', true); return null; }
  const name = (P.name || '').replace(/\s*\(from base \d+\)$/, '').trim() || 'Primer Forge template';
  const d = newDoc({ name, seq: P.seq, circular: !!pf$('chkCircular')?.checked });
  d._sel = { start: 0, len: 0 }; d.dirty = true; addDocs([d], true);
  // the template now comes from this file: results are linked to it (the text you pasted stays as it is)
  const L = pfMakeLink(d, null, PF.api.mode); PF.link = L;
  for (const k of ['pcr', 'seq', 'check']) { const R = PF.res[k]; if (!R) continue; const tpl = k === 'check' ? (R.data.check?.T?.seq || '') : PF.api.template; R.L = L; R.linked = tpl === L.seq; }
  PF.shadow.querySelectorAll('.pf-add,.pf-addall').forEach(x => { x.textContent = x.textContent.replace('to a new file', 'to file'); x.title = 'Add to ' + d.name; });
  PF.shadow.querySelectorAll('.pftails > span:first-child').forEach(x => { x.innerHTML = `<b>+ Add to file</b> puts a pair into ${esc(pfShort(d.name))}, with these 5′ tails:`; });
  toast(`Made ${d.name} (${fmt(d.seq.length)} bp, ${d.circular ? 'circular' : 'linear'}) from the template`);
  pfLinkUI();
  return d;
}

/* ---------- Primer Forge on its own, in a new browser tab ----------
   The page is built from the same code (Primer Forge's source and pMap's colours), so it needs nothing else. */
function pfBlock(css, start) { // a CSS rule from pMap's stylesheet, braces included
  const i = css.indexOf(start); if (i < 0) return '';
  let d = 0; for (let j = css.indexOf('{', i); j < css.length; j++) { if (css[j] === '{') d++; else if (css[j] === '}' && --d === 0) return css.slice(i, j + 1); }
  return '';
}
function pfStandaloneHTML() {
  const css = [...document.querySelectorAll('style')].map(x => x.textContent).find(t => t.includes('--surface')) || '';
  const tokens = [':root{', '@media (prefers-color-scheme: dark){ :root:not([data-theme="light"]){', ':root[data-theme="dark"]{'].map(k => pfBlock(css, k)).join('\n');
  const pfTok = PF_TOKENS.replace(/:host\(:not\(\[data-theme="light"\]\)\)/g, ':root:not([data-theme="light"]) .pfhost').replace(/:host\(\[data-theme="dark"\]\)/g, ':root[data-theme="dark"] .pfhost').replace(/:host\{/g, '.pfhost{');
  const t = state.settings.theme === 'light' || state.settings.theme === 'dark' ? state.settings.theme : '';
  pfSaveFields(); pfPushBuffer();   // the new tab starts with your settings and buffer conditions
  const init = {}; for (const id of [...PF_KEEP, ...Object.keys(PF_BUFFER)]) { const el = pf$(id); if (el) init[id] = el.type === 'checkbox' ? el.checked : el.value; }
  const boot = `
const PF_VERSION = ${JSON.stringify(PF_VERSION)};
${pfDocument.toString()}
${pfBoot.toString()}
const PF_ICON = ${JSON.stringify({ moon: PF_ICON.moon, sun: PF_ICON.sun })};
const pfApi = pfBoot(document, document.querySelector('.pfbody'), { isOpen: () => true, version: PF_VERSION, after() {} });
for (const [id, v] of Object.entries(${JSON.stringify(init)})) { const el = document.getElementById(id); if (el) { if (el.type === 'checkbox') el.checked = v; else el.value = v; } }
const themeBtn = document.getElementById('pfTheme'), html = document.documentElement;
const isDark = () => html.dataset.theme === 'dark' || (html.dataset.theme !== 'light' && matchMedia('(prefers-color-scheme: dark)').matches);
const showTheme = () => { themeBtn.innerHTML = isDark() ? PF_ICON.sun : PF_ICON.moon; themeBtn.title = isDark() ? 'Switch to the light theme' : 'Switch to the dark theme'; };
themeBtn.addEventListener('click', () => { html.dataset.theme = isDark() ? 'light' : 'dark'; showTheme(); });
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', showTheme); showTheme();
`.replace(/<\/script/gi, '<\\/script');
  return `<!DOCTYPE html><html lang="en"${t ? ` data-theme="${t}"` : ''}><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Primer Forge ${esc(PF_VERSION)}</title>
<style>${tokens}
html,body{height:100%;margin:0;background:var(--bg)}
.pfhost{height:100%}
${pfTok}${PF_CSS}${PF_PMAP_CSS}
.pfhead{cursor:default}</style></head>
<body><div class="pfhost"><div class="pfbody" data-mode="pcr">${PF_HTML.replace('%%HEADER%%', pfHeaderHTML(true))}</div></div>
<${'script'}>${boot}<\/script></body></html>`;   // split so that pMap's own script block is not ended here
}
function pfOpenTab() {
  if (!pfEngine()) return toast('Primer Forge could not start in this browser.', true);
  const url = URL.createObjectURL(new Blob([pfStandaloneHTML()], { type: 'text/html' }));
  const w = window.open(url, '_blank');
  if (!w) toast('The browser blocked the new tab. Allow pop-ups for this page, or use “Open Primer Forge” instead.', true);
  setTimeout(() => URL.revokeObjectURL(url), 60000);
}

/* ---------- the template map: the file's features and primers over the template ----------
   Shows the part around the selection (or the whole template). Hovering a result shades its stretch here too;
   clicking a feature selects it in pMap and aims Primer Forge at it. */
function pfMapDoc() {
  const L = PF.link, d = L && state.docs.find(x => x.id === L.docId);
  return d && L.len && pfSeqSame(L, d) && PF.api.parseSequence(pf$('seqInput').value).seq === L.seq ? d : null;
}
const pfWraps = L => L.circular && L.len === L.n;   // the whole circular file: the map may run across its end
function pfMapView() {
  const L = PF.link, T = L.len, S = pfSaved(), mode = PF.api.mode;
  if (!L.t || S.mapWhole) return [0, T];
  const p = PF.api.readParams(), sl = L.t.to - L.t.from + 1;
  const m = mode === 'check' ? Math.max(40, Math.round(sl * 0.05)) : Math.max(150, Math.round(sl * 0.15), (mode === 'seq' ? p.lead + p.window : p.flank) + p.lenMax + 40);
  const a = L.t.from - 1 - m, b = L.t.to + m;
  if (!pfWraps(L)) return [Math.max(0, a), Math.min(T, b)];
  return b - a >= T ? [0, T] : [a, b];
}
function pfDrawMap() {
  const box = pf$('pfMap'); if (!box) return;
  const doc = PF.api && pfMapDoc(); box.hidden = !doc; if (!doc || !PF.open) return;
  const L = PF.link, S = pfSaved(), mode = PF.api.mode, N = L.n, T = L.len, [a, b] = pfMapView();
  const W = Math.max(360, Math.round(box.clientWidth - 26)); if (!(box.clientWidth > 0)) return;
  const X0 = 6, X1 = W - 6, k = (X1 - X0) / Math.max(1, b - a), X = t => X0 + (t - a) * k;
  const fileRange = (u, v) => pfRange({ start: mod(L.off + u, N), len: v - u }, N);
  // pieces of a file stretch inside the view, in template coordinates; head flags: the real 5′/3′ ends are inside
  const shifts = pfWraps(L) ? [-N, 0, N] : [0, -N];
  const pieces = (s0, len) => { const out = [], t0 = mod(s0 - L.off, N); for (const sh of shifts) { const c = t0 + sh, u = Math.max(c, a), v = Math.min(c + len, b); if (v > u) out.push({ u, v, lo: u === c, hi: v === c + len }); } return out; };
  const tw = (txt, fz) => txt.length * fz * 0.58;
  const out = [];
  // features, packed in lanes; a name goes inside the arrow when it fits, otherwise after it
  const FH = 14, FG = 5, fz = 11, lanes = [], F = [], FI = [];
  doc.features.filter(f => f.visible !== false).forEach(f => pieces(f.start, f.len).forEach(pc => {
    const x0 = X(pc.u), x1 = Math.max(X(pc.v), x0 + 2), head = (f.strand === 1 && pc.hi) || (f.strand === -1 && pc.lo), tip = head ? Math.min(7, (x1 - x0) / 2) : 0;
    // the name: inside the arrow, else after it, else before it (at the right edge of the map)
    const w = tw(f.name, fz), inside = x1 - x0 - tip >= w + 8, after = !inside && x1 + 4 + w <= X1, before = !inside && !after && x0 - 4 - w >= X0;
    FI.push({ f, pc, x0, x1, tip, inside, after, before, beg: before ? x0 - 4 - w : x0, end: after ? x1 + 4 + w : x1 });
  }));
  FI.sort((p1, p2) => p1.beg - p2.beg).forEach(({ f, pc, x0, x1, tip, inside, after, before, beg, end }) => {
    let ln = lanes.findIndex(e => e + 6 <= beg), lab = true;
    if (ln < 0) { if (lanes.length < 7) { ln = lanes.length; lanes.push(-1e9); } else { ln = lanes.indexOf(Math.min(...lanes)); lab = false; } }   // too crowded: the name stays in the tooltip
    lanes[ln] = Math.max(lanes[ln], lab ? end : x1); F.push({ f, pc, x0, x1, tip, inside: inside && lab, after: after && lab, before: before && lab, ln });
  });
  const yR = 6 + lanes.length * (FH + FG) + (lanes.length ? 2 : 0);
  // primers of the file (in Oligo Check, those not being checked are faded)
  const checking = mode === 'check' ? new Set(PF.api.parseOligoList(pf$('chkInput').value).items.map(o => o.seq)) : null;
  const PH = 8, pz = 10, plan = [], P = [], PI = [];
  doc.primers.forEach(pr => primerSites(doc, pr.seq).forEach(st => pieces(st.start, st.len).forEach(pc => {
    const x0 = X(pc.u), x1 = Math.max(X(pc.v), x0 + 3), w = tw(pr.name, pz), after = x1 + 4 + w <= X1;
    PI.push({ pr, st, pc, x0, x1, after, beg: after ? x0 : x0 - 4 - w, end: after ? x1 + 4 + w : x1 });
  })));
  PI.sort((p1, p2) => p1.beg - p2.beg).forEach(({ pr, st, pc, x0, x1, after, beg, end }) => {
    let ln = plan.findIndex(e => e + 6 <= beg), lab = true;
    if (ln < 0) { if (plan.length < 6) { ln = plan.length; plan.push(-1e9); } else { ln = plan.indexOf(Math.min(...plan)); lab = false; } }
    plan[ln] = Math.max(plan[ln], lab ? end : x1); P.push({ pr, st, pc, x0, x1, ln, lab, after, dim: checking && !checking.has(pr.seq.toUpperCase()) });
  });
  const yP = yR + 26, H = yP + plan.length * 15 + 4;
  // the selection (PCR target, region to sequence, or the region whose primers are checked)
  if (L.t) for (const sh of pfWraps(L) ? [-T, 0, T] : [0]) { const u = Math.max(a, L.t.from - 1 + sh), v = Math.min(b, L.t.to + sh); if (v > u) {
    out.push(`<rect x="${X(u)}" y="0" width="${X(v) - X(u)}" height="${H}" style="fill:var(--amber)" opacity=".13"/><line x1="${X(u)}" x2="${X(u)}" y1="0" y2="${H}" style="stroke:var(--amber)" stroke-dasharray="3 3" opacity=".8"/><line x1="${X(v)}" x2="${X(v)}" y1="0" y2="${H}" style="stroke:var(--amber)" stroke-dasharray="3 3" opacity=".8"/>`); } }
  out.push('<g class="pfhl"></g>');
  F.forEach(({ f, pc, x0, x1, tip, inside, after, before, ln }) => {
    const y = 6 + ln * (FH + FG), fc = featColor(f), sc = featStroke(fc), ym = y + FH / 2;
    const d = tip && f.strand === 1 ? `M${x0},${y}H${x1 - tip}L${x1},${ym}L${x1 - tip},${y + FH}H${x0}Z` : tip && f.strand === -1 ? `M${x1},${y}H${x0 + tip}L${x0},${ym}L${x0 + tip},${y + FH}H${x1}Z` : `M${x0},${y}H${x1}V${y + FH}H${x0}Z`;
    const lab = inside ? `<text x="${(x0 + x1 + (f.strand === -1 ? tip : -tip)) / 2}" y="${ym}" font-size="${fz}" font-weight="600" fill="${textOn(fc)}" text-anchor="middle" dominant-baseline="central" pointer-events="none">${xmlEsc(f.name)}</text>`
      : after || before ? `<text x="${after ? x1 + 4 : x0 - 4}" y="${ym}" font-size="${fz}" style="fill:var(--ink2)" dominant-baseline="central"${before ? ' text-anchor="end"' : ''}>${xmlEsc(f.name)}</text>` : '';
    out.push(`<g class="ft" data-fid="${f.id}"><title>${xmlEsc(f.name)} · ${xmlEsc(f.type)} · ${pfRange(f, N)} (${fmt(f.len)} bp)${f.strand === 1 ? ' →' : f.strand === -1 ? ' ←' : ''}
Click to aim Primer Forge at it</title><path d="${d}" fill="${fc}" stroke="${sc.c}" stroke-width="${sc.w}" stroke-linejoin="round"/>${lab}</g>`);
  });
  // the backbone and a ruler in file positions (a dashed line where base 1 of the file is)
  out.push(`<line x1="${X(a)}" x2="${X(b)}" y1="${yR}" y2="${yR}" style="stroke:var(--ink2)" stroke-width="1.5"/>`);
  const step = niceStep((b - a) / Math.max(2, W / 95));
  for (let t = a; t < b; t++) {
    const fp = mod(L.off + t, N) + 1, x = X(t + 0.5);
    if (fp === 1 && t > a && L.circular) out.push(`<line x1="${x}" x2="${x}" y1="2" y2="${H - 2}" style="stroke:var(--muted)" stroke-dasharray="2 3"/><text x="${x + 3}" y="${yR + 16}" font-size="10" style="fill:var(--muted)">1</text>`);
    else if (fp % step === 0) out.push(`<line x1="${x}" x2="${x}" y1="${yR}" y2="${yR + 4}" style="stroke:var(--muted)"/><text x="${x}" y="${yR + 16}" font-size="10" text-anchor="middle" style="fill:var(--muted)">${fmt(fp)}</text>`);
  }
  P.forEach(({ pr, st, pc, x0, x1, ln, lab, after, dim }) => {
    const y = yP + ln * 15, col = pr.color || THEME.primer || '#4e9a74', fwd = st.strand === 1, head = fwd ? pc.hi : pc.lo, tip = head ? Math.min(5, (x1 - x0) / 2) : 0;
    const d = fwd ? `M${x0},${y}H${x1 - tip}L${x1},${y + PH / 2}L${x1 - tip},${y + PH}H${x0}Z` : `M${x1},${y}H${x0 + tip}L${x0},${y + PH / 2}L${x0 + tip},${y + PH}H${x1}Z`;
    out.push(`<g${dim ? ' opacity=".35"' : ''}><title>${xmlEsc(pr.name)} · ${pr.seq.length} nt · binds ${pfRange(st, N)} ${fwd ? '→' : '←'}${dim ? ' · not in this check' : ''}</title><path d="${d}" fill="${col}"/>${lab ? `<text x="${after ? x1 + 4 : x0 - 4}" y="${y + PH / 2}" font-size="${pz}" style="fill:var(--ink2)" dominant-baseline="central"${after ? '' : ' text-anchor="end"'}>${xmlEsc(pr.name)}</text>` : ''}</g>`);
  });
  const zoomed = !!L.t && !S.mapWhole, what = mode === 'check' ? 'region checked' : mode === 'seq' ? 'region to sequence' : 'PCR target';
  box.classList.toggle('closed', !!S.mapHidden);
  box.innerHTML = `<div class="pfmap-head"><b>Template map</b><span class="rng">${esc(pfShort(L.name))} · ${fileRange(a, b)}${zoomed ? '' : ` · ${fmt(T)} bp`}</span>
      <span class="sp"></span>${L.t ? `<span class="seg" role="group" aria-label="Map range"><button data-mz="sel" class="${zoomed ? 'on' : ''}">Around the selection</button><button data-mz="all" class="${zoomed ? '' : 'on'}">Whole template</button></span>` : ''}
      <button class="pfmap-tog" data-mz="tog" aria-expanded="${!S.mapHidden}" title="${S.mapHidden ? 'Show the map' : 'Hide the map'}">${S.mapHidden ? 'Show ▾' : 'Hide ▴'}</button></div>
    <svg width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="Map of the template with the features and primers of ${esc(L.name)}">${out.join('')}</svg>
    <div class="pfmap-key">${L.t ? `<span style="color:var(--amber)">▮</span> ${what} · ` : ''}features from ${esc(pfShort(L.name))} · primers of the file below the ruler${checking ? ' (faded: not in this check)' : ''} · hover a result to see where it lies · click a feature to aim at it</div>`;
  PF.mapGeo = { a, b, X, H, wrap: pfWraps(L) };
}
function pfMapClick(e) {
  const m = e.target.closest('[data-mz]'), S = pfSaved();
  if (m) { if (m.dataset.mz === 'tog') S.mapHidden = !S.mapHidden; else S.mapWhole = m.dataset.mz === 'all'; saveSettings(); pfDrawMap(); return; }
  const g = e.target.closest('.ft'); if (!g) return;
  const doc = state.docs.find(d => d.id === PF.link?.docId), f = doc?.features.find(x => x.id === g.dataset.fid); if (!f) return;
  if (doc !== activeDoc()) setActive(doc.id);
  setSel(doc, { start: f.start, len: f.len }, 'panel');
  pfOpen(PF.api.mode, { load: true });
}
let _pfHl = null;
function pfMapHover(e) {
  const el = e.target.closest ? e.target.closest('.pane [data-hl]') : null; if (el === _pfHl) return; _pfHl = el;
  const g = PF.shadow.querySelector('#pfMap .pfhl'), G = PF.mapGeo; if (!g || !G) return; g.innerHTML = '';
  const R = el && PF.res[PF.api.mode]; if (!el || !R || R.L !== PF.link || !R.linked) return;
  const [p, q] = el.dataset.hl.split('-').map(Number); if (!isFinite(p) || !isFinite(q)) return;
  const T = PF.link.len, segs = p <= q ? [[p - 1, q]] : [[p - 1, T], [0, q]], col = el.dataset.hlCol || 'var(--accent)';
  g.innerHTML = segs.flatMap(([u, v]) => (G.wrap ? [-T, 0, T] : [0]).map(sh => [u + sh, v + sh])).map(([u, v]) => { u = Math.max(u, G.a); v = Math.min(v, G.b); return v > u ? `<rect x="${G.X(u)}" y="0" width="${Math.max(2, G.X(v) - G.X(u))}" height="${G.H}" style="fill:${col}" opacity=".22"/>` : ''; }).join('');
}

/* Primer Forge's logo for pMap's own pages (the home screen), from the drawing in its HTML */
function pfMarkSVG() {
  const grab = re => (PF_HTML.match(re) || [''])[0];
  const fix = t => t.replace(/pfHot/g, 'pfHotP').replace(/pfGlow/g, 'pfGlowP').replace(/var\(--logo-steel\)/g, 'var(--muted)').replace(/var\(--hot-1\)/g, '#f0520f')
    .replace(/var\(--hot-2\)/g, '#f97f0a').replace(/var\(--hot-3\)/g, '#fbb432').replace(/var\(--spark\)/g, '#f59f00').replace(/var\(--logo-glow\)/g, '.4');
  const sym = PF_HTML.match(/<symbol id="pfMark"[^>]*>([\s\S]*?)<\/symbol>/);
  return sym ? `<svg viewBox="2.5 5 38 29.5" aria-hidden="true"><defs>${fix(grab(/<linearGradient id="pfHot"[\s\S]*?<\/linearGradient>/))}${fix(grab(/<filter id="pfGlow"[\s\S]*?<\/filter>/))}</defs>${fix(sym[1])}</svg>` : '';
}
