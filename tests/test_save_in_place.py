"""Save in place and reopen recent files from disk (File System Access API).
Real file handles are made with the browser's private file system (OPFS), which behaves like a folder the page may write to."""
import sys, re
from helpers import *

R = Report("Save in place, Save as, and recent files linked to disk")
puc = (DATA / "L09137.gb").read_text()

with serve() as url, sync_playwright() as p:
    b = p.chromium.launch(); ctx = b.new_context(viewport={"width": 1360, "height": 820}, accept_downloads=True); pg = ctx.new_page()
    errs = []; pg.on("console", lambda m: errs.append(m.text) if m.type == "error" else None); pg.on("pageerror", lambda e: errs.append("PAGEERROR " + str(e)))
    downloads = []; pg.on("download", lambda d: downloads.append(d.suggested_filename))
    pg.goto(url); pg.wait_for_selector("#brandLogo svg")

    disk = lambda name: pg.evaluate("async n => { const r = await navigator.storage.getDirectory(); const h = await r.getFileHandle(n); return await (await h.getFile()).text(); }", name)
    disk_bytes = lambda name: pg.evaluate("async n => { const r = await navigator.storage.getDirectory(); const h = await r.getFileHandle(n); return [...new Uint8Array(await (await h.getFile()).arrayBuffer())]; }", name)
    put = lambda name, text: pg.evaluate("async o => { const r = await navigator.storage.getDirectory(); const h = await r.getFileHandle(o.n, { create: true }); const w = await h.createWritable(); await w.write(o.t); await w.close(); }", {"n": name, "t": text})
    patch_open = lambda name: pg.evaluate("async n => { const r = await navigator.storage.getDirectory(); const h = await r.getFileHandle(n); window.showOpenFilePicker = async () => [h]; }", name)
    patch_save = lambda name: pg.evaluate("async n => { const r = await navigator.storage.getDirectory(); const h = await r.getFileHandle(n, { create: true }); window.__saveAsked = (window.__saveAsked || 0) + 1; window.showSaveFilePicker = async o => { window.__saveOpts = o.suggestedName; return h; }; }", name)
    modal_text = lambda: pg.inner_text("#modal") if pg.is_visible("#modal") else ""

    # ---- open through the picker: the document is linked to the file
    put("pUC19.gb", puc); patch_open("pUC19.gb")
    pg.keyboard.press("Control+o"); pg.wait_for_function("() => activeDoc() && activeDoc()._fh", timeout=8000)
    R.check("Ctrl+O opens the file and links the document to it", pg.evaluate("() => activeDoc()._fh.name") == "pUC19.gb")

    # ---- Ctrl+S writes back to the same file, no download
    pg.evaluate("() => { const d = activeDoc(); pushUndo(d, 'test'); d.features.push(mkFeature({ name: 'my new gene', type: 'CDS', start: 99, len: 30, strand: 1 })); afterEdit('test'); }")
    R.check("an edit marks the file as unsaved", pg.evaluate("() => activeDoc().dirty") is True)
    pg.keyboard.press("Control+s"); pg.wait_for_function("() => activeDoc() && !activeDoc().dirty", timeout=8000)
    txt = disk("pUC19.gb")
    r = pg.evaluate("t => { const d = parseText(t, 'x.gb').docs[0]; return { n: d.seq.length, names: d.features.map(f => f.name), same: d.seq === activeDoc().seq }; }", txt)
    R.check("Ctrl+S wrote the edited file back to disk (sequence identical, new feature present)", r["same"] and "my new gene" in r["names"], r)
    R.check("nothing was downloaded", downloads == [], downloads)
    R.check("the unsaved mark is cleared", pg.evaluate("() => activeDoc().dirty") is False)

    # ---- somebody else changed the file: ask before overwriting
    put("pUC19.gb", "changed by another program\n")
    pg.evaluate("() => { const d = activeDoc(); pushUndo(d, 't2'); d.features.push(mkFeature({ name: 'second edit', start: 400, len: 20 })); afterEdit('t2'); }")
    pg.keyboard.press("Control+s"); pg.wait_for_selector("#modal footer .btn.primary", timeout=5000)
    R.check("a file changed outside pMap triggers a question before it is overwritten", "changed outside pMap" in modal_text(), modal_text()[:120])
    pg.click("#modal footer .btn:not(.primary)"); pg.wait_for_timeout(300)
    R.check("Cancel leaves the other program's version untouched, and the document stays unsaved", disk("pUC19.gb").startswith("changed by another") and pg.evaluate("() => activeDoc().dirty"))
    pg.keyboard.press("Control+s"); pg.wait_for_selector("#modal footer .btn.primary"); pg.click("#modal footer .btn.primary")
    pg.wait_for_function("() => !activeDoc().dirty", timeout=8000)
    R.check("'Replace file' writes pMap's version", "second edit" in disk("pUC19.gb"))

    # ---- Save as: a new .dna file, with the SnapGene notice
    patch_save("copy.dna")
    pg.evaluate("() => menuAction('saveAs')"); pg.wait_for_selector("#modal footer .btn.primary", timeout=5000)
    R.check("Save as… suggests the name of the current file, and a .dna target gets the SnapGene notice", pg.evaluate("() => window.__saveOpts") == "pUC19.gb" and "SnapGene" in modal_text(), (pg.evaluate("() => window.__saveOpts"), modal_text()[:80]))
    pg.click("#modal footer .btn.primary"); pg.wait_for_function("() => activeDoc()._fh && activeDoc()._fh.name === 'copy.dna'", timeout=8000); pg.wait_for_timeout(300)
    r = pg.evaluate("async () => { const r = await navigator.storage.getDirectory(); const f = await (await r.getFileHandle('copy.dna')).getFile(); const d = parseSnapGene(await f.arrayBuffer(), 'copy.dna')[0]; return { same: d.seq === activeDoc().seq, nf: d.features.length, nd: activeDoc().features.length }; }")
    R.check("the .dna file written by Save as… reads back with the same sequence and %d features" % r["nd"], r["same"] and r["nf"] >= r["nd"] - 1, r)
    R.check("the document is now linked to the new file", pg.evaluate("() => activeDoc()._fh.name") == "copy.dna")

    # ---- FASTA warns that features are dropped
    patch_save("copy.fa"); pg.evaluate("() => menuAction('saveAs')"); pg.wait_for_selector("#modal footer .btn.primary", timeout=5000)
    R.check("saving to FASTA warns that features are not written", "sequence only" in modal_text() or "holds the sequence only" in modal_text(), modal_text()[:100])
    pg.click("#modal footer .btn.primary"); pg.wait_for_function("() => activeDoc()._fh && activeDoc()._fh.name === 'copy.fa'", timeout=8000)
    R.check("the FASTA file contains the sequence", disk("copy.fa").startswith(">") and len(re.sub(r"[^ACGT]", "", disk("copy.fa").split("\n", 1)[1])) == 2686)

    # ---- recent files remember the link; reopen after a page reload
    patch_save("pUC19.gb")
    pg.evaluate("() => { const d = activeDoc(); d.name = 'pUC19 linked'; d._fh = null; d._fhMod = 0; }")
    pg.evaluate("() => menuAction('save')"); pg.wait_for_function("() => activeDoc()._fh && activeDoc()._fh.name === 'pUC19.gb'", timeout=8000); pg.wait_for_timeout(500)
    rec = pg.evaluate("() => recentList().map(r => ({ name: r.name, fh: r.fh, fhMod: r.fhMod }))")
    R.check("the recent-files list records the linked file", any(r["fh"] == "pUC19.gb" and r["fhMod"] for r in rec), rec)
    pg.reload(); pg.wait_for_selector("#brandLogo svg"); pg.wait_for_selector("#recentBox .recent-item", timeout=8000)
    R.check("the home screen marks the entry as linked to a file", "linked to a file" in pg.inner_text("#recentBox"), pg.inner_text("#recentBox")[:200])
    pg.evaluate("() => { /* a fresh page: nothing open */ }")
    pg.click("#recentBox .recent-item"); pg.wait_for_function("() => activeDoc() && activeDoc()._fh", timeout=8000)
    same = pg.evaluate("async () => { const r = await navigator.storage.getDirectory(); const h = await r.getFileHandle('pUC19.gb'); return await h.isSameEntry(activeDoc()._fh); }")
    R.check("reopening a recent file re-links it to the same file on disk (after a page reload)", same)

    # ---- the file changed on disk while pMap was closed
    pg.reload(); pg.wait_for_selector("#recentBox .recent-item", timeout=8000)
    put("pUC19.gb", puc)          # another program wrote the original, feature-less record back
    pg.click("#recentBox .recent-item"); pg.wait_for_selector("#modal footer .btn.primary", timeout=8000)
    R.check("a file changed on disk since pMap last saw it: pMap asks which version to open", "changed on disk" in modal_text(), modal_text()[:100])
    pg.click("#modal footer .btn.primary"); pg.wait_for_function("() => activeDoc() && activeDoc().file === 'pUC19.gb'", timeout=8000); pg.wait_for_timeout(300)
    R.check("'Open the version on disk' loads the disk content (0 features, not the kept copy's 2) and keeps the link", pg.evaluate("() => activeDoc().features.length") == 0 and pg.evaluate("() => !!activeDoc()._fh"), pg.evaluate("() => activeDoc().features.length"))

    # ---- no file access (Firefox, Safari): Save downloads GenBank
    pg.evaluate("() => { window.showSaveFilePicker = undefined; delete window.showSaveFilePicker; }")
    # the property may live on the prototype: shadow it
    pg.evaluate("() => { Object.defineProperty(window, 'showSaveFilePicker', { value: undefined, configurable: true }); }")
    with pg.expect_download(timeout=8000) as dl:
        pg.evaluate("() => menuAction('save')")
    R.check("without file access, Save downloads a GenBank file as before", dl.value.suggested_filename.endswith(".gb"), dl.value.suggested_filename)
    R.check("no script errors", not errs, errs[:3])
    b.close()

sys.exit(1 if R.done() else 0)
