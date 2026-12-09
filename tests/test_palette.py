"""The Ctrl+K command palette, driven with the keyboard the way a person would."""
import re, sys
from helpers import *

R = Report("Command palette (Ctrl+K)")
pb_text = (DATA / "J01749.gb").read_text()
pb = re.sub(r"[^acgt]", "", pb_text.split("\nORIGIN", 1)[1].split("\n", 1)[1].split("//")[0]).upper()

with open_app() as (pg, errs):
    def is_open(): return pg.evaluate("() => !$('#modalback').hidden && $('#modal').classList.contains('palette')")
    def items(): return pg.evaluate("() => [...document.querySelectorAll('.pk-item')].map(e => ({ t: e.querySelector('.pk-t').textContent.trim(), g: e.querySelector('.pk-g').textContent, on: e.classList.contains('on'), keys: [...e.querySelectorAll('kbd')].map(k => k.textContent).join('+') }))")
    def titles(): return [i["t"] for i in items()]
    def openp(): pg.keyboard.press("Control+k"); pg.wait_for_timeout(120)
    def typeq(q): pg.fill("#pkQ", q); pg.wait_for_timeout(60)
    def sel(): return pg.evaluate("() => { const s = activeDoc()._sel; return s ? [s.start, s.len] : null }")
    def modal_text(): return pg.evaluate("() => $('#modal').innerText")

    # ---------- with nothing open ----------
    openp()
    R.check("Ctrl+K opens the palette with no file open", is_open())
    t0 = titles()
    R.check("it lists the commands that make sense now (Open files…), and hides those that need a file",
            any(x.startswith("Open files") for x in t0) and not any(x in t0 for x in ["Save", "Undo", "Reverse-complement the whole sequence"]), t0[:6])
    R.check("the first row is highlighted and the box has focus", items()[0]["on"] and pg.evaluate("() => document.activeElement.id") == "pkQ")
    pg.keyboard.press("Escape"); pg.wait_for_timeout(80)
    R.check("Esc closes it", not is_open())
    openp(); pg.keyboard.press("Control+k"); pg.wait_for_timeout(80)
    R.check("Ctrl+K again closes it", not is_open())

    # ---------- with a plasmid open ----------
    did = pg.evaluate("""([t, n]) => { const d = parseText(t, n).docs[0]; addDocs([d], true); return d.id; }""", [pb_text, "pBR322.gb"])
    pg.wait_for_timeout(200)
    openp()
    allt = titles()
    R.check("with a file open, Save and Undo appear", "Save" in allt and "Undo" in allt)
    R.check("'Delete selection…' is hidden while nothing is selected", "Delete selection…" not in allt)
    R.check("shortcut keys are shown as key caps", any(i["t"] == "Save" and i["keys"] == "Ctrl+S" for i in items()), [i for i in items() if i["t"] == "Save"])
    pg.keyboard.press("Escape")

    openp(); typeq("cloning")
    ti = titles()
    R.check("typing 'cloning' finds the cloning commands first", len(ti) >= 2 and all("loning" in x for x in ti[:2]), ti[:4])
    R.check("matched letters are highlighted", pg.locator(".pk-item.on mark").count() >= 1)
    pg.keyboard.press("Enter"); pg.wait_for_timeout(300)
    R.check("Enter on the first one opens the Cloning dialog (restriction–ligation tab)", pg.locator("#clTabs").count() == 1 and pg.evaluate("() => state.clo.tab") == "rl", modal_text()[:60])
    pg.keyboard.press("Escape"); pg.wait_for_timeout(100)

    openp(); typeq("golden gate"); pg.keyboard.press("Enter"); pg.wait_for_timeout(300)
    R.check("'golden gate' opens the Cloning dialog on the Golden Gate tab", pg.locator("#clTabs").count() == 1 and pg.evaluate("() => state.clo.tab") == "gg")
    pg.keyboard.press("Escape"); pg.wait_for_timeout(100)

    openp(); typeq("knockout"); pg.keyboard.press("Enter"); pg.wait_for_timeout(300)
    R.check("'knockout' (a hidden keyword) opens the allelic-exchange designer", pg.locator("#aeTabs").count() == 1 or "Allelic" in modal_text(), modal_text()[:80])
    pg.keyboard.press("Escape"); pg.wait_for_timeout(100)

    # fuzzy: letters in order
    openp(); typeq("dwnld gb")
    R.check("loose typing finds a command ('dwnld gb' → Download GenBank)", any("GenBank" in x for x in titles()), titles()[:3])
    typeq("zzzqqq")
    R.check("a query with no match says so", "Nothing matches" in modal_text() and not items())
    pg.keyboard.press("Enter"); pg.wait_for_timeout(100)
    R.check("Enter with no match does nothing (the palette stays open)", is_open())

    # moving
    typeq("")
    n = len(items())
    pg.keyboard.press("ArrowDown"); pg.keyboard.press("ArrowDown")
    R.check("arrow down moves the highlight", [i["on"] for i in items()].index(True) == 2)
    pg.keyboard.press("ArrowUp"); pg.keyboard.press("ArrowUp"); pg.keyboard.press("ArrowUp")
    R.check("arrow up from the first row wraps to the last", [i["on"] for i in items()].index(True) == n - 1)

    # positions, features, enzymes
    typeq("1234")
    R.check("a number offers 'Go to base 1,234'", titles()[0] == "Go to base 1,234", titles()[:2])
    pg.keyboard.press("Enter"); pg.wait_for_timeout(250)
    R.check("Enter puts the cursor at base 1,234 (position 1233, no selection)", sel() == [1233, 0], sel())

    f = pg.evaluate("() => { const f = activeDoc().features.find(x => x.type === 'CDS' && x.name); return { id: f.id, name: f.name, start: f.start, len: f.len } }")
    openp(); typeq(f["name"])
    ti = [i for i in items() if i["g"] == "Feature"]
    R.check("typing a feature name lists it under 'Feature' with its coordinates", any(i["t"].startswith(f["name"]) for i in ti), titles()[:4])
    pg.keyboard.press("Enter"); pg.wait_for_timeout(250)
    R.check("Enter selects exactly that feature", sel() == [f["start"], f["len"]], (sel(), f))

    sel_before = sel()
    pos_ecori = [m.start() for m in re.finditer("(?=GAATTC)", pb + pb[:5])]   # pBR322 has its single EcoRI site across the origin
    openp(); typeq("EcoRI")
    ti = items()
    R.check("typing an enzyme name offers to jump to its site", any(i["g"] == "Enzyme" and "EcoRI" in i["t"] for i in ti), titles()[:3])
    en = next(k for k, i in enumerate(ti) if i["g"] == "Enzyme" and i["t"].startswith("EcoRI"))
    for _ in range(en): pg.keyboard.press("ArrowDown")
    pg.keyboard.press("Enter"); pg.wait_for_timeout(250)
    R.check("Enter selects the EcoRI site (6 bases at the GAATTC)", len(pos_ecori) == 1 and sel() == [pos_ecori[0], 6], (sel(), pos_ecori))

    # commands that depend on a selection
    openp(); typeq("delete sel")
    R.check("with a selection, 'Delete selection…' appears", any(x.startswith("Delete selection") for x in titles()), titles()[:3])
    pg.keyboard.press("Escape")

    # recent
    openp(); typeq("zoom out"); pg.keyboard.press("Enter"); pg.wait_for_timeout(150)
    openp()
    first = items()[0]
    R.check("a command just used moves to the top and is marked Recent", first["t"] == "Zoom out" and first["g"] == "Recent", first)
    pg.keyboard.press("Escape")

    # the toolbar button and interplay with other dialogs
    pg.click("#btnPalette"); pg.wait_for_timeout(120)
    R.check("the toolbar button opens it too", is_open())
    pg.keyboard.press("Escape"); pg.wait_for_timeout(80)
    pg.click("#btnSettings"); pg.wait_for_timeout(150)
    pg.keyboard.press("Control+k"); pg.wait_for_timeout(120)
    R.check("Ctrl+K does nothing while another dialog is open (Settings stays)", not is_open() and "Settings" in modal_text()[:30], modal_text()[:40])
    pg.keyboard.press("Escape"); pg.wait_for_timeout(100)
    pg.focus("#quickFind"); pg.keyboard.press("Control+k"); pg.wait_for_timeout(120)
    R.check("Ctrl+K also works while typing in the quick-find box", is_open())
    pg.keyboard.press("Escape"); pg.wait_for_timeout(80)

    # a click on a row also runs it
    openp(); typeq("dark theme") if pg.evaluate("() => !isDarkTheme()") else typeq("light theme")
    th0 = pg.evaluate("() => isDarkTheme()")
    pg.locator(".pk-item").first.click(); pg.wait_for_timeout(200)
    R.check("clicking a row runs it (theme switched)", pg.evaluate("() => isDarkTheme()") != th0)

    # view commands
    for q, check in [("sequence only", "state.view === 'seq'"), ("map only", "state.view === 'map'"), ("side by side", "state.view === 'split'")]:
        openp(); typeq(q); pg.keyboard.press("Enter"); pg.wait_for_timeout(200)
        R.check(f"'{q}' switches the view", pg.evaluate("() => " + check))
    openp(); typeq("enzymes panel"); pg.keyboard.press("Enter"); pg.wait_for_timeout(200)
    R.check("'enzymes panel' opens the Enzymes tab", pg.evaluate("() => state.tab") == "enzymes")
    openp(); typeq("select everything"); pg.keyboard.press("Enter"); pg.wait_for_timeout(200)
    R.check("'select everything' selects the whole plasmid", sel() == [0, len(pb)], sel())

    # every command that can safely run in a headless page runs without a script error
    names = pg.evaluate("() => { window.__cmds = paletteCommands().filter(c => !['File'].includes(c.group)); return window.__cmds.map(c => c.id); }")   # one snapshot: running some of them changes what the list would be
    bad = []
    for cid in names:
        pg.evaluate("() => { if (!$('#modalback').hidden) closeModal(null); }")
        n_err = len(errs)
        # dialogs wait for the person, so the command is started but not awaited; a failure shows up as a thrown error or a rejected promise
        ok = pg.evaluate("""(id) => { const c = window.__cmds.find(x => x.id === id); if (!c) return 'missing'; window.__perr = null;
            try { const r = c.run(); if (r && r.catch) r.catch(e => { window.__perr = String(e); }); return 'ok'; } catch (e) { return String(e); } }""", cid)
        pg.wait_for_timeout(60)
        err = pg.evaluate("() => window.__perr")
        if ok != "ok" or err or len(errs) > n_err: bad.append((cid, ok if ok != "ok" else (err or errs[n_err:])))
    pg.evaluate("() => { while (!$('#modalback').hidden) closeModal(null); }")
    R.check(f"all {len(names)} non-file commands run without throwing", not bad, bad[:3])

    # the shortcut sheet and help mention it
    pg.evaluate("() => cheatSheet()"); pg.wait_for_timeout(150)
    R.check("the shortcut sheet lists Ctrl+K", "Command palette" in modal_text())
    pg.keyboard.press("Escape"); pg.wait_for_timeout(80)
    pg.evaluate("() => helpDialog()"); pg.wait_for_timeout(150)
    R.check("the help window lists Ctrl+K", "Command palette" in modal_text())
    pg.keyboard.press("Escape"); pg.wait_for_timeout(80)
    R.check("no script errors", not errs, errs[:3])

sys.exit(1 if R.done() else 0)
