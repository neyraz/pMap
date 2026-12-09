"""The allelic-exchange dialog, driven the way a person would."""
import random, re, sys
from helpers import *

R = Report("Allelic-exchange dialog")
seq_of = lambda gb: re.sub(r"[^acgt]", "", gb.split("\nORIGIN", 1)[1].split("\n", 1)[1].split("//")[0]).upper()
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
G = seq_of((DATA / "J01749.gb").read_text()); PK = seq_of((DATA / "FJ437239.gb").read_text()); N = len(G)
sub = lambda s, a, n: (s + s)[a % len(s):a % len(s) + n]
c1, c2 = PK.index("GAATTC") + 1, PK.index("AAGCTT") + 1

with open_app() as (pg, errs):
    pg.evaluate("""([a, b]) => { const g = parseText(a, 'pBR322.gb').docs[0], v = parseText(b, 'pK18mobsacB.gb').docs[0]; addDocs([g, v], true); }""", [(DATA / "J01749.gb").read_text(), (DATA / "FJ437239.gb").read_text()])
    opened = lambda: pg.evaluate("() => { const d = activeDoc(); return { seq: d.seq, name: d.name, np: d.primers.length, circ: d.circular, feats: d.features.map(f => f.name) }; }")
    pg.click("#btnCloning"); pg.wait_for_selector("#clBody")
    R.check("the Cloning dialog has a third tab, Allelic exchange", pg.locator("#clTabs button").count() == 3 and "Allelic" in pg.locator("#clTabs button").nth(2).inner_text())
    pg.click("#clTabs button[data-tab=ae]"); pg.wait_for_selector("#aeBody")
    R.check("the allelic-exchange dialog opens; the vector with a pK18 name is chosen as vector, the other file as genome", pg.locator("[data-a=genomeId] option:checked").inner_text().startswith("pBR322") and pg.locator("[data-a=vecId] option:checked").inner_text().startswith("pK18mobsacB"))
    R.check("EcoRI and HindIII are preselected to open the vector", pg.locator("[data-a=e1]").input_value() == "EcoRI" and pg.locator("[data-a=e2]").input_value() == "HindIII")
    R.check("before a gene is chosen the result says so", "Choose the gene" in pg.locator("#aeOut").inner_text(), pg.locator("#aeOut").inner_text()[:100])
    pg.locator("[data-a=q]").fill("tet"); pg.locator("[data-a=q]").dispatch_event("change")
    n_opts = pg.locator("[data-t=id] option").count()
    R.check("filtering by name narrows the gene list (tet)", 1 < n_opts <= 6, n_opts)
    pg.select_option("[data-t=id]", label=pg.locator("[data-t=id] option", has_text="tet · CDS").first.inner_text())
    pg.locator("[data-a=armUp]").fill("500"); pg.locator("[data-a=armUp]").dispatch_event("change")
    pg.locator("[data-a=armDn]").fill("500"); pg.locator("[data-a=armDn]").dispatch_event("change")
    txt = pg.locator("#aeOut").inner_text()
    R.check("result shows the screening PCR sizes (wild type 2,475 bp, mutant 1,284 bp) and the checks", "2,475 bp" in txt and "1,284 bp" in txt and "Both screening primers lie outside the arms" in txt, txt[:200].replace("\n", " | "))
    R.check("four arm primers and two screening primers are listed", all(x in txt for x in ["tet_UP_F", "tet_UP_R", "tet_DN_F", "tet_DN_R", "tet_chkF", "tet_chkR"]))
    # the plasmid
    pg.click("footer button.primary"); pg.wait_for_timeout(400); o = opened()
    exp = PK[:c1] + sub(G, 85 - 500, 500) + sub(G, 1276, 500) + PK[c2:]
    R.check("“Open the suicide plasmid” opens the hand-derived construct (%d bp), named after the vector and the gene, with its 4 arm primers" % len(exp), o["seq"] == exp and o["np"] == 4 and "tet" in o["name"], (len(o["seq"]), o["name"], o["np"]))
    R.check("the arm features are marked on the plasmid", "tet_UP arm" in o["feats"] and "tet_DN arm" in o["feats"], o["feats"][-4:])
    # the mutant locus: reopen the dialog (it remembers the choices)
    pg.evaluate("() => setActive(state.docs.find(d => d.name === 'pBR322').id)")
    pg.click("#btnCloning"); pg.click("#clTabs button[data-tab=ae]"); pg.wait_for_selector("#aeBody")
    R.check("reopened dialog remembers the gene and the arms", "1,284 bp" in pg.locator("#aeOut").inner_text() and pg.locator("[data-a=armUp]").input_value() == "500")
    pg.click("footer button:has-text('Open the mutant locus')"); pg.wait_for_timeout(400); o = opened()
    R.check("“Open the mutant locus” opens a linear 1,284-bp file with the two screening primers", len(o["seq"]) == 1284 and not o["circ"] and o["np"] == 2, (len(o["seq"]), o["np"]))
    # replace mode with a pasted insert
    pg.evaluate("() => setActive(state.docs.find(d => d.name === 'pBR322').id)")
    pg.click("#btnCloning"); pg.click("#clTabs button[data-tab=ae]"); pg.wait_for_selector("#aeBody")
    pg.select_option("[data-a=mode]", "replace")
    ins = "".join(random.Random(5).choice("ACGT") for _ in range(240))
    pg.locator("[data-p=paste]").fill(ins); pg.locator("[data-p=paste]").dispatch_event("change")
    txt = pg.locator("#aeOut").inner_text()
    R.check("replace mode: the result mentions the 240 bp put in and the mutant size 1,284 + 240 = 1,524 bp", "240 bp put in" in txt and "1,524 bp" in txt, txt[:160].replace("\n", " | "))
    # in-frame button
    pg.select_option("[data-a=mode]", "delete"); pg.click("button[data-a=inframe]")
    R.check("“3 codons each end” fills 9 and 9 and the deleted part shrinks by 18 bp (1,191 → 1,173)", pg.locator("[data-a=keep5]").input_value() == "9" and pg.locator("[data-a=keep3]").input_value() == "9" and "1,173 bp removed" in pg.locator("#aeOut").inner_text(), pg.locator("#aeOut").inner_text()[:140].replace("\n", " | "))
    # back to the other tabs
    pg.click("#aeTabs button[data-tab=gg]"); pg.wait_for_selector("#clBody")
    R.check("the first tabs lead back to the cloning dialog", pg.locator("#clTabs button.on").inner_text().startswith("Golden"), pg.locator("#clTabs button.on").inner_text())
    R.check("no script errors", not errs, errs[:3])

sys.exit(1 if R.done() else 0)
