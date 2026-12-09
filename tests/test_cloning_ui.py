"""The cloning dialog, driven the way a person would: choose files, enzymes, parts; open the construct; compare with hand-derived sequences."""
import random, re, sys
from helpers import *

R = Report("Cloning dialog (restriction–ligation and Golden Gate)")
pu = re.sub(r"[^acgt]", "", (DATA / "L09137.gb").read_text().split("\nORIGIN", 1)[1].split("\n", 1)[1].split("//")[0]).upper()
pb = re.sub(r"[^acgt]", "", (DATA / "J01749.gb").read_text().split("\nORIGIN", 1)[1].split("\n", 1)[1].split("//")[0]).upper()
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
same_circle = lambda a, b: len(a) == len(b) and a in b + b
IIS = ["GGTCTC", "CGTCTC", "GAAGAC", "GCTCTTC"]
def cleandna(n, seed):
    while True:
        r = random.Random(seed); s = "".join(r.choice("ACGT") for _ in range(n)); seed += 1000
        if not any(x in s or rc(x) in s for x in IIS): return s
SITES = ["GAATTC", "AAGCTT"] + IIS + [rc(x) for x in IIS]
ins = next(pb[i:i + 600] for i in range(100, 3000, 50) if not any(s in pb[i:i + 600] for s in SITES))

with open_app() as (pg, errs):
    def load(text, name, sel=None):
        return pg.evaluate("""([t, n, sel]) => { const d = parseText(t, n).docs[0]; if (n.endsWith('.gb')) d.features = d.features; if (sel) d._sel = { start: sel[0], len: sel[1] }; addDocs([d], true); return d.id; }""", [text, name, sel])
    def setv(sel, v):                       # pick an option, or type and commit
        loc = pg.locator(sel).first
        if loc.evaluate("e => e.tagName") == "SELECT": loc.select_option(v)
        else: loc.fill(v); loc.dispatch_event("change")
    def opened(): return pg.evaluate("() => { const d = activeDoc(); return { seq: d.seq, circ: d.circular, name: d.name, nf: d.features.length, np: d.primers.length, primers: d.primers.map(p => p.seq), feats: d.features.map(f => [f.name, f.start, f.len, f.strand]) }; }")
    def feat(o, name):
        f = [x for x in o["feats"] if x[0] == name]
        return f[0] if f else None
    def text_of(o, name):                       # the construct's own bases under a feature
        f = feat(o, name); return o["seq"][f[1]:f[1] + f[2]] if f else None
    def go():
        pg.click("footer button.primary"); pg.wait_for_timeout(350)

    # ---------- restriction–ligation ----------
    vid = load((DATA / "L09137.gb").read_text(), "pUC19.gb")
    bid = load((DATA / "J01749.gb").read_text(), "pBR322.gb", [pb.index(ins), len(ins)])
    e, h = pu.index("GAATTC"), pu.index("AAGCTT")
    pg.evaluate("""([v, b, e, s]) => {
        const V = state.docs.find(x => x.id === v), B = state.docs.find(x => x.id === b);
        V.features.push(mkFeature({ name: 'vecA', type: 'misc_feature', start: 1500, len: 300, strand: 1 }), mkFeature({ name: 'spanner', type: 'misc_feature', start: e - 20, len: 60, strand: 1 }));
        B.features.push(mkFeature({ name: 'insF', type: 'misc_feature', start: s + 100, len: 120, strand: 1 })); }""", [vid, bid, e, pb.index(ins)])
    pg.evaluate("id => setActive(id)", vid)
    pg.click("#btnCloning"); pg.wait_for_selector("#clBody")
    R.check("the Cloning button opens the dialog with its three tabs (restriction–ligation, Golden Gate, allelic exchange)", pg.locator("#clTabs button").count() == 3)
    setv("[data-r=e1]", "EcoRI"); setv("[data-r=e2]", "HindIII")
    setv("[data-i=src]", "paste"); setv("[data-i=paste]", "ATACAT" + "GAATTC" + ins + "AAGCTT" + "ATACAT")
    txt = pg.locator("#clOut").inner_text()
    R.check("pasted insert with EcoRI/HindIII ends: one construct, and the pieces list shows the 51-bp stuffer left out", "1 possible construct" in txt and "2,635 bp" in txt.replace(" ", ","), txt[:160].replace("\n", " | "))
    exp = pu[:e + 1] + "AATTC" + ins + "A" + pu[h + 1:]
    txt_rl = pg.locator("#clOut").inner_text()
    go(); o = opened()
    R.check("“Open the construct” opens a circular document equal to the hand-derived construct (%d bp)" % len(exp), o["circ"] and same_circle(exp, o["seq"]), (len(o["seq"]), o["nf"]))
    R.check("vector feature vecA (bases 1500–1800) is carried over and sits on the same bases in the construct", text_of(o, "vecA") == pu[1500:1800], feat(o, "vecA"))
    R.check("a vector feature that straddles the cut (spanner) is not carried over as if it were intact", feat(o, "spanner") is None)
    R.check("the dialog says which vector feature was cut through (spanner)", "Cut through" in txt_rl and "spanner" in txt_rl, txt_rl[-260:].replace("\n", " | "))
    R.check("the pasted insert is marked as a feature named after it", any(x[0].startswith("pasted") for x in o["feats"]), [x[0] for x in o["feats"]])

    # same, but the insert is a selection of an open file and the sites are added by PCR
    pg.evaluate("id => setActive(id)", vid); pg.click("#btnCloning"); pg.wait_for_selector("#clBody")
    setv("[data-r=e1]", "EcoRI"); setv("[data-r=e2]", "HindIII")
    setv("[data-i=src]", bid); setv("[data-i=part]", "sel")
    txt = pg.locator("#clOut").inner_text()
    R.check("a selection of pBR322 without the sites: reported as having no site", "no site" in txt or "no EcoRI" in txt or "Problem" in txt, txt[:140].replace("\n", " | "))
    pg.check("[data-i=pcr]")
    setv("[data-i=e1]", "EcoRI"); setv("[data-i=e2]", "HindIII")
    txt = pg.locator("#clOut").inner_text()
    R.check("with “add the sites by PCR”: one construct and two primers listed", "1 possible construct" in txt and "_EcoRI_F" in txt and "_HindIII_R" in txt, txt[:100].replace("\n", " | "))
    go(); o = opened()
    exp = pu[:e + 1] + "AATTC" + ins + "A" + pu[h + 1:]
    R.check("the PCR route gives the hand-derived construct, with the two primers stored in it", same_circle(exp, o["seq"]) and o["np"] == 2, (len(o["seq"]), len(exp), o["np"]))
    fwd = o["primers"][0]; R.check("forward primer = 5′ extra bases + GAATTC + the first bases of the insert", fwd.startswith("ATACATGAATTC" + ins[:16]), fwd)
    R.check("the insert's own feature (insF) travels through the PCR route and sits on the same bases", text_of(o, "insF") == ins[100:220] and feat(o, "insF")[3] == 1, feat(o, "insF"))
    rev = o["primers"][1]; R.check("reverse primer = 5′ extra bases + GAAGCTT-site reverse complement + reverse complement of the insert end", rev.startswith("ATACAT" + rc("AAGCTT") + rc(ins)[:16]), rev)

    # one enzyme: both orientations are offered, and the insert's feature follows its strand
    pg.evaluate("id => setActive(id)", vid); pg.click("#btnCloning"); pg.wait_for_selector("#clBody")
    setv("[data-r=e1]", "EcoRI"); setv("[data-r=e2]", ""); setv("[data-i=src]", bid); setv("[data-i=part]", "sel")
    if not pg.locator("[data-i=pcr]").is_checked(): pg.check("[data-i=pcr]")
    setv("[data-i=e1]", ""); setv("[data-i=e2]", "")
    txt = pg.locator("#clOut").inner_text()
    R.check("EcoRI alone with PCR-added sites: two constructs (forward and reverse insert)", "2 possible constructs" in txt and "forward" in txt and "reverse" in txt, txt[:60].replace("\n", " | "))
    fw = pu[:e + 1] + "AATTC" + ins + "G" + pu[e + 1:]; rv = pu[:e + 1] + "AATTC" + rc(ins) + "G" + pu[e + 1:]
    rows = pg.locator("[data-prod]"); kinds = [rows.nth(i).inner_text() for i in range(rows.count())]
    ifwd = next(i for i, k in enumerate(kinds) if "forward" in k); irev = next(i for i, k in enumerate(kinds) if "reverse" in k)
    pg.locator("[data-prod]").nth(irev).click(); go(); o = opened()
    R.check("the reverse construct equals the hand-derived one, and insF is on the opposite strand over the reverse complement of its bases", same_circle(rv, o["seq"]) and feat(o, "insF") and feat(o, "insF")[3] == -1 and text_of(o, "insF") == rc(ins[100:220]), (feat(o, "insF"),))
    pg.evaluate("id => setActive(id)", vid); pg.click("#btnCloning"); pg.wait_for_selector("#clBody")
    pg.locator("[data-prod]").nth(ifwd).click(); go(); o = opened()
    R.check("the forward construct equals the hand-derived one, with insF on the forward strand", same_circle(fw, o["seq"]) and feat(o, "insF")[3] == 1 and text_of(o, "insF") == ins[100:220], (feat(o, "insF"),))

    # ---------- Golden Gate ----------
    cores = [cleandna(350, 301), cleandna(420, 302)]
    bb, drop = cleandna(900, 311), cleandna(300, 312)
    site, OA, OB = "GGTCTC", "AATG", "CGAG"
    dest = bb[:450] + OA + "T" + rc(site) + drop + site + "A" + OB + bb[450:]
    did = load(">dest circular\n" + dest, "dest.fa"); pg.evaluate("id => { const d = state.docs.find(x => x.id === id); d.circular = true; }", did)
    t1 = load(">t1\n" + cores[0], "t1.fa"); t2 = load(">t2\n" + cores[1], "t2.fa")
    pg.evaluate("id => setActive(id)", did); pg.click("#btnCloning"); pg.wait_for_selector("#clBody")
    pg.click("#clTabs button[data-tab=gg]")
    R.check("Golden Gate tab: BsaI is preselected and the backbone gives the two outer overhangs", pg.locator("[data-g=enz]").input_value() == "BsaI" and OA in pg.locator("#clOut").inner_text() and OB in pg.locator("#clOut").inner_text(), pg.locator("#clOut").inner_text()[:120].replace("\n", " | "))
    dm = pg.evaluate("([a, b, c]) => [cloDefMode({ src: a, part: 'all' }), cloDefMode({ src: b, part: 'all' }), cloDefMode({ src: c, part: 'sel' })]", [vid, t1, bid])
    R.check("default part mode: a whole circular plasmid is 'ready' (donor), a linear file or a selection is 'primers'", dm == ["ready", "primers", "primers"], dm)
    # two parts from open files; primers designed
    setv("[data-part='0'] [data-p=src]", t1)
    pg.click("#clAdd"); setv("[data-part='1'] [data-p=src]", t2)
    res = pg.evaluate("() => { const r = cloRunGG(state.clo); return { J: r.J, n: r.job.products.length, check: r.check, bad: r.bad, primers: r.primers.map(p => p.seq), seq: r.job.products[0] && r.job.products[0].seq }; }")
    J = res["J"]; exp = bb[450:] + bb[:450] + OA + cores[0] + J[1] + cores[1] + OB
    R.check("two parts with primers: overhangs are [%s]; the middle one is suggested and passes the rules" % ", ".join(J), J[0] == OA and J[2] == OB and len(J[1]) == 4 and not res["check"] and not res["bad"], res["check"])
    R.check("one stable construct, equal to the hand-derived sequence (%d bp)" % len(exp), res["n"] == 1 and same_circle(exp, res["seq"]), (res["n"], len(exp)))
    txt = pg.locator("#clOut").inner_text()
    R.check("the page lists four primers (F and R for each part)", all(x in txt for x in ["t1_BsaI_F", "t1_BsaI_R", "t2_BsaI_F", "t2_BsaI_R"]))
    go(); o = opened()
    R.check("opened construct matches; it has 4 primers and the 3 overhangs are annotated", same_circle(exp, o["seq"]) and o["np"] == 4 and pg.evaluate("() => activeDoc().features.filter(f => /overhang/.test(f.name)).length") == 3, (o["np"],))
    # the user types an overhang for the middle junction
    pg.evaluate("id => setActive(id)", did); pg.click("#btnCloning"); pg.wait_for_selector("#clBody"); pg.click("#clTabs button[data-tab=gg]")
    setv("[data-j='1']", "gcat")
    res = pg.evaluate("() => { const r = cloRunGG(state.clo); return { J: r.J, n: r.job.products.length, seq: r.job.products[0] && r.job.products[0].seq }; }")
    exp = bb[450:] + bb[:450] + OA + cores[0] + "GCAT" + cores[1] + OB
    R.check("a typed overhang (lower case accepted) is used", res["J"][1] == "GCAT" and same_circle(exp, res["seq"]), res["J"])
    setv("[data-j='1']", "AATG")
    txt = pg.locator("#clOut").inner_text()
    R.check("typing an overhang already used (AATG) shows a problem", "same overhang AATG" in txt, txt[txt.find("Problem") - 5: txt.find("Problem") + 120].replace("\n", " | "))
    # enzyme switch: BsmBI on a BsaI destination
    setv("[data-g=enz]", "BsmBI")
    txt = pg.locator("#clOut").inner_text()
    R.check("switching to BsmBI on a BsaI destination: told the destination has no BsmBI site", "no BsmBI site" in txt, txt[:150].replace("\n", " | "))
    R.check("no script errors", not errs, errs[:3])

sys.exit(1 if R.done() else 0)
