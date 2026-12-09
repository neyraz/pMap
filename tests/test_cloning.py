"""Restriction-ligation and Golden Gate: every expected construct below is worked out here, in Python, from the enzyme rules
(where each enzyme cuts), independently of pMap's code."""
import random, re, sys
from helpers import *

R = Report("Restriction-ligation and Golden Gate cloning")
puc = (DATA / "L09137.gb").read_text(); pbr = (DATA / "J01749.gb").read_text()
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def seq_of(gb): return re.sub(r"[^acgt]", "", gb.split("\nORIGIN", 1)[1].split("\n", 1)[1].split("//")[0]).upper()
IIS = ["GGTCTC", "CGTCTC", "GAAGAC", "GCTCTTC"]
def randdna(n, seed):
    r = random.Random(seed); return "".join(r.choice("ACGT") for _ in range(n))
def cleandna(n, seed):
    # random sequence with no site of BsaI, BsmBI, BbsI or SapI on either strand (so no enzyme cuts it internally)
    while True:
        s = randdna(n, seed); seed += 1000
        if not any(x in s or rc(x) in s for x in IIS): return s
def same_circle(a, b):                 # equal as circular molecules (any rotation of the same strand)
    return len(a) == len(b) and a in b + b
pu, pb = seq_of(puc), seq_of(pbr)
# sites used below; none may occur inside the inserts
SITES = ["GAATTC", "AAGCTT", "GGATCC", "AGATCT", "CCCGGG", "GATATC", "GGTCTC", "GAGACC", "CGTCTC", "GAGACG", "GAAGAC", "GTCTTC", "GCTCTTC", "GAAGAGC"]
def clean(seq): return not any(s in seq for s in SITES)
ins = next(pb[i:i + 600] for i in range(100, 3000, 50) if clean(pb[i:i + 600]))
pcr = lambda l, r, core=ins, clamp="ATACAT": clamp + l + core + r + clamp[::-1]

RUN = """o => { const inputs = o.inputs.map(x => ({ ...x, doc: null, srcStart: 0 })); const r = ligJob(inputs, { mode: o.mode });
  return { issues: r.issues, diag: r.diag, products: r.products.map(p => ({ seq: p.seq, junctions: p.junctions.map(j => ({ seq: j.seq, kind: j.kind })), sites: p.sites, flips: p.order.map(x => x.flip) })) }; }"""

with open_app() as (pg, errs):
    run = lambda inputs, mode=None: pg.evaluate(RUN, {"inputs": inputs, "mode": mode})
    V = lambda enz, name="vector", seq=pu: {"name": name, "seq": seq, "circular": True, "enzymes": enz, "role": "vector"}
    I = lambda seq, enz, name="insert", circ=False: {"name": name, "seq": seq, "circular": circ, "enzymes": enz, "role": "insert"}

    # ---------- digestion: ends and overhangs ----------
    d = pg.evaluate("s => { const r = ligDigest(s, true, ['EcoRI', 'HindIII']); return r.frags.map(f => [f.Ls, f.Lk, f.Rs, f.Rk, f.body.length, f.size]); }", pu)
    R.check("pUC19 cut with EcoRI + HindIII: 51-bp stuffer and 2635-bp vector, 5′ overhangs AATT and AGCT", sorted(d) == sorted([["AATT", "5", "AGCT", "5", 47, 51], ["AGCT", "5", "AATT", "5", 2631, 2635]]), d)
    d = pg.evaluate("s => ligDigest(s, true, ['SmaI']).frags.map(f => [f.Ls, f.Lk, f.Rs, f.Rk, f.size])", pu)
    R.check("SmaI leaves blunt ends", d == [["", "0", "", "0", 2686]], d)
    d = pg.evaluate("s => ligDigest(s, true, ['KpnI']).frags.map(f => [f.Ls, f.Lk, f.Rs, f.Rk])", pu)
    R.check("KpnI (GGTAC^C) leaves a 3′ overhang GTAC", d == [["GTAC", "3", "GTAC", "3"]], d)

    # ---------- directional EcoRI + HindIII ----------
    e, h = pu.index("GAATTC"), pu.index("AAGCTT")
    P = pcr("GAATTC", "AAGCTT"); ei, hi = P.index("GAATTC"), P.index("AAGCTT")
    exp = pu[:e + 1] + P[ei + 1:hi + 1] + pu[h + 1:]
    r = run([V(["EcoRI", "HindIII"]), I(P, ["EcoRI", "HindIII"])])
    R.check("EcoRI + HindIII into pUC19: one product, sequence identical to the hand-derived construct (%d bp)" % len(exp), len(r["products"]) == 1 and same_circle(exp, r["products"][0]["seq"]), (len(r["products"]), r["issues"]))
    R.check("both enzyme sites are regenerated at the junctions", sorted(x["enz"] for x in r["products"][0]["sites"]["atJunction"]) == ["EcoRI", "HindIII"], r["products"][0]["sites"])
    # the insert given in the opposite orientation gives the same construct
    r2 = run([V(["EcoRI", "HindIII"]), I(rc(P), ["EcoRI", "HindIII"])])
    R.check("the same insert supplied as its reverse complement gives the same construct", len(r2["products"]) == 1 and same_circle(exp, r2["products"][0]["seq"]))

    # ---------- one enzyme: both orientations ----------
    P1 = pcr("GAATTC", "GAATTC"); a, b = P1.index("GAATTC"), P1.rindex("GAATTC")
    fwd = pu[:e + 1] + P1[a + 1:b + 1] + pu[e + 1:]; rev = pu[:e + 1] + rc(P1[a + 5:b + 5]) + pu[e + 1:]
    r = run([V(["EcoRI"]), I(P1, ["EcoRI"])]); got = [x["seq"] for x in r["products"]]
    R.check("EcoRI alone: two products, the insert in each orientation, both match the hand-derived sequences", len(got) == 2 and any(same_circle(fwd, g) for g in got) and any(same_circle(rev, g) for g in got), len(got))

    # ---------- compatible ends from different enzymes: BamHI vector, BglII insert ----------
    bm = pu.index("GGATCC"); PB = pcr("AGATCT", "AGATCT"); x, y = PB.index("AGATCT"), PB.rindex("AGATCT")
    f1 = pu[:bm + 1] + PB[x + 1:y + 1] + pu[bm + 1:]; f2 = pu[:bm + 1] + rc(PB[x + 5:y + 5]) + pu[bm + 1:]
    r = run([V(["BamHI"]), I(PB, ["BglII"])]); got = [p["seq"] for p in r["products"]]
    R.check("BamHI vector + BglII insert (GATC overhangs): both orientations, hand-derived sequences", len(got) == 2 and any(same_circle(f1, g) for g in got) and any(same_circle(f2, g) for g in got), len(got))
    R.check("hybrid junctions: neither BamHI nor BglII site is regenerated", all(not p["sites"]["atJunction"] for p in r["products"]), [p["sites"] for p in r["products"]][:1])

    # ---------- blunt ----------
    sm = pu.index("CCCGGG"); PE = pcr("GATATC", "GATATC"); u, w = PE.index("GATATC"), PE.rindex("GATATC")
    g1 = pu[:sm + 3] + PE[u + 3:w + 3] + pu[sm + 3:]; g2 = pu[:sm + 3] + rc(PE[u + 3:w + 3]) + pu[sm + 3:]
    r = run([V(["SmaI"]), I(PE, ["EcoRV"])]); got = [p["seq"] for p in r["products"]]
    R.check("SmaI vector + EcoRV insert (blunt): both orientations", len(got) == 2 and any(same_circle(g1, g) for g in got) and any(same_circle(g2, g) for g in got), len(got))

    # ---------- things that cannot work ----------
    r = run([V(["EcoRI"]), I(pcr("AAGCTT", "AAGCTT"), ["HindIII"])])
    R.check("EcoRI vector + HindIII insert: no product, and the message names the end that has no partner", not r["products"] and any("no other fragment has a matching end" in x for x in r["diag"]), r["diag"][:2])
    r = run([V(["EcoRI"]), I(ins, ["EcoRI"])])
    R.check("an insert without the enzyme's site is reported, and the result still has the usual shape (diag is a list)", any("has no site" in i["msg"] for i in r["issues"]) and isinstance(r["diag"], list), r["issues"])

    # ---------- Golden Gate ----------
    def gg_flank(enz, O1, core, O2, clamp="GCATCG"):
        site, spacer = {"BsaI": ("GGTCTC", 1), "BsmBI": ("CGTCTC", 1), "BbsI": ("GAAGAC", 2), "SapI": ("GCTCTTC", 1)}[enz]
        return clamp + site + "T" * spacer + O1 + core + O2 + "A" * spacer + rc(site) + clamp
    def gg_dest(enz, OA, OB, bb, drop):
        site, spacer = {"BsaI": ("GGTCTC", 1), "BsmBI": ("CGTCTC", 1), "BbsI": ("GAAGAC", 2), "SapI": ("GCTCTTC", 1)}[enz]
        return bb[:len(bb) // 2] + OA + "T" * spacer + rc(site) + drop + site + "A" * spacer + OB + bb[len(bb) // 2:]
    cores = [cleandna(350, 201), cleandna(420, 202), cleandna(280, 203)]
    GG = {"BsaI": ["AATG", "GCTT", "TACA", "CGAG"], "BsmBI": ["CACC", "TTGA", "ACGT"[:0] or "GGCA", "AGTC"], "BbsI": ["ACTA", "GTCC", "TTAG", "CCGA"], "SapI": ["ATG", "GCT", "TAC", "CGA"]}
    bb, drop = cleandna(900, 211), cleandna(300, 212)
    for enz, (OA, O1, O2, OB) in GG.items():
        ok_clean = all(clean(c) for c in cores) and clean(bb) and clean(drop)
        dest = gg_dest(enz, OA, OB, bb, drop)
        parts = [gg_flank(enz, OA, cores[0], O1), gg_flank(enz, O1, cores[1], O2), gg_flank(enz, O2, cores[2], OB)]
        exp = bb[len(bb) // 2:] + bb[:len(bb) // 2] + OA + cores[0] + O1 + cores[1] + O2 + cores[2] + OB
        ins_ = [V([enz], "destination", dest)] + [I(p, [enz], "part%d" % (i + 1)) for i, p in enumerate(parts)]
        r = run(ins_, 'gg'); got = [p["seq"] for p in r["products"]]
        R.check("%s: destination + 3 parts (%d-nt overhangs) gives one product equal to the hand-derived construct (%d bp)" % (enz, len(OA), len(exp)),
                len(got) == 1 and same_circle(exp, got[0]), (len(got), [i["msg"] for i in r["issues"]]))
        if got:
            R.check("%s: the junction overhangs are %s, and no %s site is left in the product" % (enz, "/".join([OA, O1, O2, OB]), enz),
                    sorted(j["seq"] for j in r["products"][0]["junctions"]) == sorted([OA, O1, O2, OB]) and r["products"][0]["sites"]["total"][enz] == 0, r["products"][0]["sites"]["total"])
    # order of the inputs does not matter
    enz = "BsaI"; OA, O1, O2, OB = GG[enz]; dest = gg_dest(enz, OA, OB, bb, drop)
    parts = [gg_flank(enz, OA, cores[0], O1), gg_flank(enz, O1, cores[1], O2), gg_flank(enz, O2, cores[2], OB)]
    exp = bb[len(bb) // 2:] + bb[:len(bb) // 2] + OA + cores[0] + O1 + cores[1] + O2 + cores[2] + OB
    sh = [parts[2], parts[0], parts[1]]
    r = run([V([enz], "destination", dest)] + [I(p, [enz], "p%d" % i) for i, p in enumerate(sh)], 'gg')
    R.check("BsaI: the parts listed in a different order give the same construct", len(r["products"]) == 1 and same_circle(exp, r["products"][0]["seq"]))
    # parts that come as circular donor plasmids (the part sits between two sites, in a backbone)
    donors = [cleandna(700, 220 + i) + p + cleandna(300, 230 + i) for i, p in enumerate(parts)]
    r = run([V([enz], "destination", dest)] + [I(d_, [enz], "donor%d" % i, True) for i, d_ in enumerate(donors)], 'gg')
    R.check("BsaI: parts supplied as circular donor plasmids (part + donor backbone): exactly one stable construct, equal to the hand-derived one", len(r["products"]) == 1 and same_circle(exp, r["products"][0]["seq"]), (len(r["products"]), [i["msg"] for i in r["issues"]]))
    # a part with an extra internal site is cut in two and cannot be used
    bad = parts[1][:200] + "GGTCTC" + parts[1][206:]
    r = run([V([enz], "destination", dest), I(parts[0], [enz], "p1"), I(bad, [enz], "p2 (internal site)"), I(parts[2], [enz], "p3")], 'gg')
    R.check("a part with an internal BsaI site: no product is made, and the warning says it has 3 sites", not r["products"] and any("3 BsaI sites" in i["msg"] for i in r["issues"]), [i["msg"] for i in r["issues"]])
    # duplicated overhang
    dup = [gg_flank(enz, OA, cores[0], O1), gg_flank(enz, O1, cores[1], O2), gg_flank(enz, O1, cores[2], OB)]
    r = run([V([enz], "destination", dest)] + [I(p, [enz], "p%d" % i) for i, p in enumerate(dup)], 'gg')
    R.check("two parts competing for the same overhang: no product, ends without a partner are named", not r["products"] and r["diag"], r["diag"][:2])

    # ---------- overhang rules ----------
    chk = lambda lst: pg.evaluate("l => ggOverhangCheck(l.map((oh, i) => ({ name: 'J' + (i + 1), oh })))", lst)
    R.check("a good set (AATG GCTT TACA CGAG) passes with no remarks", chk(["AATG", "GCTT", "TACA", "CGAG"]) == [], chk(["AATG", "GCTT", "TACA", "CGAG"]))
    R.check("a palindromic overhang (GCGC) is an error", any(x["level"] == "error" and "both strands" in x["msg"] for x in chk(["GCGC", "AATG"])))
    R.check("the same overhang twice is an error", any(x["level"] == "error" and "same overhang" in x["msg"] for x in chk(["AATG", "GCTT", "AATG"])))
    R.check("an overhang and the reverse complement of another (AATG / CATT) is an error", any(x["level"] == "error" and "reverse complement" in x["msg"] for x in chk(["AATG", "CATT"])))
    R.check("overhangs one base apart (AATG / AATC) get a warning", any(x["level"] == "warn" and "one base" in x["msg"] for x in chk(["AATG", "AATC"])))
    sug = pg.evaluate("() => ggSuggestOverhangs(9, 4, ['AATG', 'GCTT'])")
    R.check("suggested overhangs (9 for 4-nt, avoiding AATG and GCTT) pass every rule together with the fixed ones", len(sug) == 9 and chk(sug + ["AATG", "GCTT"]) == [], sug)

    # ---------- primers ----------
    tmpl = cores[1]
    for enz, (OA, O1, O2, OB) in GG.items():
        pr = pg.evaluate("o => ggPrimers(o.t, o.e, o.l, o.r, {})", {"t": tmpl, "e": enz, "l": O1, "r": O2})
        pcr_ = pr["fwd"]["tail"] + tmpl + rc(pr["rev"]["tail"])
        assert tmpl.startswith(pr["fwd"]["ann"]) and rc(pr["rev"]["ann"]) == tmpl[-len(pr["rev"]["ann"]):]
        f = pg.evaluate("o => ligDigest(o.s, false, [o.e]).frags.map(f => [f.body, f.Ls, f.Lk, f.Rs, f.Rk])", {"s": pcr_, "e": enz})
        mid = [x for x in f if len(x[0]) > 100]
        R.check("%s primers: cutting the PCR product releases the part with overhangs %s … %s" % (enz, O1, O2), len(mid) == 1 and mid[0] == [tmpl, O1, "5", O2, "5"], mid[:1] and [mid[0][1:], len(mid[0][0])])
    pr = pg.evaluate("o => rePrimers(o.t, 'EcoRI', 'HindIII', {})", {"t": tmpl}); pcr_ = pr["fwd"]["tail"] + tmpl + rc(pr["rev"]["tail"])
    f = pg.evaluate("s => ligDigest(s, false, ['EcoRI', 'HindIII']).frags.filter(f => f.body.length > 100).map(f => [f.Ls, f.Rs, f.left, f.right])", pcr_)
    R.check("restriction primers: the PCR product cut with EcoRI + HindIII gives AATT … AGCT ends", f == [["AATT", "AGCT", "EcoRI", "HindIII"]], f)
    R.check("no script errors", not errs, errs[:3])

sys.exit(1 if R.done() else 0)
