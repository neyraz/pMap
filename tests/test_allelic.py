"""Allelic-exchange designer. pBR322 plays the genome (tet is on the + strand, bla on the - strand) and the real pK18mobsacB record (FJ437239) the vector.
Every expected sequence is computed here in Python; the primer tails are checked by a small Gibson simulation that joins the PCR products by their overlaps."""
import random, re, sys, os, time
from helpers import *

R = Report("Allelic-exchange designer")
seq_of = lambda gb: re.sub(r"[^acgt]", "", gb.split("\nORIGIN", 1)[1].split("\n", 1)[1].split("//")[0]).upper()
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
G = seq_of((DATA / "J01749.gb").read_text()); PK = seq_of((DATA / "FJ437239.gb").read_text()); N = len(G)
def sub(s, a, n): a %= len(s); t = s + s; return t[a:a + n]
def same_circle(a, b): return len(a) == len(b) and a in b + b
def join(a, b, min_ov, cap=400):
    for k in range(min(len(a), len(b), cap), min_ov - 1, -1):
        if a[-k:] == b[:k]: return k
    return 0
def gibson(frags, min_ov=15):                       # joins linear fragments into a circle by their end overlaps
    seq, used = frags[0], {0}
    while len(used) < len(frags):
        for j, f in enumerate(frags):
            if j in used: continue
            k = join(seq, f, min_ov)
            if k: seq += f[k:]; used.add(j); break
        else: return None
    k = max((k for k in range(min_ov, 400) if seq[-k:] == seq[:k]), default=0)       # the closing overlap
    return seq[:-k] if k else None
c1, c2 = PK.index("GAATTC") + 1, PK.index("AAGCTT") + 1                         # EcoRI and HindIII cut after the first base of the site

SUM = """o => {
  const g = state.docs.find(d => d.name === o.genome), v = state.docs.find(d => d.name === o.vector), f = o.feat && g.features.find(x => x.name === o.feat && x.type === 'CDS');
  const P = { genomeId: g.id, vecId: v.id, target: o.feat ? { kind: 'feat', id: f.id } : { kind: 'range', a: o.a, b: o.b }, mode: o.mode || 'delete', keep5: o.keep5 || 0, keep3: o.keep3 || 0,
    armUp: o.armUp || 800, armDn: o.armDn || 800, payload: o.payload || null, e1: o.e1 === undefined ? 'EcoRI' : o.e1, e2: o.e2 === undefined ? 'HindIII' : o.e2, method: 'gibson', ov: 20, tm: 60, gap: o.gap || 100, tmChk: 60 };
  const r = aeDesign(P); if (r.err) return { err: r.err };
  const pd = aePlasmidDoc(r), ld = aeMutantDoc(r), pk = x => ({ seq: x.seq, tail: x.tail, ann: x.ann, start: x.start, end: x.end, len: x.len, tm: x.tm });
  return { del: r.del, armL: r.armL, armR: r.armR, nameL: r.nameL, nameR: r.nameR, strand: r.strand, net: r.net, checks: r.checks, enz: r.enz, removed: r.removed,
    primers: r.D.primers.map(p => ({ name: p.name, seq: p.seq, tail: p.tail, ann: p.ann })), chk: r.chk && { F: pk(r.chk.F), R: pk(r.chk.R), wt: r.chk.wt, mut: r.chk.mut, occF: r.chk.occF, occR: r.chk.occR, outside: r.chk.outside, onPlasmid: r.chk.onPlasmid },
    plasmid: r.plasmid.seq, pdoc: { seq: pd.seq, name: pd.name, feats: pd.features.map(x => [x.name, x.start, x.len, x.strand]), np: pd.primers.length },
    ldoc: ld && { seq: ld.seq, name: ld.name, feats: ld.features.map(x => [x.name, x.start, x.len, x.strand]), primers: ld.primers.map(x => x.seq) } };
}"""
def has(r, level, text): return any(c["level"] == level and text in c["msg"] for c in r["checks"])

with open_app() as (pg, errs):
    pg.evaluate("""([a, b]) => { const g = parseText(a, 'pBR322.gb').docs[0], v = parseText(b, 'pK18mobsacB.gb').docs[0]; addDocs([g, v], true); }""", [(DATA / "J01749.gb").read_text(), (DATA / "FJ437239.gb").read_text()])
    des = lambda **kw: pg.evaluate(SUM, {"genome": "pBR322", "vector": "pK18mobsacB", **kw})

    def verify(name, r, armL, armR, payload="", gap=100):
        """arms: expected sequences; payload: optional insert; fl/fr: unused. Runs the independent checks shared by the cases."""
        exp = PK[:c1] + armL + payload + armR + PK[c2:]
        R.check("%s: the plasmid is the vector with the EcoRI–HindIII stuffer replaced by the arms%s (hand-derived, %d bp)" % (name, " and the insert" if payload else "", len(exp)), r["plasmid"] == exp, (len(r["plasmid"]), len(exp)))
        # Gibson simulation from the primers alone
        byname = {p["name"]: p for p in r["primers"]}; frags = []
        parts = {"%s" % r["nameL"]: armL, "%s" % r["nameR"]: armR}
        if payload: parts["insert"] = payload
        ok = True; why = ""
        for lab, tmpl in parts.items():
            F, Rv = byname.get(lab + "_F"), byname.get(lab + "_R")
            if not F or not Rv: ok = False; why = "missing primers for " + lab; break
            if not (tmpl.startswith(F["ann"].upper()) and rc(tmpl).startswith(Rv["ann"].upper())): ok = False; why = lab + ": annealing part is not on the template"; break
            frags.append(F["tail"].upper() + tmpl + rc(Rv["tail"].upper()))
        frags.append(PK[c2:] + PK[:c1])
        built = gibson(frags) if ok else None
        R.check("%s: Gibson simulation from the primers (PCR products + opened vector, joined by their overlaps) gives the same plasmid" % name, ok and built is not None and same_circle(built, exp), why or (len(built or ""), len(exp)))
        # screening primers
        c = r["chk"]; F, Rp = c["F"], c["R"]
        topF = [m.start() for m in re.finditer("(?=%s)" % F["seq"], G + G[:len(F["seq"])])]; botF = [m.start() for m in re.finditer("(?=%s)" % rc(F["seq"]), G + G[:len(F["seq"])])]
        topR = [m.start() for m in re.finditer("(?=%s)" % Rp["seq"], G + G[:len(Rp["seq"])])]; botR = [m.start() for m in re.finditer("(?=%s)" % rc(Rp["seq"]), G + G[:len(Rp["seq"])])]
        R.check("%s: forward screening primer matches the genome once (top strand), reverse once (bottom strand)" % name, len(topF) == 1 and not botF and len(botR) == 1 and not topR, (topF, botF, topR, botR))
        fs, re_ = topF[0], (botR[0] + len(Rp["seq"])) % N; al, ar = r["armL"]["start"], (r["armR"]["start"] + r["armR"]["len"]) % N
        R.check("%s: both screening primers lie outside the arms, at least %d bp away (F ends %d bp before the left arm, R starts %d bp after the right arm), and neither matches the plasmid" % (name, gap, (al - (fs + len(F["seq"]))) % N, (botR[0] - ar) % N),
                (al - (fs + len(F["seq"]))) % N >= gap and (botR[0] - ar) % N >= gap and c["outside"] and c["onPlasmid"] == 0 and c["occF"] == 1 and c["occR"] == 1)
        pl_ = r["plasmid"] + r["plasmid"][:60]
        R.check("%s: checked here in Python, neither screening primer nor its 3′ 12 bases occur on either strand of the plasmid" % name, all(x not in pl_ and rc(x) not in pl_ for p_ in (F["seq"], Rp["seq"]) for x in (p_, p_[-12:])))
        wt = (re_ - fs) % N
        R.check("%s: expected sizes: wild type %d bp, mutant %d bp (wild type − removed + inserted)" % (name, wt, wt - r["del"]["len"] + len(payload)), c["wt"] == wt and c["mut"] == wt - r["del"]["len"] + len(payload), (c["wt"], c["mut"]))
        ds, dl = r["del"]["start"], r["del"]["len"]
        locus = sub(G, fs, (ds - fs) % N) + payload + sub(G, ds + dl, (re_ - (ds + dl)) % N)
        R.check("%s: the mutant-locus file equals genome[F start : region] + insert + genome[after region : R end], and is %d bp long" % (name, c["mut"]), r["ldoc"]["seq"] == locus and len(locus) == c["mut"], (len(r["ldoc"]["seq"]), len(locus)))
        R.check("%s: the plasmid file carries both arm features on the right bases" % name, all(any(f[0] == nm + " arm" and (PK[:c1] + armL + payload + armR + PK[c2:])[f[1]:f[1] + f[2]] == s for f in r["pdoc"]["feats"]) for nm, s in [(r["nameL"], armL), (r["nameR"], armR)]), r["pdoc"]["feats"])
        R.check("%s: no problem is flagged" % name, not any(k["level"] == "bad" for k in r["checks"]), [k["msg"] for k in r["checks"] if k["level"] == "bad"])

    # ---------- 1. delete tet (+ strand), 500-bp arms, the left arm wraps the origin ----------
    r = des(feat="tet", armUp=500, armDn=500)
    R.check("delete tet: region 85+1191, upstream arm is the left one (names tet_UP, tet_DN), arms 500 bp", not r.get("err") and r["del"] == {"start": 85, "len": 1191} and r["nameL"] == "tet_UP" and r["armL"] == {"start": (85 - 500) % N, "len": 500} and r["armR"] == {"start": 1276, "len": 500}, r.get("err") or r["armL"])
    verify("tet deletion", r, sub(G, 85 - 500, 500), sub(G, 1276, 500))
    R.check("tet deletion: reading-frame note says the 1,191-bp deletion keeps the frame; the vector's sacB is recognised (no warning)", has(r, "ok", "multiple of 3") and not has(r, "warn", "sacB"), [k["msg"] for k in r["checks"]][:4])
    R.check("tet deletion: the enzymes used to open the vector are reported (EcoRI + HindIII)", r["enz"] == ["EcoRI", "HindIII"], r["enz"])
    R.check("tet deletion: its own sub-annotations are listed as a note, not a warning (no other gene is inside)", any(k["level"] == "info" and "Annotations inside" in k["msg"] for k in r["checks"]) and not has(r, "warn", "Other genes"), [k["msg"] for k in r["checks"]][:2])

    # ---------- 2. bla is on the minus strand; keep 12 bp at its 5′ end (right side) and 6 bp at its 3′ end (left side) ----------
    r0 = des(feat="bla", armUp=600, armDn=400, keep5=12, keep3=6)
    R.check("bla at the default 100-bp distance: the stretch left of the arm is pMB1 origin, which pK18mobsacB also carries, so no screening primer is accepted there and the designer says so",
            not r0.get("err") and r0["chk"] is None and has(r0, "bad", "No screening primer fits outside the left arm"), r0.get("err") or [k["msg"] for k in r0["checks"]][:3])
    r = des(feat="bla", armUp=600, armDn=400, keep5=12, keep3=6, gap=300)
    R.check("bla (minus strand): kept ends are swapped to the right/left, region 3298+843, left arm is the DOWNSTREAM one (400 bp, bla_DN), right arm upstream (600 bp, bla_UP)",
            not r.get("err") and r["del"] == {"start": 3292 + 6, "len": 861 - 18} and r["nameL"] == "bla_DN" and r["armL"]["len"] == 400 and r["nameR"] == "bla_UP" and r["armR"]["len"] == 600, r.get("err") or (r["del"], r["nameL"]))
    verify("bla deletion (screening primers 300 bp out)", r, sub(G, 3298 - 400, 400), sub(G, 3298 + 843, 600), gap=300)

    # ---------- 3. replace with an insert ----------
    rnd = random.Random(7); ins = "".join(rnd.choice("ACGT") for _ in range(300))
    r = des(feat="tet", armUp=500, armDn=500, mode="replace", payload={"src": "paste", "paste": ins, "part": "all", "rc": False})
    verify("tet replaced by a 300-bp insert", r, sub(G, 85 - 500, 500), sub(G, 1276, 500), ins)
    R.check("tet replacement: the insert is marked on the plasmid and on the mutant locus", any(f[0] == "insert" for f in r["pdoc"]["feats"]) and any(f[0] == "insert" for f in ["", *r["ldoc"]["feats"]] if f), (r["pdoc"]["feats"][-3:],))

    # ---------- 4. typed coordinates; one enzyme ----------
    r = des(a=2000, b=2600, armUp=700, armDn=700, e2="")
    R.check("typed coordinates 2000–2600 with the vector opened at EcoRI alone: designs without error", not r.get("err") and r["del"] == {"start": 1999, "len": 601}, r.get("err"))
    if not r.get("err"):
        e1 = PK.index("GAATTC") + 1; exp = PK[:e1] + sub(G, 1999 - 700, 700) + sub(G, 2600, 700) + PK[e1:]
        R.check("one-enzyme opening: plasmid = vector cut at EcoRI with the two arms put in (hand-derived)", r["plasmid"] == exp, len(r["plasmid"]))

    # ---------- 5. refusals ----------
    msg = lambda **kw: (des(**kw).get("err") or "")
    R.check("a vector enzyme that cuts three times (KpnI) is refused", "exactly once" in msg(feat="tet", e1="KpnI", e2=""), msg(feat="tet", e1="KpnI", e2=""))
    R.check("keeping more bases than the gene has is refused", "leaves nothing" in msg(feat="tet", keep5=700, keep3=700))
    R.check("arms shorter than 100 bp are refused", "at least 100" in msg(feat="tet", armUp=50))
    R.check("no vector enzyme chosen: asked to choose one", "Choose the enzyme" in msg(feat="tet", e1="", e2=""))
    r = pg.evaluate("""o => { const g = state.docs.find(d => d.name === 'pBR322'); g.circular = false; const f = g.features.find(x => x.name === 'tet' && x.type === 'CDS');
      const v = state.docs.find(d => d.name === 'pK18mobsacB'); const r = aeDesign({ genomeId: g.id, vecId: v.id, target: { kind: 'feat', id: f.id }, mode: 'delete', armUp: 500, armDn: 500, e1: 'EcoRI', e2: 'HindIII', method: 'gibson', ov: 20, tm: 60, gap: 100 }); g.circular = true; return r.err || ''; }""", {})
    R.check("linear genome: an arm that would run off the start of the sequence is refused with the room left", "does not fit" in r and "85" in r, r)

    # ---------- 6. things the checks must catch ----------
    pg.evaluate("""s => { const d = parseText('>noSacB\\n' + s, 'plain.fa').docs[0]; d.circular = true; addDocs([d], true); }""", PK[:1500] + "GAATTC" + PK[1500:3000] + "AAGCTT" + PK[3000:3500])
    r = des(feat="tet", vector="noSacB", armUp=500, armDn=500)
    R.check("a vector without a sacB feature gets a warning", not r.get("err") and has(r, "warn", "sacB"), r.get("err"))
    # small circular genome: the screening primers have no room outside the arms
    rnd = random.Random(11); sg = "".join(rnd.choice("ACGT") for _ in range(2300))
    r = pg.evaluate("""s => { const d = parseText('>small\\n' + s, 'small.fa').docs[0]; d.circular = true; addDocs([d], true); const v = state.docs.find(x => x.name === 'pK18mobsacB');
      const r = aeDesign({ genomeId: d.id, vecId: v.id, target: { kind: 'range', a: 700, b: 1500 }, mode: 'delete', armUp: 700, armDn: 700, e1: 'EcoRI', e2: 'HindIII', method: 'gibson', ov: 20, tm: 60, gap: 100 }); return r.err ? { err: r.err } : { checks: r.checks }; }""", sg)
    R.check("a small circular genome with no room outside the arms: candidates that wrap into the other arm match the plasmid, so none is accepted and the problem is named", not r.get("err") and has(r, "bad", "No screening primer fits"), r.get("err") or [k["msg"] for k in r["checks"]][:3])
    # a repeat: the first 30 bases of the left arm occur a second time elsewhere
    rnd = random.Random(13); big = "".join(rnd.choice("ACGT") for _ in range(7000)); arm_start = 2500 - 600
    big = big[:100] + big[arm_start:arm_start + 30] + big[130:]
    r = pg.evaluate("""s => { const d = parseText('>repeat\\n' + s, 'repeat.fa').docs[0]; d.circular = true; addDocs([d], true); const v = state.docs.find(x => x.name === 'pK18mobsacB');
      const r = aeDesign({ genomeId: d.id, vecId: v.id, target: { kind: 'range', a: 2501, b: 3300 }, mode: 'delete', armUp: 600, armDn: 600, e1: 'EcoRI', e2: 'HindIII', method: 'gibson', ov: 20, tm: 60, gap: 100 }); return r.err ? { err: r.err } : { checks: r.checks }; }""", big)
    R.check("an arm end that occurs twice in the genome is reported", not r.get("err") and has(r, "bad", "more than once"), r.get("err") or [k["msg"] for k in r["checks"]][:3])

    # ---------- 7. a real 4.7-Mb genome (only when the file is on this machine) ----------
    path = "/tmp/genomes/U00096.3.fa"
    if os.path.exists(path):
        eg = "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()
        t0 = time.time()
        r = pg.evaluate("""s => { const d = parseText('>Ecoli\\n' + s, 'Ecoli.fa').docs[0]; d.circular = true; addDocs([d], true); const v = state.docs.find(x => x.name === 'pK18mobsacB');
          const t = performance.now(); const r = aeDesign({ genomeId: d.id, vecId: v.id, target: { kind: 'range', a: 362001, b: 363200 }, mode: 'delete', armUp: 800, armDn: 800, e1: 'EcoRI', e2: 'HindIII', method: 'gibson', ov: 20, tm: 60, gap: 150 });
          return r.err ? { err: r.err } : { ms: performance.now() - t, F: r.chk.F.seq, R: r.chk.R.seq, wt: r.chk.wt, mut: r.chk.mut, bad: r.checks.filter(k => k.level === 'bad').map(k => k.msg) }; }""", eg)
        R.check("E. coli K-12 (4.7 Mb): design finishes in %.2f s with no problem flagged" % ((r.get("ms") or 0) / 1000), not r.get("err") and not r["bad"] and r["ms"] < 5000, r.get("err") or r["bad"])
        if not r.get("err"):
            R.check("E. coli: each screening primer matches the 4.7-Mb genome once (counted here with Python), sizes %d / %d bp" % (r["wt"], r["mut"]), eg.count(r["F"]) + eg.count(rc(r["F"])) == 1 and eg.count(r["R"]) + eg.count(rc(r["R"])) == 1 and r["wt"] - r["mut"] == 1200, (eg.count(r["F"]), eg.count(r["R"])))
    else:
        print("  skip  E. coli genome not on this machine (optional)")
    R.check("no script errors", not errs, errs[:3])

sys.exit(1 if R.done() else 0)
