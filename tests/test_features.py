"""Common-feature library and matching engine: real plasmids, both strands, circular wrap-around, recoded genes (protein level),
fragments, mutations, peptide tags, false positives on random DNA, worker versus main thread, and a multi-megabase genome."""
import random, re, json, time, sys
from helpers import *

R = Report("Common features: library, matching engine and worker")
puc = (DATA / "L09137.gb").read_text()
pbr = (DATA / "J01749.gb").read_text()

BASES = "TCAG"; AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
SYN = {}
for c, a in CODON.items(): SYN.setdefault(a, []).append(c)
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))

def recode(dna, seed):
    """same protein, different codons wherever the genetic code allows it (stop codon kept)"""
    rnd = random.Random(seed); out = []
    for i in range(0, len(dna) - 3, 3):
        c = dna[i:i + 3]; alts = [x for x in SYN[CODON[c]] if x != c]
        out.append(rnd.choice(alts) if alts else c)
    out.append(dna[-3:]); return "".join(out)

def randdna(n, seed, gc=0.5):
    rnd = random.Random(seed); return "".join(rnd.choice("GC") if rnd.random() < gc else rnd.choice("AT") for _ in range(n))

def seq_of(gb):
    body = gb.split("\nORIGIN", 1)[1].split("\n", 1)[1].split("//")[0]
    return re.sub(r"[^acgt]", "", body).upper()

SCAN = """async o => { const j = findCommonFeatures({ seq: o.seq, circular: o.circ }, { pct: o.pct });
    const hits = await j.promise;
    return hits.map(h => ({ name: h.name, type: h.type, start: h.start, len: h.len, strand: h.strand, kind: h.kind, ident: h.ident, mm: h.mm,
        complete: h.complete, gaps: h.gaps, cover: h.cover, libStart: h.libStart, libEnd: h.libEnd, libLen: h.libLen, edge: h.edge, alt: h.alt.map(a => a.name) })); }"""

with open_app() as (pg, errs):
    scan = lambda seq, circ=True, pct=5: pg.evaluate(SCAN, {"seq": seq, "circ": circ, "pct": pct})
    part = lambda name: pg.evaluate("n => { const c = COMMON_FEATURES.find(x => x.n === n); return c.d || c.a; }", name)
    byname = lambda hits, name: [h for h in hits if h["name"] == name]

    # ---------------- 1. the library itself ----------------
    lib = pg.evaluate("() => COMMON_FEATURES.map(c => ({ n: c.n, t: c.t, s: c.s, d: c.d || '', a: c.a || '', p: c.p || 0 }))")
    R.check("built-in library has %d parts, every one with a named source" % len(lib), len(lib) >= 50 and all(c["s"] for c in lib), len(lib))
    bad = []
    for c in lib:
        if c["p"]:
            prot = "".join(CODON.get(c["d"][i:i + 3], "X") for i in range(0, len(c["d"]) - 2, 3))
            if not (c["d"][:3] in ("ATG", "GTG", "TTG", "CTG") and prot.endswith("*") and "*" not in prot[:-1] and len(c["d"]) % 3 == 0): bad.append(c["n"])
    R.check("every coding part is one clean reading frame (start codon, stop at the end only)", not bad, bad)
    R.check("names are unique", len({c["n"] for c in lib}) == len(lib))

    # ---------------- 2. real plasmids: coordinates from the records themselves ----------------
    h = scan(seq_of(pbr), True)
    get = lambda hh, nm: (byname(hh, nm) or [None])[0]
    t = get(h, "TetR"); a = get(h, "AmpR"); o = get(h, "pUC/pMB1 ori")
    R.check("pBR322: TetR found at the record's own annotation 86..1276, forward, complete", t and (t["start"] + 1, t["start"] + t["len"], t["strand"], t["complete"]) == (86, 1276, 1, True), t)
    R.check("pBR322: AmpR found at the record's annotation complement(3293..4153), complete, 100%", a and (a["start"] + 1, a["start"] + a["len"], a["strand"], a["complete"]) == (3293, 4153, -1, True) and a["ident"] > 0.9995, a)
    R.check("pBR322: pMB1 origin found around the record's origin position 2535 (99.8% identical, complete)", o and o["start"] + 1 <= 2535 <= o["start"] + o["len"] and o["complete"], o)
    R.check("pBR322: no stray complete parts (TetR, AmpR, its promoter, origin only)", {x["name"] for x in h if x["complete"]} == {"TetR", "AmpR", "AmpR promoter", "pUC/pMB1 ori"}, sorted({x["name"] for x in h if x["complete"]}))

    pu = seq_of(puc); n = len(pu)
    h = scan(pu, True); got = {x["name"]: (x["start"] + 1, x["start"] + x["len"], x["strand"]) for x in h}
    want = {"lacZα": (146, 469, -1), "AmpR": (1626, 2486, -1), "pUC/pMB1 ori": (867, 1455, -1), "M13 fwd": (379, 394, 1), "M13 rev": (465, 481, -1), "lac promoter": (513, 543, -1), "lac operator": (487, 507, -1)}
    R.check("pUC19: lacZα 146..469, AmpR 1626..2486, ori 867..1455, M13 fwd/rev, lac promoter and operator at their known places",
            all(got.get(k) == v for k, v in want.items()), {k: got.get(k) for k in want if got.get(k) != want[k]})
    R.check("pUC19: everything reported is complete", all(x["complete"] for x in h), [x["name"] for x in h if not x["complete"]])

    # ---------------- 3. strands, rotation, origin crossing ----------------
    shifts = {}
    for k in (1, 700, 1700, 2500):                       # 1700 puts the origin inside AmpR
        r = scan(pu[k:] + pu[:k], True)
        ok = all(any(y["name"] == nm and (y["start"] - (s - 1 - k)) % n == 0 and y["len"] == e - s + 1 for y in r) for nm, (s, e, _) in want.items())
        shifts[k] = ok
    R.check("rotating the circular sequence (including through the middle of AmpR) finds the same parts at shifted places", all(shifts.values()), shifts)
    w = scan(pu[1700:] + pu[:1700], True); aw = get(w, "AmpR")
    R.check("a part that crosses the origin is one hit with start + length beyond the sequence end", aw and aw["start"] + aw["len"] > n and aw["complete"], aw)
    r = scan(rc(pu), True)
    ok = all(any(y["name"] == nm and y["strand"] == -st and y["start"] == n - e and y["len"] == e - s + 1 for y in r) for nm, (s, e, st) in want.items())
    R.check("the reverse-complemented plasmid gives the same parts on the other strand, mirrored coordinates", ok, [y["name"] for y in r])

    # ---------------- 4. protein level: same protein, other codons ----------------
    ampr = part("AmpR"); gfp = part("EGFP")
    bg = randdna(3000, 11); rec = recode(ampr, 5)
    ident = sum(x == y for x, y in zip(ampr, rec)) / len(ampr)
    r = scan(bg + rec + randdna(1500, 12), False)
    ha = get(r, "AmpR")
    R.check("AmpR recoded with different codons (DNA only %.0f%% identical) is found at the protein level, complete, 100%% aa identity" % (ident * 100),
            ha and ha["kind"] == "protein" and ha["complete"] and ha["ident"] > 0.9995 and ha["start"] == 3000 and ha["len"] == 861 and ha["strand"] == 1, ha)
    r = scan(bg + rc(recode(gfp, 9)) + randdna(900, 13), False); hg = get(r, "EGFP")
    R.check("codon-optimised EGFP on the reverse strand is found at the protein level", hg and hg["kind"] == "protein" and hg["complete"] and hg["strand"] == -1 and hg["start"] == 3000, hg)
    r = scan(bg + rec + randdna(1500, 12), False, 0)
    R.check("with 'exact match' the recoded gene is still found by protein (identical protein), the DNA copy needs identical DNA", get(r, "AmpR") is not None)

    # ---------------- 5. fragments ----------------
    r = scan(randdna(2000, 21) + ampr[:500] + randdna(2000, 22), False); f = get(r, "AmpR")
    R.check("the first 500 bp of AmpR are reported as a partial hit covering ~58% (library 0..500)", f and not f["complete"] and f["libStart"] == 0 and 495 <= f["libEnd"] <= 500 and 0.56 < f["cover"] < 0.60 and f["start"] == 2000, f)
    r = scan(randdna(2000, 23) + ampr[300:], False); f = get(r, "AmpR")
    R.check("a copy cut off by the end of a linear sequence is partial and flagged as cut off", f and not f["complete"] and f["edge"] and f["libEnd"] == 861, f)
    r = scan(randdna(2000, 24) + ampr[:300] + ampr[312:] + randdna(500, 26), False); f = get(r, "AmpR")
    R.check("a 12-bp deletion inside AmpR gives one gapped DNA hit over the whole part, not two pieces", f and f["kind"] == "dna" and f["complete"] and f["gaps"] == 1 and f["libStart"] == 0 and f["libEnd"] == 861, f)
    r = scan(randdna(2000, 27) + ampr[:300] + "A" + ampr[300:] + randdna(500, 28), False); f = get(r, "AmpR")
    R.check("a one-base insertion (frameshift) is still one gapped hit", f and f["complete"] and f["gaps"] == 1, f)
    r = scan(randdna(2000, 29) + ampr[:200] + ampr[300:] + randdna(500, 30), False); fs = byname(r, "AmpR")
    R.check("a 100-bp deletion is reported as two fragments, each flagged partial", len(fs) == 2 and not any(x["complete"] for x in fs), fs)

    # ---------------- 6. mutations ----------------
    mut = list(ampr); rnd = random.Random(3)
    for i in rnd.sample(range(20, 840), 10): mut[i] = rnd.choice([b for b in "ACGT" if b != mut[i]])
    mut = "".join(mut); r5 = scan(randdna(1500, 31) + mut + randdna(1500, 32), False, 5); r0 = scan(randdna(1500, 31) + mut + randdna(1500, 32), False, 0)
    m5 = get(r5, "AmpR")
    R.check("10 substitutions (1.2%) are found at 'up to 5%' as DNA, complete, 98.8% identity", m5 and m5["kind"] == "dna" and m5["complete"] and m5["mm"] == 10 and 0.985 < m5["ident"] < 0.99, m5)
    R.check("at 'exact match' the DNA hit is not reported as DNA", all(x["kind"] != "dna" or x["name"] != "AmpR" for x in r0), [(x["name"], x["kind"]) for x in r0])

    # ---------------- 7. tags, sites and primer sites ----------------
    his = "CATCACCATCACCATCAC"; flag = "GATTACAAGGATGACGACGATAAG"; t7 = "TAATACGACTCACTATAGG"; lox = part("loxP")
    s = randdna(1000, 41) + his + randdna(300, 42) + rc(flag) + randdna(300, 43) + t7 + randdna(200, 44) + rc(lox) + randdna(500, 45)
    r = scan(s, False)
    R.check("6xHis (peptide, exact) found forward", any(x["name"] == "6xHis" and x["start"] == 1000 and x["len"] == 18 and x["strand"] == 1 for x in r), [x for x in r if x["name"] == "6xHis"])
    R.check("FLAG found on the reverse strand", any(x["name"] == "FLAG" and x["strand"] == -1 and x["len"] == 24 for x in r), [x for x in r if x["name"] == "FLAG"])
    R.check("T7 promoter and loxP (reverse) found", any(x["name"] == "T7 promoter" for x in r) and any(x["name"] == "loxP" and x["strand"] == -1 for x in r), [x["name"] for x in r])

    # ---------------- 8. false positives ----------------
    fp = []
    for seed in range(1, 7):
        fp += scan(randdna(200000, 100 + seed, gc=[0.35, 0.5, 0.65][seed % 3]), seed % 2 == 0)
    R.check("six random 200-kb sequences (35, 50 and 65%% GC, linear and circular) give no hits", not fp, [(x["name"], x["kind"]) for x in fp][:6])

    # ---------------- 9. worker and main thread agree ----------------
    r = pg.evaluate("""async t => { const d = parseText(t, 'x.gb').docs[0];
        const job = { seq: d.seq, circular: true, maxMismatchPct: 5, protein: true, lib: engineLibrary().map(e => ({ id: e.id, name: e.name, type: e.type, d: e.d, aa: e.aa, prot: e.prot, builtin: e.builtin })) };
        const j = runFeatureJob(job, () => { }); const inWorker = j.inWorker; const viaWorker = await j.promise;
        const direct = featureEngine(job, () => { }).hits;
        return { inWorker, same: JSON.stringify(viaWorker) === JSON.stringify(direct), n: direct.length }; }""", puc)
    R.check("the engine runs in a background worker, and gives exactly the same answer as on the main thread (%d hits)" % r["n"], r["inWorker"] and r["same"], r)

    # ---------------- 10. a multi-megabase genome ----------------
    G = 5_000_000
    rnd = random.Random(77)
    chunks = []; pos = 0; planted = []
    g = randdna(G, 2024, gc=0.51)
    inserts = [("AmpR", ampr, 1), ("EGFP", recode(gfp, 4), 1), ("AmpR", rc(ampr), -1), ("T7 promoter", t7, 1), ("lacZα", part("lacZα"), 1), ("6xHis", his, 1)]
    spots = [350_000, 1_250_000, 2_800_000, 3_900_000, 4_400_000, 4_999_000 - 400]
    gl = list(g)
    for (nm, s_, st), p in zip(inserts, spots):
        gl[p:p + len(s_)] = s_; planted.append((nm, p, len(s_), st))
    genome = "".join(gl)
    ticks = pg.evaluate("""async o => { const times = []; const iv = setInterval(() => times.push(performance.now()), 10);
        const t0 = performance.now(); const j = findCommonFeatures({ seq: o.seq, circular: false }, { pct: 5 }); const w = j.inWorker;
        const hits = await j.promise; const ms = performance.now() - t0; clearInterval(iv);
        let gap = 0; for (let i = 1; i < times.length; i++) gap = Math.max(gap, times[i] - times[i - 1]);
        return { skipped: j.skipped, ms: Math.round(ms), gap: Math.round(gap), ticks: times.length, inWorker: w, hits: hits.map(h => ({ name: h.name, start: h.start, len: h.len, strand: h.strand, kind: h.kind, complete: h.complete })) }; }""", {"seq": genome})
    inside = lambda x: any(p <= x["start"] and x["start"] + x["len"] <= p + l for nm, p, l, st in planted)
    exact = [(x["name"], x["start"], x["len"], x["strand"]) for x in ticks["hits"]]
    allok = all(any(x[0] == nm and x[1] == p and x[2] == l and x[3] == st for x in exact) for nm, p, l, st in planted)
    extra = [x for x in ticks["hits"] if not any(x["name"] == nm and x["start"] == p for nm, p, l, st in planted) and not inside(x)]
    R.check("5-Mb genome: all %d planted parts (forward, reverse, recoded, tag) found at exactly the planted positions" % len(planted), allok, exact)
    R.check("5-Mb genome: nothing reported outside the planted parts (the M13 site inside the planted lacZα is real)", not extra, extra)
    R.check("5-Mb genome: short peptide sites that would match by chance at this length were left out and said so", "Thrombin site" in ticks["skipped"], ticks["skipped"])
    R.check("5-Mb genome scanned in %.1f s in the worker" % (ticks["ms"] / 1000), ticks["inWorker"] and ticks["ms"] < 25000, ticks["ms"])
    R.check("the page stayed responsive during the scan (longest pause %d ms, %d timer ticks)" % (ticks["gap"], ticks["ticks"]), ticks["gap"] < 250 and ticks["ticks"] > 20, ticks)

    # ---------------- 11. the dialog and the open-file prompt ----------------
    pg.evaluate("""t => { const d = parseText(t, 'x.gb').docs[0]; d.features = []; addDocs([d], true); }""", pbr)
    pg.wait_for_function("() => { const d = activeDoc(); return d && d._auto && d._auto.hits; }", timeout=20000)
    note = pg.inner_text("#mapNoteText")
    R.check("opening a file without features offers what it found: '%s'" % note, note.startswith("Found ") and "TetR" in note, note)
    pg.click("#mapNoteBtn"); pg.wait_for_selector("#aaRes table")
    rows = pg.evaluate("() => [...document.querySelectorAll('#aaRes tr')].slice(1).map(r => ({ name: r.children[1].innerText.replace(/\\s+/g, ' ').trim(), on: r.querySelector('input').checked }))")
    R.check("the dialog lists the hits; complete parts are ticked, fragments are not", all(x["on"] == ("fragment" not in x["name"]) for x in rows) and len(rows) >= 4, rows)
    pg.click("#modal footer .btn.primary"); pg.wait_for_timeout(200)
    feats = pg.evaluate("() => activeDoc().features.map(f => [f.name, f.type, f.start + 1, f.start + f.len, f.strand, f.translate])")
    names = {f[0] for f in feats}
    R.check("adding the ticked rows creates features: %s" % ", ".join(sorted(names)), {"TetR", "AmpR", "pUC/pMB1 ori"} <= names and not any("(partial)" in f[0] for f in feats), feats)
    R.check("coding parts are added as translated CDS features, on the right strand", any(f[0] == "AmpR" and f[1] == "CDS" and f[4] == -1 and f[5] for f in feats), feats)
    pg.keyboard.press("Control+z"); pg.wait_for_timeout(150)
    R.check("Undo removes them again in one step", pg.evaluate("() => activeDoc().features.length") == 0)
    R.check("no script errors", not errs, errs[:3])

sys.exit(1 if R.done() else 0)
