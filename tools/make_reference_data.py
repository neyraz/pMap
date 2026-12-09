#!/usr/bin/env python3
"""
Makes tests/data/reference.json: values from independent, well-known programs that the tests compare pMap against.
Needs (development only):  pip install biopython primer3-py playwright

  Tm            primer3-py (Primer3), SantaLucia 1998 with SantaLucia salt, and with Owczarzy 2008 Mg correction
  restriction   Biopython Bio.Restriction (REBASE data): top-strand cut positions of every enzyme pMap knows
"""
import sys, json, random, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "tests"))
from helpers import open_app, DATA
import primer3
from Bio.Seq import Seq
from Bio import Restriction

random.seed(20261209)
rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))

out = {"tm": [], "restriction": []}

# ---- Tm: 120 oligos, two salt conditions
for _ in range(120):
    s = rnd(random.randint(14, 45))
    for cond, method in ((dict(na=50, mg=0, dntp=0, oligo=500, salt="SL98"), "santalucia"),
                         (dict(na=50, mg=1.5, dntp=0.2, oligo=500, salt="OW08"), "owczarzy")):
        ref = primer3.calc_tm(s, mv_conc=cond["na"], dv_conc=cond["mg"], dntp_conc=cond["dntp"], dna_conc=cond["oligo"],
                              tm_method="santalucia", salt_corrections_method=method)
        out["tm"].append({"seq": s, "cond": cond, "tm": round(ref, 4)})

# ---- restriction sites: example plasmid + random circular and linear sequences
with open_app() as (pg, errs):
    pg.evaluate("loadExample ? loadExample() : null") if pg.evaluate("typeof loadExample") == "function" else None
    names = pg.evaluate("ENZYMES.map(e => e.name)")
    example = pg.evaluate("""() => { const d = parseSnapGene(Uint8Array.from(atob(EXAMPLE_B64), c => c.charCodeAt(0)).buffer, EXAMPLE_NAME); return (Array.isArray(d) ? d[0] : d).seq; }""")
seqs = [("example plasmid (circular)", example, True), ("random 3 kb (circular)", rnd(3000), True),
        ("random 3 kb (linear)", rnd(3000), False), ("random 1.2 kb (linear)", rnd(1200), False)]
for label, seq, circ in seqs:
    sites = {}
    for nm in names:
        enz = getattr(Restriction, nm, None)
        if enz is None: continue
        pos = enz.search(Seq(seq), linear=not circ)
        sites[nm] = sorted(int(p) for p in pos)
    out["restriction"].append({"label": label, "seq": seq, "circular": circ, "sites": sites})
    print(label, len(seq), "bp;", sum(1 for v in sites.values() if v), "enzymes cut;", len(sites), "compared")

(DATA / "reference.json").write_text(json.dumps(out))
print("wrote", DATA / "reference.json")
