"""File formats: real GenBank records from NCBI, and round trips (GenBank, SnapGene .dna, pMap session JSON, FASTA)."""
import json, sys, re
from helpers import *

R = Report("File formats and round trips")
pbr = (DATA / "J01749.gb").read_text()
puc = (DATA / "L09137.gb").read_text()

def seq_of(gb):
    return re.sub(r"[^acgt]", "", gb.split("ORIGIN")[1].split("//")[0]).upper()

with open_app() as (pg, errs):
    # --- real records
    for label, text, acc, n in (("pBR322 (J01749)", pbr, "J01749", 4361), ("pUC19 (L09137)", puc, "L09137", 2686)):
        r = pg.evaluate("t => { const d = parseText(t, 'x.gb').docs[0]; return { n: d.seq.length, circ: d.circular, seq: d.seq, feats: d.features.length }; }", text)
        R.check("%s: length %d, circular, sequence identical to the record" % (label, n), r["n"] == n and r["circ"] and r["seq"] == seq_of(text), r["n"])
    r = pg.evaluate("""t => { const d = parseText(t, 'x.gb').docs[0];
        const f = d.features.find(x => x.type === 'CDS' && x.strand === -1 && x.start === 3292 && x.len === 861);
        return { found: !!f, aa: f ? translate(featSeq(d, f)).slice(0, 12) : '' }; }""", pbr)
    R.check("pBR322 bla CDS complement(3293..4153) read on the right strand; protein starts MSIQHFRVALIP", r["found"] and r["aa"].startswith("MSIQHFRVALIP"), r)

    # --- round trips on the bundled example plasmid
    base = """() => { const d = parseSnapGene(Uint8Array.from(atob(EXAMPLE_B64), c => c.charCodeAt(0)).buffer, EXAMPLE_NAME)[0];
        window.__ex = d; return { n: d.seq.length, feats: d.features.length, prim: d.primers.length }; }"""
    b = pg.evaluate(base)
    R.check("example plasmid opens: %d bp, %d features, %d primers" % (b["n"], b["feats"], b["prim"]), b["n"] == 5381 and b["feats"] >= 10, b)
    key = "f => [f.name, f.type, f.start, f.len, f.strand].join('|')"
    for label, js in (
        ("GenBank", "(() => { const d = window.__ex; const o = parseText(toGenBank(d), 'x.gb').docs[0]; return [d, o]; })()"),
        ("SnapGene .dna", "(() => { const d = window.__ex; const o = parseSnapGene(toSnapGene(d).buffer, 'x.dna')[0]; return [d, o]; })()"),
        ("pMap session JSON", "(() => { const d = window.__ex; const o = deserializeDoc(JSON.parse(JSON.stringify(serializeDoc(d)))); return [d, o]; })()"),
    ):
        r = pg.evaluate("""() => { const [d, o] = %s; const k = %s;
            const A = d.features.map(k).sort(), B = o.features.map(k).sort();
            const pa = d.primers.map(p => p.name + '|' + p.seq).sort(), pb = o.primers.map(p => p.name + '|' + p.seq).sort();
            return { seq: d.seq === o.seq, circ: d.circular === o.circular, feats: JSON.stringify(A) === JSON.stringify(B), nA: A.length, nB: B.length,
                     firstDiff: A.find((x, i) => x !== B[i]) + ' <> ' + B.find((x, i) => x !== A[i]), prim: JSON.stringify(pa) === JSON.stringify(pb), nPa: pa.length, nPb: pb.length }; }""" % (js, "f => [f.name, f.type, f.start, f.len, f.strand].join('|')"))
        ok = r["seq"] and r["circ"] and r["feats"] and (r["prim"] or label == "GenBank")
        R.check("%s: sequence, topology and all features survive" % label, ok, r if not ok else "%d features%s" % (r["nA"], "" if label == "GenBank" else ", %d primers" % r["nPa"]))

    # --- tricky features: across the origin, on the minus strand, joined segments
    r = pg.evaluate("""() => {
        const seq = Array.from({ length: 600 }, (_, i) => 'ACGT'[(i * 7 + (i >> 3)) % 4]).join('');
        const d = newDoc({ name: 'tricky', seq, circular: true });
        d.features.push(mkFeature({ name: 'wrap', type: 'CDS', start: 550, len: 100, strand: 1 }));          // 551..600 and 1..50
        d.features.push(mkFeature({ name: 'minus', type: 'gene', start: 100, len: 90, strand: -1 }));
        const o = parseText(toGenBank(d), 'x.gb').docs[0];
        const w = o.features.find(f => f.name === 'wrap'), m = o.features.find(f => f.name === 'minus');
        return { seq: o.seq === seq, wrap: w && [w.start, w.len, w.strand], minus: m && [m.start, m.len, m.strand] }; }""")
    R.check("GenBank: a feature across the origin and a minus-strand feature are written and read back exactly",
            r["seq"] and r["wrap"] == [550, 100, 1] and r["minus"] == [100, 90, -1], r)

    # --- FASTA
    r = pg.evaluate("""() => { const d = window.__ex; const o = parseText(toFasta(d.name, d.seq), 'x.fasta').docs[0]; return o.seq === d.seq; }""")
    R.check("FASTA export and import keep the sequence", r)

    # --- bad input should give a clear message, not a crash
    for label, txt in (("empty text", ""), ("random words", "hello this is not a sequence at all 1234 !!")):
        r = pg.evaluate("t => { try { parseText(t, 'x.txt'); return 'no error'; } catch (e) { return String(e.message || e); } }", txt)
        R.check("%s is refused with a message" % label, r != "no error" and len(r) > 5, r)
    R.check("no browser errors", not errs, errs[:2])
sys.exit(1 if R.done() else 0)
