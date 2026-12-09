#!/usr/bin/env python3
"""
Builds pMap's built-in "common features" library from public GenBank/ENA records.

    python3 tools/make_feature_library.py

Every element is cut out of a named public record (accession + coordinates, or two short anchor
sequences found inside the record) and checked: coding sequences must read as one open reading frame
(starts with ATG, ends at a stop, no stop inside) and anchors must be found exactly once.
Elements that fail a check are left out and listed at the end, never guessed.

Needs internet access to NCBI E-utilities the first time (records are cached in tools/cache/, not committed).
Writes
    src/js/30-common-features-data.js     the data the app uses
    library/common-features.tsv           the same list as a table, with accession and coordinates
"""
import re, sys, os, json, time, subprocess, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
CACHE = ROOT / "tools" / "cache"
CACHE.mkdir(exist_ok=True)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=%s&rettype=%s&retmode=text"

def fetch(acc, kind="gb"):
    p = CACHE / ("%s.%s" % (acc, kind))
    if not p.exists() or p.stat().st_size < 60:
        subprocess.run(["curl", "-s", "-m", "90", "-o", str(p), EUTILS % (acc, kind)], check=False)
        time.sleep(0.4)
    return p.read_text()

def record_seq(acc):
    gb = fetch(acc)
    if not gb.startswith("LOCUS"):
        (CACHE / ("%s.gb" % acc)).unlink(missing_ok=True)   # do not keep a failed download
        raise ValueError("record %s could not be fetched" % acc)
    body = gb.split("\nORIGIN", 1)[1].split("\n", 1)[1].split("//")[0]   # skip the rest of the ORIGIN line itself (it can carry a note)
    return re.sub(r"[^acgt]", "", body).upper()

def title(acc):
    gb = fetch(acc)
    m = re.search(r"DEFINITION\s+(.*?)\nACCESSION", gb, re.S)
    return re.sub(r"\s+", " ", m.group(1)) if m else ""

COMP = str.maketrans("ACGT", "TGCA")
rc = lambda s: s[::-1].translate(COMP)
BASES = "TCAG"; AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
translate = lambda s: "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))

def features(acc):
    """(type, location, qualifiers) of every feature in the record"""
    gb = fetch(acc)
    ft = gb.split("\nFEATURES", 1)[1].split("\nORIGIN", 1)[0].split("\n", 1)[1]
    out, cur = [], None
    for ln in ft.split("\n"):
        if re.match(r"^     \S", ln):
            if cur: out.append(cur)
            parts = ln[5:].split(None, 1)
            cur = [parts[0], parts[1].strip() if len(parts) > 1 else "", {}, ""]
        elif cur is not None and ln.startswith(" " * 21):
            s = ln.strip()
            if s.startswith("/"):
                k, _, v = s[1:].partition("="); cur[2][k] = v.strip('"'); cur[3] = k
            elif cur[3]:
                cur[2][cur[3]] = cur[2].get(cur[3], "") + (" " if cur[3] != "translation" else "") + s.strip('"')
            else:
                cur[1] += s
    if cur: out.append(cur)
    return out

def annotation(acc, spec):
    """the record's own feature whose location is exactly this region, as (type, label, qualifiers) or None"""
    m = re.match(r"^(c?)(\d+)\.\.(\d+)$", spec)
    want = ("complement(%s..%s)" if m.group(1) else "%s..%s") % (m.group(2), m.group(3))
    best = None
    for t, loc, q, _ in features(acc):
        if loc == want and t not in ("source", "gene"):
            return t, q.get("gene") or q.get("label") or q.get("note") or q.get("product") or "", q
        if loc == want and best is None:
            best = (t, q.get("gene") or q.get("label") or q.get("note") or "", q)
    return best

# ---- how an element is cut out ------------------------------------------------------------------------------
def region(acc, spec):
    """'3293..4153' or 'c3293..4153' (c = reverse strand); 1-based, inclusive"""
    s = record_seq(acc)
    m = re.match(r"^(c?)(\d+)\.\.(\d+)$", spec)
    a, b = int(m.group(2)), int(m.group(3))
    x = s[a - 1:b]
    ann = annotation(acc, spec)
    return (rc(x) if m.group(1) else x), "%s:%s" % (acc, spec), ann

def anchored(acc, start, end=None, length=None):
    """first anchor .. second anchor (both included) or first anchor plus a fixed length; searched on both strands, must be unique"""
    s = record_seq(acc)
    hits = []
    for strand, seq in (("+", s), ("-", rc(s))):
        for m in re.finditer(start, seq):
            hits.append((strand, seq, m.start()))
    if len(hits) != 1:
        raise ValueError("start anchor found %d times in %s" % (len(hits), acc))
    strand, seq, i = hits[0]
    if end:
        j = seq.find(end, i + len(start))
        if j < 0: raise ValueError("end anchor not found")
        x = seq[i:j + len(end)]
    else:
        x = seq[i:i + length]
    n = len(s)
    a = i + 1 if strand == "+" else n - (i + len(x)) + 1
    b = a + len(x) - 1
    return x, "%s:%s%d..%d" % (acc, "" if strand == "+" else "c", a, b), None

def found(acc, literal, min_hits=1):
    """short, defined sequences (promoters, sites, primer sites): the literal must occur in the named record"""
    s = record_seq(acc)
    n = len(re.findall("(?=%s)" % literal, s)) + len(re.findall("(?=%s)" % rc(literal), s))
    if n < min_hits:
        raise ValueError("%s not found in %s" % (literal[:20], acc))
    return literal, "%s (found %d x)" % (acc, n), None


# ---- elements whose boundaries are not annotated in their record: cut by coordinates, then checked against a second record
def _ident(a, b):
    return sum(x == y for x, y in zip(a, b)) / max(1, min(len(a), len(b)))

def ampr_promoter():
    seq, src, _ = region("J01749", "c4154..4258")
    fs = {(tt, loc): q for tt, loc, q, _ in features("J01749")}
    need = [("regulatory", "complement(4188..4194)"), ("regulatory", "complement(4161..4165)"), ("CDS", "complement(3293..4153)")]
    if not all(k in fs for k in need): raise ValueError("expected pBR322 annotations not found")
    return seq, src, ("regulatory", "contains the record's promoter P3 and Shine-Dalgarno site, ends where bla starts", {})

def puc_ori():
    seq, src, _ = region("L09137", "c867..1455")
    if len(seq) != 589: raise ValueError("length %d, expected 589" % len(seq))
    br = record_seq("J01749"); best = (0, None)
    for strand, ref in (("+", br), ("-", rc(br))):
        i = ref.find(seq[200:230])
        if i >= 0:
            a = i - 200
            if a >= 0 and a + 589 <= len(ref):
                best = max(best, (_ident(seq, ref[a:a + 589]), (strand, a)))
    ident, where = best
    if where is None or ident < 0.99: raise ValueError("does not match pBR322 closely enough (%.3f)" % ident)
    strand, a = where
    lo = a + 1 if strand == "+" else len(br) - (a + 589) + 1
    if not (lo <= 2535 <= lo + 588): raise ValueError("pBR322 origin position 2535 is outside the matched region")
    return seq, src, ("rep_origin", "589 bp, %.1f%% identical to pBR322 %d..%d, which holds the record's origin (2535)" % (ident * 100, lo, lo + 588), {})

def cmv_enhancer():
    enh, src, _ = region("U55762", "1..364")
    prom, _, _ = region("MZ220611", "2054..2257")
    pe = record_seq("U55762")
    if pe[364:568] != prom: raise ValueError("CMV promoter of pEGFP-N1 differs from the annotated one in pCMV-mCherry")
    cb = region("AF151088", "1..602")[0]
    if (enh + prom) not in cb: raise ValueError("enhancer + promoter not inside the CMV region of pCMV-BD")
    return enh, src, ("regulatory", "directly upstream of the annotated CMV promoter; enhancer + promoter found inside pCMV-BD CMV region 1..602", {})

E = []          # name, type, group, note, cutter
def add(name, typ, group, note, fn, kind="cds"):
    E.append(dict(name=name, type=typ, group=group, note=note, fn=fn, kind=kind))

R = lambda acc, spec: (lambda: region(acc, spec))
A = lambda acc, a, b=None, n=None: (lambda: anchored(acc, a, b, n))
F = lambda acc, lit, k=1: (lambda: found(acc, lit, k))

# ---- selection markers
add("AmpR", "CDS", "selection", "β-lactamase (TEM-1), ampicillin / carbenicillin resistance", R("J01749", "c3293..4153"))
add("AmpR promoter", "promoter", "selection", "promoter of the β-lactamase gene (105 bp upstream of bla)", ampr_promoter, "dna")
add("TetR", "CDS", "selection", "tetracycline efflux pump Tet(C) of pBR322", R("J01749", "86..1276"))
add("CmR", "CDS", "selection", "chloramphenicol acetyltransferase, as annotated in pKD3", R("AY048742", "c134..772"))
add("KanR/NeoR", "CDS", "selection", "aminoglycoside phosphotransferase aph(3')-II (nptII) of Tn5: kanamycin, neomycin, G418", R("V00618", "151..945"))
add("SpecR/StrepR", "CDS", "selection", "aminoglycoside adenylyltransferase aadA of Tn7: spectinomycin and streptomycin", R("X03043", "82..870"))
add("HygR", "CDS", "selection", "hygromycin B phosphotransferase (hph)", R("K01193", "211..1236"))
add("PuroR", "CDS", "selection", "puromycin N-acetyltransferase (pac)", R("M25346", "254..853"))
add("ZeoR", "CDS", "selection", "Sh ble, bleomycin / zeocin resistance", R("X52869", "3..377"))
add("sacB", "CDS", "selection", "levansucrase of Bacillus subtilis; sucrose sensitivity for counter-selection", R("X02730", "464..1885"))
# ---- origins and replication
add("pUC/pMB1 ori", "rep_origin", "origin", "high-copy ColE1-type origin (589 bp, as in pUC19)", puc_ori, "dna")
add("p15A ori", "rep_origin", "origin", "medium-copy p15A origin region, as annotated in pACYC184", R("X06403", "581..1493"), "dna")
add("f1 ori", "rep_origin", "origin", "f1 phage origin for single-strand production (456 bp)", R("U47295", "4072..4527"), "dna")
add("R6K γ ori", "rep_origin", "origin", "R6K origin; needs the π protein (pir), used in suicide vectors", R("AY048742", "1047..1446"), "dna")
add("RP4 oriT", "oriT", "origin", "origin of conjugative transfer of plasmid RP4 (70 bp)", R("FJ437239", "3454..3523"), "dna")
add("oriR101", "rep_origin", "origin", "temperature-sensitive pSC101 origin (with repA101)", R("AY048746", "4450..5190"), "dna")
add("RepA101(ts)", "CDS", "origin", "temperature-sensitive pSC101 replication protein", R("AY048746", "c3496..4446"))
add("pBBR1 Rep", "CDS", "origin", "replication protein of the broad-host-range plasmid pBBR1", R("X66730", "1793..2455"))
# ---- regulation
add("lacI", "CDS", "regulation", "lac repressor", R("J01636", "79..1161"))
add("lac promoter", "promoter", "regulation", "wild-type lac promoter (31 bp)", F("J01636", "TTTACACTTTATGCTTCCGGCTCGTATGTTG"), "dna")
add("lac operator", "protein_bind", "regulation", "lac operator O1 (21 bp), LacI binding site", F("J01636", "AATTGTGAGCGGATAACAATT"), "dna")
add("tac promoter", "promoter", "regulation", "hybrid trp-lac promoter, as annotated in pGEX-4T-1", R("U13853", "183..211"), "dna")
add("araC", "CDS", "regulation", "arabinose-responsive regulator AraC", R("AY048746", "c11..889"))
add("PBAD", "promoter", "regulation", "arabinose-inducible araBAD promoter, as annotated in pBAD24", R("X81837", "1250..1277"), "dna")
add("T7 promoter", "promoter", "regulation", "bacteriophage T7 class III promoter (19 bp)", F("V01146", "TAATACGACTCACTATAGG", 2), "dna")
add("T7 terminator", "terminator", "regulation", "bacteriophage T7 transcription terminator Tφ", F("V01146", "CTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG"), "dna")
add("T3 promoter", "promoter", "regulation", "bacteriophage T3 promoter (20 bp)", F("NC_003298", "AATTAACCCTCACTAAAGGG", 2), "dna")
add("SP6 promoter", "promoter", "regulation", "bacteriophage SP6 promoter (18 bp)", F("AY288927", "ATTTAGGTGACACTATAG", 2), "dna")
add("rrnB T1/T2 terminators", "terminator", "regulation", "E. coli rrnB transcription terminators (260 bp), as annotated in pKD3", R("AY048742", "2523..2782"), "dna")
add("SV40 polyA", "terminator", "regulation", "SV40 late polyadenylation signal (222 bp), as annotated in pGL3", R("U47295", "1772..1993"), "dna")
add("CMV enhancer", "regulatory", "regulation", "human cytomegalovirus immediate-early enhancer (first 364 bp, as in pEGFP-N1)", cmv_enhancer, "dna")
add("CMV promoter", "promoter", "regulation", "human cytomegalovirus immediate-early promoter (204 bp), as annotated in pCMV-mCherry", R("MZ220611", "2054..2257"), "dna")
add("SV40 promoter/ori", "promoter", "regulation", "SV40 early promoter with its 72-bp repeats and origin of replication, as annotated in pCMV-BD", R("AF151088", "2240..2631"), "dna")
# ---- sites and primer binding sites
add("FRT", "protein_bind", "site", "FLP recombinase target (34 bp)", F("AY048743", "GAAGTTCCTATTCTCTAGAAAGTATAGGAACTTC", 2), "dna")
add("loxP", "protein_bind", "site", "Cre recombinase target (34 bp)", F("X03453", "ATAACTTCGTATAATGTATGCTATACGAAGTTAT"), "dna")
add("M13 fwd", "primer_bind", "site", "M13 forward (-20) sequencing primer site", F("L09137", "GTAAAACGACGGCCAG"), "dna")
add("M13 rev", "primer_bind", "site", "M13 reverse sequencing primer site", F("L09137", "CAGGAAACAGCTATGAC"), "dna")
# ---- reporters and enzymes
add("EGFP", "CDS", "reporter", "enhanced green fluorescent protein", R("U55762", "679..1398"))
add("GFP", "CDS", "reporter", "wild-type Aequorea victoria green fluorescent protein", R("M62653", "26..742"))
add("mCherry", "CDS", "reporter", "monomeric red fluorescent protein mCherry (Shaner et al. 2004)", R("AY678264", "1..711"))
add("luc+", "CDS", "reporter", "firefly luciferase, codon-modified (pGL3)", R("U47295", "88..1740"))
add("lacZα", "CDS", "reporter", "α-complementing fragment of β-galactosidase (blue-white screening)", R("L09137", "c146..469"))
add("lacZ", "CDS", "reporter", "β-galactosidase", R("J01636", "1284..4358"))
add("GST", "CDS", "tag", "glutathione S-transferase of Schistosoma japonicum", R("U13853", "258..977"))

# ---- peptide tags and cleavage sites: defined by their amino-acid sequence, matched at the protein level (any codons)
for nm, pep, note in (
    ("6xHis", "HHHHHH", "polyhistidine tag"), ("FLAG", "DYKDDDDK", "FLAG epitope tag"), ("HA", "YPYDVPDYA", "influenza hemagglutinin epitope tag"),
    ("Myc", "EQKLISEEDL", "human c-Myc epitope tag"), ("V5", "GKPIPNPLLGLDST", "V5 epitope tag"), ("Strep-tag II", "WSHPQFEK", "Strep-tag II"),
    ("T7 tag", "MASMTGGQQMG", "T7 gene 10 leader tag"), ("TEV site", "ENLYFQG", "TEV protease cleavage site (cuts after Q)"),
    ("3C site", "LEVLFQGP", "human rhinovirus 3C (PreScission) cleavage site"), ("Thrombin site", "LVPRGS", "thrombin cleavage site"),
    ("Factor Xa site", "IEGR", "factor Xa cleavage site"), ("Enterokinase site", "DDDDK", "enteropeptidase cleavage site")):
    add(nm, "protein tag" if "site" not in nm else "protein_bind", "tag", note + " (amino-acid level)", (lambda p=pep: (p, "defined by peptide", None)), "pep")

out, fails, rows = [], [], []
START = ("ATG", "GTG", "TTG", "CTG")
for e in E:
    try:
        seq, src, ann = e["fn"]()
        kind = e["kind"]
        if kind == "pep":
            out.append(dict(n=e["name"], t=e["type"], g=e["group"], s=src, a=seq, c=e["note"]))
            rows.append((e["name"], e["type"], e["group"], "", "peptide", len(seq), "", e["note"]))
            continue
        said = ""
        if ann:
            said = "%s %s" % (ann[0], ann[1])
        if kind == "cds":
            prot = translate(seq)
            if seq[:3] in START: prot = "M" + prot[1:]          # alternative start codons are read as Met
            ok = len(seq) % 3 == 0 and seq[:3] in START and prot.endswith("*") and "*" not in prot[:-1]
            if not ok: raise ValueError("not a clean ORF (len %d, starts %s, protein %s...%s)" % (len(seq), seq[:3], prot[:8], prot[-5:]))
            if ann and ann[0] == "CDS" and ann[2].get("translation"):
                if ann[2]["translation"].replace(" ", "") != prot[:-1]:
                    raise ValueError("translation differs from the record's own /translation")
                said += " (translation identical to the record's)"
            print("  %-16s %5d bp  %4d aa  %s...%s  %s  [%s]" % (e["name"], len(seq), len(prot) - 1, prot[:10], prot[-5:], src, said))
        else:
            if src.find(":") > 0 and not ann and "found" not in src:
                raise ValueError("no feature in the record has exactly these coordinates")
            print("  %-16s %5d bp  %s  [%s]" % (e["name"], len(seq), src, said))
        out.append(dict(n=e["name"], t=e["type"], g=e["group"], s=src, d=seq, p=1 if kind == "cds" else 0, c=e["note"]))
        rows.append((e["name"], e["type"], e["group"], src, "DNA" + (" + protein" if kind == "cds" else ""), len(seq), said, e["note"]))
    except Exception as ex:
        fails.append((e["name"], str(ex)))

print("\n%d elements built, %d left out" % (len(out), len(fails)))
for n, m in fails: print("  LEFT OUT:", n, "-", m)

js = ["// Built-in common features. GENERATED by tools/make_feature_library.py from public sequence records: do not edit by hand.",
      "// n name, t feature type, g group, s source record and coordinates, d DNA, p 1 = also match at the protein level, a amino-acid sequence (tags), c note",
      "const COMMON_FEATURES = ["]
for o in out:
    js.append("  " + json.dumps(o, ensure_ascii=False, separators=(",", ":")) + ",")
js.append("];")
(ROOT / "src" / "js" / "30-common-features-data.js").write_text("\n".join(js) + "\n", encoding="utf-8")
(ROOT / "library").mkdir(exist_ok=True)
with open(ROOT / "library" / "common-features.tsv", "w", encoding="utf-8") as f:
    f.write("name\ttype\tgroup\tsource record and coordinates\tmatched as\tlength\tfeature annotated in the record\tnote\n")
    for r in rows: f.write("\t".join(str(x) for x in r) + "\n")
print("wrote src/js/30-common-features-data.js and library/common-features.tsv")
sys.exit(1 if fails else 0)
