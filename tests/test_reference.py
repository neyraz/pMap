"""pMap against independent reference programs: Tm (Primer3) and restriction cut positions (Biopython / REBASE)."""
import json, sys
from helpers import *

ref = json.loads((DATA / "reference.json").read_text())
R = Report("Tm and restriction sites against Primer3 and Biopython")
with open_app() as (pg, errs):
    # --- Tm
    for salt, tol in (("SL98", 0.01), ("OW08", 0.05)):
        cases = [c for c in ref["tm"] if c["cond"]["salt"] == salt]
        worst = 0
        for c in cases:
            mine = pg.evaluate("([s, o]) => tmNN(s, o)", [c["seq"], c["cond"]])
            worst = max(worst, abs(mine - c["tm"]))
        R.check("Tm %s: %d oligos agree with Primer3 within %.2f °C" % (salt, len(cases), tol), worst <= tol, "largest difference %.4f" % worst)

    # --- restriction cut positions
    for case in ref["restriction"]:
        mine = pg.evaluate("""([seq, circ]) => {
            const d = newDoc({ seq, circular: circ }); const s = findEnzymeSites(d); const o = {};
            for (const nm in s) o[nm] = s[nm].map(x => x.cut + 1).sort((a, b) => a - b);   // 1-based: first base after the cut, as REBASE/Biopython count
            return o; }""", [case["seq"], case["circular"]])
        bad = []
        for nm, want in case["sites"].items():
            got = sorted(set(mine.get(nm, [])))
            # a site whose cut falls exactly at the end of a circular sequence is reported as n+1 by Biopython and as 1 by pMap
            n = len(case["seq"])
            norm = lambda L: sorted(set((p - 1) % n + 1 if case["circular"] else p for p in L))
            if norm(got) != norm(want): bad.append((nm, want, got))
        R.check("%s: %d enzymes, every cut position matches" % (case["label"], len(case["sites"])), not bad,
                "; ".join("%s want %s got %s" % (b[0], b[1][:4], b[2][:4]) for b in bad[:5]))
    R.check("no browser errors", not errs, errs[:2])
sys.exit(1 if R.done() else 0)
