#!/usr/bin/env python3
"""
One-off helper, kept for the record: splits a built pMap.html back into the source tree
(src/css, src/html, src/js).  It was used to recover the sources after the original
folder was lost.  Normal work does not need it: edit the files in src/ and run build.py.

    python3 tools/split_built.py path/to/pMap.html
"""
import sys, pathlib, re

built = pathlib.Path(sys.argv[1]).read_text(encoding="utf-8")
lines = built.split("\n")              # keeps every character: "\n".join(lines) == built
root = pathlib.Path(__file__).resolve().parent.parent / "src"

def grab(a, b):                        # 1-based, inclusive
    return "\n".join(lines[a - 1:b])

def put(rel, text):
    p = root / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    print("%-34s %8d chars" % (rel, len(text)))

# find the structural lines instead of trusting fixed numbers
def find(pred, start=0):
    for i in range(start, len(lines)):
        if pred(lines[i]):
            return i + 1
    raise SystemExit("not found")

style_open = find(lambda s: s == "<style>")
style_close = find(lambda s: s == "</style>", style_open)
script1_open = find(lambda s: s == "<script>", style_close)
script1_close = find(lambda s: s == "</script>", script1_open)
script2_open = find(lambda s: s == "<script>", script1_close)
script2_close = max(i + 1 for i, l in enumerate(lines) if l == "</script>")   # the last </script> line closes the main script
assert lines[script2_close] == "</body>"

put("html/top.html", grab(1, style_open))
put("css/pmap.css", grab(style_open + 1, style_close - 1))
put("html/body.html", grab(style_close, script1_open - 1))
put("js/00-example.js", grab(script1_open + 1, script1_close - 1))
assert lines[script2_open] == "'use strict';"

# modules start at the "/* ====" banner line; the title is on the next line
starts = [i + 1 for i in range(script2_open, script2_close) if lines[i].startswith("/* ====") and "/* ====" in lines[i]]
banners = []
for s in starts:
    title = lines[s].strip()                          # the line after the banner rule
    banners.append((s, title))

def slug(t):
    t = t.split(":")[0].split("—")[0]
    return re.sub(r"[^a-z0-9]+", "-", t.lower()).strip("-")

# top-level modules are the ones whose title is all caps / known; sub-sections of Primer Forge ("1. UTILITIES") stay inside the bundle
top = []
for s, t in banners:
    if re.match(r"^\d+[a-z]?\.\s", t):
        continue
    top.append((s, t))
# the Primer Forge bundle banner and its closing "PRIMER FORGE IN pMAP" banner are both top level
names = {}
order = []
for i, (s, t) in enumerate(top):
    order.append(s)
order.append(script2_close)                          # end of the last module (exclusive of </script>)

print("modules found:", len(top))
index = []
for n, (s, t) in enumerate(top):
    a, b = s, order[n + 1] - 1
    name = "%02d-%s.js" % (n + 1, slug(t)[:28] or "module")
    put("js/" + name, grab(a, b if n + 1 < len(top) else script2_close - 1))
    index.append(name)

# the lines between 'use strict' and the first banner (if any) go with the first module
first = top[0][0]
if first != script2_open + 2:
    raise SystemExit("unexpected text before the first module: lines %d-%d" % (script2_open + 2, first - 1))

put("html/bottom.html", grab(script2_close, len(lines)))
(root / "js" / "_order.txt").write_text("\n".join(["00-example.js"] + index) + "\n", encoding="utf-8")
print("done")
