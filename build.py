#!/usr/bin/env python3
"""
Build pMap from the files in src/.

    python3 build.py                 writes index.html (the app plus the install-as-app extras for GitHub Pages)
    python3 build.py --standalone    writes dist/pMap.html (the plain single file, no install extras)

index.html and dist/pMap.html are single files: they need nothing else to run.
The order of the JavaScript files is the order listed in src/js/_order.txt.
"""
import sys, pathlib, re

ROOT = pathlib.Path(__file__).resolve().parent
SRC = ROOT / "src"

def read(rel):
    return (SRC / rel).read_text(encoding="utf-8")

def assemble():
    mods = [m for m in read("js/_order.txt").split("\n") if m.strip()]
    example, modules = mods[0], mods[1:]
    parts = [
        read("html/top.html"),
        read("css/pmap.css"),
        read("html/body.html"),
        "<script>",
        read("js/" + example),
        "</script>",
        "<script>",
        "'use strict';",
        "\n".join(read("js/" + m) for m in modules),
        read("html/bottom.html"),
    ]
    return "\n".join(parts)

# the extra lines that turn the single file into an installable web app (only used for the GitHub Pages copy)
PWA_HEAD = ('<link rel="manifest" href="manifest.webmanifest"><meta name="theme-color" content="#4a6ea8">'
            '<link rel="apple-touch-icon" href="icons/pmap-192.png"><link rel="icon" type="image/png" sizes="48x48" href="icons/pmap-48.png">')
PWA_TAIL = (SRC / "html" / "pwa-tail.html").read_text(encoding="utf-8") if (SRC / "html" / "pwa-tail.html").exists() else ""

def with_pwa(text):
    a = "<title>pMap</title>\n"
    assert text.count(a) == 1
    text = text.replace(a, a + PWA_HEAD + "\n", 1)
    b = "</body>"
    assert text.rstrip().endswith("</body>\n</html>") or text.rstrip().endswith("</html>")
    i = text.rindex(b)
    return text[:i] + PWA_TAIL + text[i:]

if __name__ == "__main__":
    html = assemble()
    if "--standalone" in sys.argv:
        out = ROOT / "dist" / "pMap.html"
        out.parent.mkdir(exist_ok=True)
        out.write_text(html, encoding="utf-8")
    else:
        out = ROOT / "index.html"
        out.write_text(with_pwa(html), encoding="utf-8")
    print("wrote", out.relative_to(ROOT), len(out.read_bytes()), "bytes")
