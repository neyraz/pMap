"""Shared helpers for the pMap tests (Playwright for Python is a development tool only; the app itself has no dependencies)."""
import pathlib, sys, json, contextlib, threading, http.server, functools
from playwright.sync_api import sync_playwright

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "data"
APP = ROOT / "dist" / "pMap.html"          # the plain single file; run  python3 build.py --standalone  first

@contextlib.contextmanager
def open_app(width=1360, height=820, path=None, url=None):
    """Open the built app in a headless browser; yields (page, errors). errors collects console and page errors."""
    with sync_playwright() as p:
        b = p.chromium.launch()
        pg = b.new_page(viewport={"width": width, "height": height})
        errors = []
        pg.on("console", lambda m: errors.append(m.text) if m.type == "error" else None)
        pg.on("pageerror", lambda e: errors.append("PAGEERROR " + str(e)))
        pg.goto(url or ("file://" + str(path or APP)))
        pg.wait_for_selector("#brandLogo svg")
        try:
            yield pg, errors
        finally:
            b.close()

class Report:
    """Tiny test runner: check(name, ok, detail) prints a line and keeps score."""
    def __init__(self, title):
        self.title, self.fail, self.n = title, 0, 0
        print("\n== " + title)
    def check(self, name, ok, detail=""):
        self.n += 1
        if not ok: self.fail += 1
        print(("  ok    " if ok else "  FAIL  ") + name + ((" — " + str(detail)) if detail != "" else ""))
        return ok
    def done(self):
        print("  %d checks, %d failed" % (self.n, self.fail))
        return self.fail


@contextlib.contextmanager
def serve(directory=None):
    """Serve dist/ on a local web address (the File System Access API and service workers need http://localhost, not file://)."""
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(directory or ROOT / "dist"))
    class Quiet(handler.func):
        def log_message(self, *a): pass
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=str(directory or ROOT / "dist")))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try: yield "http://127.0.0.1:%d/pMap.html" % srv.server_address[1]
    finally: srv.shutdown()
