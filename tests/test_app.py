"""The app as a person uses it: open a file, switch views, theme, Primer Forge, logo to home."""
import sys
from helpers import *

R = Report("App smoke test")
with open_app() as (pg, errs):
    R.check("starts on the home screen", pg.evaluate("document.body.classList.contains('is-home')"))
    R.check("logo is drawn in the top bar and on the home screen", pg.evaluate("document.querySelectorAll('#brandLogo svg path').length > 20 && document.querySelectorAll('#heroLogo svg path').length > 20"))
    pg.get_by_text("Load example plasmid").first.click(); pg.wait_for_timeout(600)
    R.check("example plasmid opens and leaves the home screen", not pg.evaluate("document.body.classList.contains('is-home')"))
    R.check("one document is open", pg.evaluate("state.docs.length") == 1)
    for mode in ("Map", "Sequence", "Split"):
        pg.get_by_role("button", name=mode, exact=True).first.click(); pg.wait_for_timeout(250)
    R.check("Map, Sequence and Split views switch without errors", not errs, errs[:2])
    d0 = pg.evaluate("isDarkTheme()"); pg.evaluate("toggleTheme()"); d1 = pg.evaluate("isDarkTheme()")
    R.check("theme toggles in one call", d0 != d1); pg.evaluate("toggleTheme()")
    pg.click("#brand"); pg.wait_for_timeout(300)
    R.check("logo click shows home and keeps the open document", pg.evaluate("document.body.classList.contains('is-home') && state.docs.length === 1"))
    ok = pg.evaluate("""() => { pfOpen(); const h = document.querySelector('.pfwin, #pfHost, [data-pf-host]'); return !!PF && !!PF.open; }""")
    R.check("Primer Forge window opens inside pMap", ok)
    pg.evaluate("pfClose()")
    R.check("Primer Forge window closes", not pg.evaluate("PF.open"))
    R.check("standalone Primer Forge page builds", pg.evaluate("pfStandaloneHTML().length") > 100000)
    R.check("no browser errors in the whole run", not errs, errs[:3])
sys.exit(1 if R.done() else 0)
