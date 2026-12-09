# pMap — Map. Edit. Visualize.

A plasmid map and sequence editor with **Primer Forge** built in, in a single web page.
Everything runs in your browser: your sequences are not uploaded anywhere (only the Import window
fetches records from NCBI, ENA, Addgene or a URL when you ask it to).

**Open pMap:** https://YOUR-USERNAME.github.io/pmap/

## What it does
- **Open and save** SnapGene `.dna`, GenBank, FASTA and EMBL files, plus sequencing traces (`.ab1`). Ctrl+S saves back into the file you opened (Chrome and Edge).
- **Map and sequence** views side by side: features, primers, restriction sites, ORFs, comments, base colours, translations, sequencing traces.
- **Common features:** one click finds resistance genes, tags, promoters, origins and other standard parts (56 in the built-in library, matched at DNA and protein level).
- **Primer Forge** is built in: PCR and sequencing primers, Tm, hairpins and dimers, PCR simulation.
- **Cloning** (toolbar button): restriction–ligation and Golden Gate (BsaI, BsmBI, BbsI, SapI), each producing the finished construct as a new file.
- **Assembly:** Gibson, In-Fusion and overlap-PCR designs with primers.
- **Allelic exchange:** designs the deletion or replacement construct for a suicide plasmid such as pK18mobsacB (arms, assembly primers, screening primers,
  expected PCR sizes for wild type and mutant).
- **Compare** two sequences, **export** figures as SVG or PNG, print with a title block.

The overhang advice in the Golden Gate tab (which overhangs to avoid, which to choose) is a set of rules of thumb, not a measured fidelity table.
Check an important design against a dedicated tool or the literature before ordering oligos.

## Find anything: Ctrl+K
Press **Ctrl+K** (or click the **>_** button at the top right, next to the gear) and type: a command ("golden gate", "export svg", "dark theme"), a feature name,
an enzyme name (jumps to its site), a base position (a number) or the name of another open file. Arrow keys and Enter; Esc closes. Press **?** for the shortcut sheet.

## Install it on your PC
1. Open the link above in **Microsoft Edge** or **Google Chrome**.
2. Click the **Install** icon at the right end of the address bar
   (Edge: *⋯ → More tools → Apps → Install this site as an app*; Chrome: *⋮ → Cast, save, and share → Install page as app…*).
3. pMap now has its own window, a Start-menu entry and a taskbar icon, and it **opens without internet**.
4. Optional: right-click a `.dna`, `.gb`, `.fasta` or `.ab1` file → **Open with** → **pMap**.

Uninstall: Edge → go to `edge://apps` → *Details* → *Uninstall*; Chrome → open pMap → *⋮* → *Uninstall pMap*.

## If installing pMap replaces another of your apps
Every app you host at `YOUR-USERNAME.github.io` shares one web address (origin). Chrome and Edge tell installed apps apart by the
`id` line in their `manifest.webmanifest`, and a relative id like `"./"` always becomes `https://YOUR-USERNAME.github.io/`, the same
for every app that uses it. pMap therefore has its own id, `pmap-plasmid-editor`. Give every other installable app of yours an id that is
different too (for example `"id": "phylosense"` in the PhyloSense manifest). If two apps already replaced each other:
uninstall them at `edge://apps` (or Chrome's `chrome://apps`), then open each one again and install it again.

## Use it without installing
Download `index.html` and double-click it. It works offline in any modern browser.

## Files
| File | What it is |
|---|---|
| `index.html` | pMap itself (the whole app, built from `src/`) |
| `manifest.webmanifest` | name, icons and file types for installing |
| `sw.js` | keeps a copy so the installed app opens offline; fetches updates when online |
| `icons/` | app icons |
| `.nojekyll` | tells GitHub Pages to publish the files as they are |
| `src/` | the source: `js/` modules (joined in the order of `js/_order.txt`), `css/`, `html/` |
| `build.py` | joins `src/` into `index.html` (and `dist/pMap.html`, the plain single file) |
| `library/` | the table behind the built-in common-features library |
| `tools/` | scripts that rebuild the feature library and the test reference data |
| `tests/` | automated tests (see below) |
| `CHANGELOG.md` | what changed |

## Updating
If you only want to use the app, replace `index.html` with the new version and commit. Installed copies pick up the new version the next time
they are opened online. When the list of files in `sw.js` changes, raise its `VERSION` number (it is `pmap-v4` now).

## Changing the app (optional)
Edit the files in `src/`, then run `python3 build.py`; this rewrites `index.html`. The app itself needs nothing installed and has no dependencies.
`python3 build.py --standalone` writes `dist/pMap.html`, the plain single file that the tests open.

## Tests
```
pip install playwright biopython primer3-py    # development only
playwright install chromium
python3 build.py --standalone
python3 tests/run_all.py
```
The tests open the built app in a headless browser and check it against independent references:
melting temperatures against Primer3, restriction sites against Biopython's REBASE data, and cloning and allelic-exchange products against
sequences worked out separately in Python (for example a Gibson assembly simulated from the primers). They also check file round trips and the dialogs.
Test sequences are public GenBank records: pBR322 (J01749), pUC19 (L09137) and pK18mobsacB (FJ437239) in `tests/data/`.
