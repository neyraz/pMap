# Changelog

## 2026-12-09

### Added
- **Command palette (Ctrl+K).** One box to reach every command: files, editing, views, panels, tools, settings. It also finds
  features by name, enzyme sites (jumps to the site), a base position (type a number) and the other open files.
  Arrow keys and Enter, Esc to close; commands you used last are listed first. A button next to Settings opens it too.
- **Cloning window** (toolbar: Cloning) with two tabs:
  - *Restriction–ligation*: pick a vector and an insert (a file, a selection, or a PCR product with primers), choose enzymes,
    and get the construct with every junction checked. Sticky and blunt ends; with two enzymes the cloning is directional, with one enzyme both orientations are offered.
  - *Golden Gate* (BsaI, BsmBI, BbsI, SapI): several parts in order, overhang checks, suggested overhangs, primers with the enzyme site
    and clamp, and a warning when a part already contains a site for the enzyme.
- **Allelic-exchange designer** for suicide plasmids such as pK18mobsacB: deletion or replacement of a gene or any range,
  homology arms on the correct sides for genes on either strand, the assembly primers (Gibson or In-Fusion), screening primers
  outside the arms that do not also match the donor plasmid, the expected PCR sizes for wild type and mutant, and the mutant locus as a new file.
- **Common features library** (56 parts: resistance genes, tags, promoters, terminators, origins, reporters, cloning sites) with protein-level matching, so a part is found
  even when the DNA was recoded. Scanning runs in a background worker, so large sequences do not freeze the window.
- **Save in place** (Chrome and Edge): Ctrl+S writes back into the file you opened; Save as; recent files remember where they came from.
- Tests (`tests/`), a build script (`build.py`) and the source in `src/`. See the README.

### Changed
- The wordmark and the tagline on the home screen now use the orange and blue of the logo instead of green, blue and pink
  (darker tones in the light theme and lighter ones in the dark theme, so the text stays readable). The feature tiles and the soft glow
  behind them follow the same two colours.

### Fixed
- Closing the auto-annotate window while it was still scanning left a script error in the console.

## Earlier
See the commit history (`git log`) for the work before this date.
