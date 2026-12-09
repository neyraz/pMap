/* ============================================================
   BRAND: pMap logo, favicon and home-screen illustration
   ============================================================ */
// Logo: a circular plasmid drawn as a double helix, one orange strand and one blue strand.
// The two strands trade places eight times around the ring. Where they cross, the strand in front
// is drawn on top of the one behind it. Short bars between the strands are the base pairs.
// Two versions come from the same drawing: "full" (shading and four base pairs per gap) for large
// sizes, and "small" (flat, thicker strands, one base pair per gap) for the top bar and the tab icon.
const LOGO_PAL = { A: ['#F59A23', '#A94F08', '#FFC783', '#FFE0AE'], B: ['#3A72D4', '#173B8C', '#9DBEF4', '#B7D1FA'] }; // fill, outline, base-pair tint, highlight
const LOGO_VARIANTS = {
  full:  { a: 52, h0: 12.5, hmin: 0.62, edge: 3.0, rungW: 4.6, rungs: [0.2, 0.4, 0.6, 0.8], shade: true,  n: 14, dec: 2 },
  small: { a: 54, h0: 19,   hmin: 0.72, edge: 5.2, rungW: 9,   rungs: [0.5],                 shade: false, n: 10, dec: 1 }
};
const LOGO_CACHE = {};
function helixLogoBody(name) {
  if (LOGO_CACHE[name]) return LOGO_CACHE[name];
  const v = LOGO_VARIANTS[name], PI = Math.PI, K = 4, CX = 256, CY = 256, R = 146, EPS = 0.09;
  const f = x => String(+x.toFixed(v.dec));
  const xy = p => f(p[0]) + ' ' + f(p[1]);
  const pos = (phi, s) => { const th = phi / K, rho = R + s * v.a * Math.sin(phi); return [CX + rho * Math.cos(th), CY + rho * Math.sin(th)]; };
  const nor = (phi, s) => {
    const th = phi / K, rho = R + s * v.a * Math.sin(phi), dr = s * v.a * Math.cos(phi);
    const dx = dr * Math.cos(th) - rho * Math.sin(th) / K, dy = dr * Math.sin(th) + rho * Math.cos(th) / K, L = Math.hypot(dx, dy);
    return [-dy / L, dx / L];
  };
  const half = phi => v.h0 * (v.hmin + (1 - v.hmin) * Math.abs(Math.cos(phi)));
  const across = (phi, s, u) => { const p = pos(phi, s), q = nor(phi, s), o = half(phi) * (1 - 2 * u); return [p[0] + q[0] * o, p[1] + q[1] * o]; };
  const steps = (a0, a1) => Array.from({ length: v.n + 1 }, (_, i) => a0 + (a1 - a0) * i / v.n);
  // smooth curve through points (Catmull-Rom turned into cubic Bezier segments)
  const curve = (pts, move = true) => {
    let d = (move ? 'M' : 'L') + xy(pts[0]);
    for (let i = 0; i < pts.length - 1; i++) {
      const p0 = pts[Math.max(i - 1, 0)], p1 = pts[i], p2 = pts[i + 1], p3 = pts[Math.min(i + 2, pts.length - 1)];
      d += 'C' + xy([p1[0] + (p2[0] - p0[0]) / 6, p1[1] + (p2[1] - p0[1]) / 6]) + ' ' + xy([p2[0] - (p3[0] - p1[0]) / 6, p2[1] - (p3[1] - p1[1]) / 6]) + ' ' + xy(p2);
    }
    return d;
  };
  const edge = (a0, a1, s, u) => steps(a0, a1).map(p => across(p, s, u));
  const lens = (c, s, uc, hw, power) => {          // a lens-shaped highlight or shadow that fades out at both ends
    const ps = steps(c - PI / 2, c + PI / 2), top = [], bot = [];
    for (const p of ps) { const t = Math.pow(Math.max(0, Math.cos(p - c)), power); top.push(across(p, s, uc - hw * t)); bot.push(across(p, s, uc + hw * t)); }
    return curve(top) + curve(bot.reverse(), false) + 'Z';
  };
  const back = [], front = [];
  for (let j = 0; j < 8; j++) {
    const c = j * PI;
    for (const [nm, s, isFront] of (j % 2 ? [['B', -1, true], ['A', 1, false]] : [['A', 1, true], ['B', -1, false]])) {
      const [fill, line, , hi] = LOGO_PAL[nm];
      const a0 = c - PI / 2 - (isFront ? EPS : 0), a1 = c + PI / 2 + (isFront ? EPS : 0);
      let g = `<path d="${curve(edge(a0, a1, s, 0)) + curve(edge(a0, a1, s, 1).reverse(), false)}Z" fill="${fill}"/>`;
      if (v.shade) g += isFront
        ? `<path d="${lens(c, s, 0.30, 0.17, 0.7)}" fill="${hi}" opacity=".62"/><path d="${lens(c, s, 0.84, 0.14, 0.7)}" fill="#000" opacity=".13"/>`
        : `<path d="${lens(c, s, 0.58, 0.40, 1.3)}" fill="#000" opacity=".15"/>`;
      g += `<path d="${curve(edge(a0, a1, s, 0))}" fill="none" stroke="${line}" stroke-width="${v.edge}" stroke-linejoin="round"/>`
        + `<path d="${curve(edge(a0, a1, s, 1))}" fill="none" stroke="${line}" stroke-width="${v.edge}" stroke-linejoin="round"/>`;
      (isFront ? front : back).push(g);
    }
  }
  let ra = '', rb = '';              // base pairs: orange half + blue half, drawn first so both strands cover their ends
  for (let n = 0; n < 8; n++) for (const t of v.rungs) {
    const phi = (n + t) * PI, pa = pos(phi, 1), pb = pos(phi, -1), pm = [(pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2];
    ra += `M${xy(pa)}L${xy(pm)}`; rb += `M${xy(pm)}L${xy(pb)}`;
  }
  const w1 = f(v.rungW + 3.2), w2 = f(v.rungW);
  return LOGO_CACHE[name] = `<g fill="none"><path d="${ra}" stroke="${LOGO_PAL.A[1]}" stroke-width="${w1}"/><path d="${rb}" stroke="${LOGO_PAL.B[1]}" stroke-width="${w1}"/>`
    + `<path d="${ra}" stroke="${LOGO_PAL.A[2]}" stroke-width="${w2}"/><path d="${rb}" stroke="${LOGO_PAL.B[2]}" stroke-width="${w2}"/></g>${back.join('')}${front.join('')}`;
}
// id and line are kept so every existing call keeps working; the logo carries its own colours and reads on light and dark.
function logoSVG(id = 'lg', size = 32, line = null) {
  return `<svg viewBox="0 0 512 512" width="${size}" height="${size}" xmlns="http://www.w3.org/2000/svg" aria-hidden="true">${helixLogoBody(size < 56 ? 'small' : 'full')}</svg>`;
}
function installFavicon() {
  try { const l = document.createElement('link'); l.rel = 'icon'; l.type = 'image/svg+xml'; l.href = 'data:image/svg+xml;base64,' + btoa(logoSVG('fav', 32)); document.head.appendChild(l); } catch (e) { }
}

// Home-screen illustration: an example plasmid drawn in the app's style.
function heroSVG() {
  const C = 260, R = 168, T = 22, n = 4000;
  const ang = p => p / n * 2 * Math.PI - Math.PI / 2;
  const pt = (r, a) => `${(C + r * Math.cos(a)).toFixed(1)},${(C + r * Math.sin(a)).toFixed(1)}`;
  const band = (r, p0, p1, strand, fill, th = T) => {
    const a0 = ang(p0), a1 = ang(p1), ro = r + th / 2, ri = r - th / 2; const aw = Math.min((th > 10 ? 13 : 8) / r, (a1 - a0) * 0.5);
    let b0 = a0, b1 = a1; if (strand === 1) b1 -= aw; if (strand === -1) b0 += aw; const big = b1 - b0 > Math.PI ? 1 : 0;
    let d = `M${pt(ro, b0)} A${ro},${ro} 0 ${big} 1 ${pt(ro, b1)}`; if (strand === 1) d += ` L${pt(r, a1)}`;
    d += ` L${pt(ri, b1)} A${ri},${ri} 0 ${big} 0 ${pt(ri, b0)}`; if (strand === -1) d += ` L${pt(r, a0)}`;
    return `<path d="${d} Z" fill="${fill}" stroke="${shadeHex(fill, -0.3)}" stroke-width="${th > 10 ? 1 : 0.6}"/>`;
  };
  const label = (r, p0, p1, text, id) => { const a0 = ang(p0), a1 = ang(p1), mid = (a0 + a1) / 2, bottom = Math.sin(mid) > 0.05; const d = bottom ? `M${pt(r, a1)} A${r},${r} 0 0 0 ${pt(r, a0)}` : `M${pt(r, a0)} A${r},${r} 0 0 1 ${pt(r, a1)}`; return `<path id="${id}" d="${d}" fill="none"/><text font-size="13" font-weight="600" fill="#1e2834" dominant-baseline="central"><textPath href="#${id}" startOffset="50%" text-anchor="middle">${text}</textPath></text>`; };
  const feats = [
    [180, 560, 1, '#9fcf9a', 'lacZα'], [1180, 1770, 1, '#efcf95', 'ori'], [1960, 2820, -1, '#8fb5de', 'AmpR'], [2840, 2950, -1, '#b9d48a', ''], [3260, 3716, -1, '#c4b5e3', 'f1 ori'], [580, 700, -1, '#e3a4a6', '']
  ];
  const enz = [['EcoRI', 236], ['SacI', 262], ['KpnI', 288], ['BamHI', 314], ['XbaI', 340], ['SalI', 366], ['PstI', 392], ['HindIII', 430]];
  let s = `<svg viewBox="-64 0 650 520" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Illustration of a plasmid map with features and restriction sites">`;
  s += `<circle cx="${C}" cy="${C}" r="${R + 64}" fill="none" style="stroke:var(--line)" stroke-dasharray="2 7"/>`;
  s += `<g class="hero-scan"><path d="M${C},${C} L${pt(R + 40, ang(0))} A${R + 40},${R + 40} 0 0 1 ${pt(R + 40, ang(420))} Z" style="fill:var(--accent)" opacity=".10"/></g>`;
  s += `<circle cx="${C}" cy="${C}" r="${R}" fill="none" style="stroke:var(--ink2)" stroke-width="2"/><circle cx="${C}" cy="${C}" r="${R - 4}" fill="none" style="stroke:var(--line2)" stroke-width="1.2"/>`;
  for (let p = 0; p < n; p += 500) { const a = ang(p); const [x1, y1] = pt(R - T / 2 - 9, a).split(','), [x2, y2] = pt(R - T / 2 - 15, a).split(','); s += `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" style="stroke:var(--faint)"/>`; const lbl = p === 0 ? '1' : fmt(p); const rt = R - T / 2 - 21 - Math.abs(Math.cos(a)) * lbl.length * 3.2 - Math.abs(Math.sin(a)) * 6; const [x, y] = pt(rt, a).split(','); s += `<text x="${x}" y="${y}" font-size="11" text-anchor="middle" dominant-baseline="central" style="fill:var(--muted)">${lbl}</text>`; }
  feats.forEach(([p0, p1, st, col]) => { s += band(R, p0, p1, st, col); });
  s += band(R - T - 6, 236, 430, 0, '#94d0cb');
  feats.forEach(([p0, p1, , , t], i) => { if (t) s += label(R, p0, p1, t, 'hl' + i); });
  // enzyme ticks and a fanned label column
  enz.forEach(([nm, p], i) => {
    const a = ang(p); const [x1, y1] = pt(R - 8, a).split(','), [x2, y2] = pt(R + 9, a).split(',');
    s += `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" style="stroke:var(--enz)" stroke-width="1.4"/>`;
    const ly = 34 + i * 19, lx = 452; const [ex, ey] = pt(R + 30, a).split(',');
    s += `<polyline points="${x2},${y2} ${ex},${ey} ${lx - 4},${ly}" fill="none" style="stroke:var(--enz)" stroke-opacity=".45"/><text x="${lx}" y="${ly}" font-size="12.5" dominant-baseline="central" style="fill:var(--enz)" font-weight="${i === 3 ? 650 : 400}">${nm}</text>`;
  });
  [['lac promoter', 640, [466, 214]], ['AmpR promoter', 2895, null]].forEach(([t, p, at]) => { const a = ang(p); const [x1, y1] = pt(R + T / 2 + 2, a).split(','); const [x2, y2] = at || pt(R + 44, a).split(',').map(Number); const right = +x2 >= C; s += `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" style="stroke:var(--ink2)" stroke-opacity=".45"/><text x="${+x2 + (right ? 6 : -6)}" y="${y2}" font-size="12.5" font-weight="600" text-anchor="${right ? 'start' : 'end'}" dominant-baseline="central" style="fill:var(--ink)">${t}</text>`; });
  // primer arrows
  [[900, 1080, 1], [2380, 2560, -1]].forEach(([p0, p1, st]) => { s += band(R + T / 2 + 12, p0, p1, st, '#4e9a74', 5); });
  s += `<text x="${C}" y="${C - 10}" text-anchor="middle" font-size="26" font-weight="750" style="fill:var(--ink)">pDemo-1</text><text x="${C}" y="${C + 20}" text-anchor="middle" font-size="15" style="fill:var(--muted)">4,000 bp · example</text>`;
  return s + '</svg>';
}
function shadeHex(hex, f) { const c = hex.replace('#', ''); const v = [0, 2, 4].map(i => parseInt(c.substr(i, 2), 16)).map(x => f < 0 ? x * (1 + f) : x + (255 - x) * f); return '#' + v.map(x => Math.round(Math.max(0, Math.min(255, x))).toString(16).padStart(2, '0')).join(''); }
