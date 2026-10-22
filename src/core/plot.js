// Dependency-free SVG charts shared by the browser app and the CLI report.
// Text and axes use currentColor, so inline charts follow the page theme;
// standalone files get an explicit colour from the `ink` option.
(function (root) {
  "use strict";
  const RAD = (root.RAD = root.RAD || {});

  const PALETTE = ["#2f6fde", "#e0453a", "#2e9d6b", "#d9822b", "#8a4fd6", "#16a9c7", "#6b7280"];
  const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));

  function niceTicks(lo, hi, n = 5) {
    if (!(hi > lo)) { hi = lo + 1; }
    const span = hi - lo, raw = span / n, mag = 10 ** Math.floor(Math.log10(raw));
    const step = [1, 2, 2.5, 5, 10].map((k) => k * mag).find((s) => span / s <= n + 0.5) || 10 * mag;
    const out = [];
    for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9 * span; v += step) out.push(Math.abs(v) < 1e-12 * span ? 0 : v);
    return out;
  }
  const fmt = (v) => { const a = Math.abs(v); return a >= 1000 || (a > 0 && a < 0.01) ? v.toExponential(1) : String(+v.toFixed(3)); };

  function frame(o, xr, yr) {
    const W = o.width || 560, H = o.height || 300, L = 58, R = o.legendRight ? 130 : 14, T = o.title ? 30 : 12, B = 44;
    const sx = (v) => L + ((v - xr[0]) / (xr[1] - xr[0] || 1)) * (W - L - R);
    const sy = (v) => H - B - ((v - yr[0]) / (yr[1] - yr[0] || 1)) * (H - T - B);
    const ink = o.ink || "currentColor";
    let s = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="100%" role="img" aria-label="${esc(o.title || "chart")}" font-family="system-ui, -apple-system, Segoe UI, sans-serif" font-size="11" style="color:${o.ink || "inherit"};max-width:${W}px">`;
    if (o.title) s += `<text x="${L}" y="18" font-size="13" font-weight="600" fill="${ink}">${esc(o.title)}</text>`;
    for (const v of niceTicks(yr[0], yr[1])) {
      s += `<line x1="${L}" x2="${W - R}" y1="${sy(v)}" y2="${sy(v)}" stroke="${ink}" stroke-opacity="0.12"/>`;
      s += `<text x="${L - 6}" y="${sy(v) + 4}" text-anchor="end" fill="${ink}" fill-opacity="0.75">${fmt(v)}</text>`;
    }
    for (const v of niceTicks(xr[0], xr[1], 6)) {
      s += `<line x1="${sx(v)}" x2="${sx(v)}" y1="${H - B}" y2="${H - B + 4}" stroke="${ink}" stroke-opacity="0.5"/>`;
      s += `<text x="${sx(v)}" y="${H - B + 16}" text-anchor="middle" fill="${ink}" fill-opacity="0.75">${fmt(v)}</text>`;
    }
    s += `<line x1="${L}" x2="${W - R}" y1="${H - B}" y2="${H - B}" stroke="${ink}" stroke-opacity="0.5"/>`;
    if (o.xlabel) s += `<text x="${(L + W - R) / 2}" y="${H - 8}" text-anchor="middle" fill="${ink}">${esc(o.xlabel)}</text>`;
    if (o.ylabel) s += `<text transform="translate(14 ${(T + H - B) / 2}) rotate(-90)" text-anchor="middle" fill="${ink}">${esc(o.ylabel)}</text>`;
    return { s, sx, sy, W, H, L, R, T, B, ink };
  }

  function extent(arrs, pad = 0.05, force) {
    let lo = Infinity, hi = -Infinity;
    for (const a of arrs) for (const v of a) if (Number.isFinite(v)) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
    if (force) { if (Number.isFinite(force[0])) lo = force[0]; if (Number.isFinite(force[1])) hi = force[1]; }
    if (!Number.isFinite(lo)) { lo = 0; hi = 1; }
    if (hi - lo < 1e-12) { lo -= 0.5; hi += 0.5; }
    const p = (hi - lo) * pad;
    return [force && Number.isFinite(force[0]) ? lo : lo - p, force && Number.isFinite(force[1]) ? hi : hi + p];
  }

  // series: [{ name, x, y, color, dash, markers, line }] ; bands: [{ x, lo, hi, color }]
  // hlines: [{ y, label, color }]
  function linePlot(o) {
    const series = o.series || [], bands = o.bands || [];
    const xr = extent([...series.map((s) => s.x), ...bands.map((b) => b.x)], 0.02, o.xlim);
    const yr = extent([...series.map((s) => s.y), ...bands.map((b) => b.lo), ...bands.map((b) => b.hi), ...(o.hlines || []).map((h) => [h.y])], 0.06, o.ylim);
    const f = frame({ ...o, legendRight: series.length > 1 || bands.length }, xr, yr);
    let s = f.s;
    bands.forEach((b, k) => {
      const c = b.color || PALETTE[k % PALETTE.length];
      const pts = b.x.map((x, i) => `${f.sx(x)},${f.sy(b.hi[i])}`).concat(b.x.map((x, i) => `${f.sx(x)},${f.sy(b.lo[i])}`).reverse());
      s += `<polygon points="${pts.join(" ")}" fill="${c}" fill-opacity="0.15" stroke="none"/>`;
    });
    for (const h of o.hlines || []) {
      s += `<line x1="${f.L}" x2="${f.W - f.R}" y1="${f.sy(h.y)}" y2="${f.sy(h.y)}" stroke="${h.color || f.ink}" stroke-dasharray="4 3" stroke-opacity="0.7"/>`;
      if (h.label) s += `<text x="${f.W - f.R - 4}" y="${f.sy(h.y) - 4}" text-anchor="end" fill="${h.color || f.ink}" fill-opacity="0.8">${esc(h.label)}</text>`;
    }
    series.forEach((sr, k) => {
      const c = sr.color || PALETTE[k % PALETTE.length];
      const pts = sr.x.map((x, i) => [x, sr.y[i]]).filter(([x, y]) => Number.isFinite(x) && Number.isFinite(y));
      if (sr.line !== false && pts.length > 1) {
        s += `<polyline points="${pts.map(([x, y]) => `${f.sx(x).toFixed(1)},${f.sy(y).toFixed(1)}`).join(" ")}" fill="none" stroke="${c}" stroke-width="2"${sr.dash ? ` stroke-dasharray="${sr.dash}"` : ""}/>`;
      }
      if (sr.markers) {
        for (const [x, y] of pts) {
          s += sr.markers === "triangle"
            ? `<path d="M${f.sx(x)},${f.sy(y) - 4} l4,7 l-8,0 z" fill="${c}"/>`
            : `<circle cx="${f.sx(x)}" cy="${f.sy(y)}" r="3" fill="${c}"/>`;
        }
      }
    });
    const items = [...series.map((sr, k) => ({ name: sr.name, c: sr.color || PALETTE[k % PALETTE.length], dash: sr.dash })), ...bands.filter((b) => b.name).map((b, k) => ({ name: b.name, c: b.color || PALETTE[k % PALETTE.length], band: true }))];
    if (items.length > 1 || (items.length === 1 && items[0].name)) {
      items.forEach((it, k) => {
        const y = f.T + 6 + k * 16, x = f.W - f.R + 10;
        s += it.band ? `<rect x="${x}" y="${y - 5}" width="16" height="10" fill="${it.c}" fill-opacity="0.25"/>`
          : `<line x1="${x}" x2="${x + 16}" y1="${y}" y2="${y}" stroke="${it.c}" stroke-width="2"${it.dash ? ` stroke-dasharray="${it.dash}"` : ""}/>`;
        s += `<text x="${x + 22}" y="${y + 4}" fill="${f.ink}">${esc(it.name || "")}</text>`;
      });
    }
    return s + "</svg>";
  }

  const RAMPS = {
    // blue (contracted, alpha = 1) -> red (expanded, alpha = 2), as in the paper's Fig. 3
    alpha: [[0.17, 0.35, 0.75], [0.45, 0.68, 0.92], [0.93, 0.93, 0.9], [0.96, 0.6, 0.42], [0.78, 0.16, 0.14]],
    viridis: [[0.267, 0.005, 0.329], [0.229, 0.322, 0.546], [0.128, 0.567, 0.551], [0.369, 0.789, 0.383], [0.993, 0.906, 0.144]],
  };
  function ramp(name, t) {
    const st = RAMPS[name] || RAMPS.viridis, u = Math.max(0, Math.min(1, t)) * (st.length - 1);
    const k = Math.min(st.length - 2, Math.floor(u)), fr = u - k;
    const c = st[k].map((v, i) => Math.round(255 * (v + (st[k + 1][i] - v) * fr)));
    return `rgb(${c.join(",")})`;
  }

  // z[row][col]; x: column coordinates, y: row coordinates (optional)
  function heatmap(o) {
    const z = o.z, rows = z.length, cols = rows ? z[0].length : 0;
    const flat = z.flat().filter(Number.isFinite);
    const zr = o.zlim || [Math.min(...flat), Math.max(...flat)];
    const W = o.width || 560, H = o.height || Math.min(420, 80 + rows * Math.max(10, Math.min(28, 440 / cols))), L = 58, R = 76, T = o.title ? 30 : 12, B = 44;
    const cw = (W - L - R) / cols, ch = (H - T - B) / rows;
    const ink = o.ink || "currentColor";
    let s = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="100%" role="img" aria-label="${esc(o.title || "heatmap")}" font-family="system-ui, -apple-system, Segoe UI, sans-serif" font-size="11" style="color:${o.ink || "inherit"};max-width:${W}px">`;
    if (o.title) s += `<text x="${L}" y="18" font-size="13" font-weight="600" fill="${ink}">${esc(o.title)}</text>`;
    for (let r = 0; r < rows; r += 1) {
      for (let c = 0; c < cols; c += 1) {
        const v = z[r][c];
        if (!Number.isFinite(v)) continue;
        const yy = T + (rows - 1 - r) * ch;
        s += `<rect x="${(L + c * cw).toFixed(1)}" y="${yy.toFixed(1)}" width="${(cw + 0.4).toFixed(1)}" height="${(ch + 0.4).toFixed(1)}" fill="${ramp(o.colormap || "viridis", (v - zr[0]) / (zr[1] - zr[0] || 1))}"/>`;
        if (o.marks && o.marks[r] && o.marks[r][c]) s += `<rect x="${(L + c * cw + 1.5).toFixed(1)}" y="${(yy + 1.5).toFixed(1)}" width="${(cw - 3).toFixed(1)}" height="${(ch - 3).toFixed(1)}" fill="none" stroke="${o.marks[r][c]}" stroke-width="2"/>`;
        if (o.labels && cw > 22 && ch > 12) s += `<text x="${L + (c + 0.5) * cw}" y="${yy + ch / 2 + 4}" text-anchor="middle" font-size="9" fill="#111">${esc(o.labels(v, r, c))}</text>`;
      }
    }
    const xs = o.x || Array.from({ length: cols }, (_, i) => i), ys = o.y || Array.from({ length: rows }, (_, i) => i);
    const xt = Math.max(1, Math.ceil(cols / 8)), yt = Math.max(1, Math.ceil(rows / 8));
    for (let c = 0; c < cols; c += xt) s += `<text x="${L + (c + 0.5) * cw}" y="${H - B + 14}" text-anchor="middle" fill="${ink}" fill-opacity="0.75">${fmt(xs[c])}</text>`;
    for (let r = 0; r < rows; r += yt) s += `<text x="${L - 6}" y="${T + (rows - 1 - r + 0.5) * ch + 4}" text-anchor="end" fill="${ink}" fill-opacity="0.75">${fmt(ys[r])}</text>`;
    if (o.xlabel) s += `<text x="${(L + W - R) / 2}" y="${H - 8}" text-anchor="middle" fill="${ink}">${esc(o.xlabel)}</text>`;
    if (o.ylabel) s += `<text transform="translate(14 ${(T + H - B) / 2}) rotate(-90)" text-anchor="middle" fill="${ink}">${esc(o.ylabel)}</text>`;
    // colour bar
    const bx = W - R + 18, bh = H - T - B;
    for (let k = 0; k < 40; k += 1) s += `<rect x="${bx}" y="${(T + bh * (1 - (k + 1) / 40)).toFixed(1)}" width="12" height="${(bh / 40 + 0.5).toFixed(1)}" fill="${ramp(o.colormap || "viridis", (k + 0.5) / 40)}"/>`;
    s += `<text x="${bx + 16}" y="${T + 8}" fill="${ink}">${fmt(zr[1])}</text><text x="${bx + 16}" y="${T + bh}" fill="${ink}">${fmt(zr[0])}</text>`;
    if (o.zlabel) s += `<text transform="translate(${bx + 6} ${T + bh + 18})" text-anchor="middle" fill="${ink}" font-size="10">${esc(o.zlabel)}</text>`;
    return s + "</svg>";
  }

  RAD.plot = { linePlot, heatmap, ramp, PALETTE, niceTicks };
  if (typeof module !== "undefined" && module.exports) module.exports = RAD.plot;
})(typeof window === "undefined" ? globalThis : window);
