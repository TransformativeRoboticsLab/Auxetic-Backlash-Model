// Minimal canvas charts for the die-off profile and the hysteresis trace.
(function (root) {
  "use strict";
  const RAD = (root.RAD = root.RAD || {});

  function palette() {
    const css = getComputedStyle(document.documentElement);
    return {
      ink: css.getPropertyValue("--ink").trim() || "#1d2330",
      muted: css.getPropertyValue("--muted").trim() || "#5d6677",
      line: css.getPropertyValue("--line").trim() || "#d9dde4",
      accent: css.getPropertyValue("--accent").trim() || "#2f6fde",
    };
  }

  function setup(canvas) {
    const dpr = Math.min(root.devicePixelRatio || 1, 2);
    const w = canvas.clientWidth || canvas.width, h = canvas.height;
    if (canvas.width !== Math.round(w * dpr)) { canvas.width = Math.round(w * dpr); canvas.style.height = `${h}px`; }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(canvas.width / w, 0, 0, canvas.width / w, 0, 0);
    ctx.clearRect(0, 0, w, h);
    return { ctx, w, h: canvas.height / (canvas.width / w) };
  }

  // Axes with nice-ish bounds; returns mapping functions.
  function axes(ctx, w, h, xr, yr, xlabel, ylabel, colors) {
    const L = 38, R = 8, T = 8, B = 26;
    const sx = (v) => L + ((v - xr[0]) / (xr[1] - xr[0] || 1)) * (w - L - R);
    const sy = (v) => h - B - ((v - yr[0]) / (yr[1] - yr[0] || 1)) * (h - T - B);
    ctx.strokeStyle = colors.line; ctx.lineWidth = 1;
    ctx.fillStyle = colors.muted; ctx.font = "10px system-ui, sans-serif";
    for (let k = 0; k <= 4; k += 1) {
      const vy = yr[0] + ((yr[1] - yr[0]) * k) / 4;
      ctx.beginPath(); ctx.moveTo(L, sy(vy)); ctx.lineTo(w - R, sy(vy)); ctx.stroke();
      ctx.textAlign = "right"; ctx.fillText(vy.toFixed(Math.abs(yr[1] - yr[0]) < 4 ? 2 : 1), L - 4, sy(vy) + 3);
    }
    for (let k = 0; k <= 4; k += 1) {
      const vx = xr[0] + ((xr[1] - xr[0]) * k) / 4;
      ctx.textAlign = "center"; ctx.fillText(vx.toFixed(Math.abs(xr[1] - xr[0]) < 8 ? 1 : 0), sx(vx), h - B + 12);
    }
    ctx.fillText(xlabel, (L + w - R) / 2, h - 2);
    ctx.save(); ctx.translate(10, (T + h - B) / 2); ctx.rotate(-Math.PI / 2); ctx.fillText(ylabel, 0, 0); ctx.restore();
    return { sx, sy };
  }

  function dieOff(canvas, profile) {
    const colors = palette();
    const { ctx, w, h } = setup(canvas);
    if (!profile || !profile.length) return;
    const xs = profile.map((p) => p.distance), ys = profile.map((p) => p.maxAbsDq);
    const ymax = Math.max(0.5, ...ys) * 1.1;
    const { sx, sy } = axes(ctx, w, h, [0, Math.max(1, ...xs)], [0, ymax], "grid distance from selected cell", "max |Δq| °", colors);
    ctx.strokeStyle = colors.accent; ctx.lineWidth = 2; ctx.beginPath();
    profile.forEach((p, i) => (i ? ctx.lineTo(sx(p.distance), sy(p.maxAbsDq)) : ctx.moveTo(sx(p.distance), sy(p.maxAbsDq))));
    ctx.stroke();
    ctx.fillStyle = colors.accent;
    profile.forEach((p) => { ctx.beginPath(); ctx.arc(sx(p.distance), sy(p.maxAbsDq), 3, 0, Math.PI * 2); ctx.fill(); });
  }

  function hysteresis(canvas, points) {
    const colors = palette();
    const { ctx, w, h } = setup(canvas);
    if (!points || points.length < 2) {
      ctx.fillStyle = colors.muted; ctx.font = "11px system-ui, sans-serif"; ctx.textAlign = "center";
      ctx.fillText("Shift-click a cell to set a probe, then sweep", w / 2, h / 2);
      return;
    }
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const [a, b] of points) { x0 = Math.min(x0, a); x1 = Math.max(x1, a); y0 = Math.min(y0, b); y1 = Math.max(y1, b); }
    const padX = Math.max(0.5, (x1 - x0) * 0.05), padY = Math.max(0.5, (y1 - y0) * 0.05);
    const { sx, sy } = axes(ctx, w, h, [x0 - padX, x1 + padX], [y0 - padY, y1 + padY], "selected cell angle °", "probe angle °", colors);
    ctx.strokeStyle = colors.accent; ctx.lineWidth = 1.6; ctx.beginPath();
    points.forEach(([a, b], i) => (i ? ctx.lineTo(sx(a), sy(b)) : ctx.moveTo(sx(a), sy(b))));
    ctx.stroke();
    const [la, lb] = points[points.length - 1];
    ctx.fillStyle = colors.ink; ctx.beginPath(); ctx.arc(sx(la), sy(lb), 3.5, 0, Math.PI * 2); ctx.fill();
  }

  function history(canvas, values) {
    const colors = palette();
    const { ctx, w, h } = setup(canvas);
    if (!values || !values.length) return;
    const ymax = Math.max(...values) * 1.1 || 1;
    const { sx, sy } = axes(ctx, w, h, [0, Math.max(1, values.length - 1)], [0, ymax], "stage (initial, refinement…)", "RMS mm", colors);
    ctx.strokeStyle = colors.accent; ctx.lineWidth = 2; ctx.beginPath();
    values.forEach((v, i) => (i ? ctx.lineTo(sx(i), sy(v)) : ctx.moveTo(sx(i), sy(v))));
    ctx.stroke();
    ctx.fillStyle = colors.accent;
    values.forEach((v, i) => { ctx.beginPath(); ctx.arc(sx(i), sy(v), 3, 0, Math.PI * 2); ctx.fill(); });
  }

  RAD.charts = { dieOff, hysteresis, history };
})(window);
