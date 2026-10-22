// Runs paper experiments off the main thread so the page stays responsive.
// Message in:  { id, exp, params, measured }
// Messages out: { id, progress } and { id, result } or { id, error }
/* global importScripts */
importScripts("../core/geometry.js", "../core/lattice.js", "../core/solver.js", "../core/analysis.js", "../core/plot.js", "../core/paper.js");

self.onmessage = (ev) => {
  const { id, exp, params, measured } = ev.data;
  try {
    const result = self.RAD.paper.runExperiment(exp, params, measured, (f) => self.postMessage({ id, progress: f }));
    self.postMessage({ id, result });
  } catch (err) {
    self.postMessage({ id, error: String(err && err.stack ? err.stack : err) });
  }
};
