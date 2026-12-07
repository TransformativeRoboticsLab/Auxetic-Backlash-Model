// Node entry point: require("./core") -> { geometry, lattice, solver, analysis, inverse, design }.
module.exports = {
  geometry: require("./geometry.js"),
  lattice: require("./lattice.js"),
  solver: require("./solver.js"),
  analysis: require("./analysis.js"),
  inverse: require("./inverse.js"),
  design: require("./design.js"),
  plot: require("./plot.js"),
  paper: require("./paper.js"),
};
