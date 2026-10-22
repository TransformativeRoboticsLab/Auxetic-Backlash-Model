// Node entry point: require("./core") -> { geometry, lattice, solver, analysis, inverse }.
module.exports = {
  geometry: require("./geometry.js"),
  lattice: require("./lattice.js"),
  solver: require("./solver.js"),
  analysis: require("./analysis.js"),
  inverse: require("./inverse.js"),
  plot: require("./plot.js"),
  paper: require("./paper.js"),
};
