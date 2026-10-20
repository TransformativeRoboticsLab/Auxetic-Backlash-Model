// RAD cell geometry: two stacked, four-fold symmetric cross bodies per cell.
// Lengths are millimetres, angles radians. Values follow the V2 CAD constants
// (agent-context/cell-dynamics-architecture/specs/geometry_and_state.md).
(function (root) {
  "use strict";
  const RAD = (root.RAD = root.RAD || {});

  const DEFAULT_GEOMETRY = Object.freeze({
    siteRadius: 22.1, // centre to arm-hole site
    armWidth: 5.4,
    padRadius: 4.9,
    hubRadius: 4.6,
    thickness: 4.0, // per cross layer
    holeDiameter: 3.4,
    pinDiameter: 3.4, // equal to hole -> no clearance
    pinAxialPlay: 0.5, // mm, axial play e: stacked plates may separate this far along a pin
    hubHoleDiameter: null, // centre (top/bottom) pin; null = same as the arm holes
    hubPinDiameter: null,
  });

  const SITES = Object.freeze(["east", "north", "west", "south"]);
  const SITE_ANGLE = Object.freeze({ east: 0, north: Math.PI / 2, west: Math.PI, south: -Math.PI / 2 });
  // Rotating a cross by +90 deg maps each site label onto the next one.
  const SITE_ROT90 = Object.freeze({ east: "north", north: "west", west: "south", south: "east" });

  function siteLocal(site, geom) {
    const a = SITE_ANGLE[site];
    return [geom.siteRadius * Math.cos(a), geom.siteRadius * Math.sin(a)];
  }

  function rot(v, a) {
    const c = Math.cos(a), s = Math.sin(a);
    return [c * v[0] - s * v[1], s * v[0] + c * v[1]];
  }

  // Collision primitives in body coordinates. Every primitive is a capsule
  // (segment + radius); disks are zero-length capsules.
  function crossPrimitives(geom) {
    const r = geom.siteRadius;
    const prims = [
      { a: [-r, 0], b: [r, 0], radius: geom.armWidth / 2, label: "x arm" },
      { a: [0, -r], b: [0, r], radius: geom.armWidth / 2, label: "y arm" },
      { a: [0, 0], b: [0, 0], radius: geom.hubRadius, label: "hub" },
    ];
    for (const site of SITES) {
      const p = siteLocal(site, geom);
      prims.push({ a: p, b: p, radius: geom.padRadius, label: `${site} pad` });
    }
    return prims;
  }

  function boundingRadius(geom) {
    return geom.siteRadius + Math.max(geom.padRadius, geom.armWidth / 2);
  }

  // Maximum offset between the two hole centres a floating pin can allow:
  // the pin sits loose in both holes, so each hole contributes (D - d) / 2.
  function pinPlay(geom) {
    return Math.max(0, geom.holeDiameter - geom.pinDiameter);
  }

  // Angular free play of one pin joint seen from the cell centre, the RAD
  // paper's normalised backlash b = play / L expressed as an angle.
  function angularBacklash(geom) {
    return Math.asin(Math.min(1, pinPlay(geom) / geom.siteRadius));
  }

  // Pin-in-hole backlash (pin_backlash_one_pager): pin diameter d, hole
  // diameter D, diametral backlash b = D - d, plate thickness t.
  //
  // Tilt of one plate on the pin, exact contact d + t sin(theta) = D cos(theta):
  //   theta_max = arccos(d / sqrt(D^2 + t^2)) - arctan(t / D)   (~ b / t)
  function plateTiltLimit(d, D, t) {
    if (!(d > 0) || !(D > 0) || d >= D) return 0;
    if (!(t > 0)) return Math.acos(Math.min(1, d / D));
    return Math.max(0, Math.acos(Math.min(1, d / Math.hypot(D, t))) - Math.atan(t / D));
  }

  // Two plates on one floating pin: alpha_max = theta_max(t1) + theta_max(t2)
  // (~ b/t1 + b/t2). Lateral play e_r and tilt share the same backlash
  // (2 e_r + t |theta| <= b per plate); summed over both plates the relative
  // hole offset |e| and relative tilt |alpha| obey |e| / b + |alpha| / alpha_max <= 1.
  function jointTiltLimit(geom, kind = "arm") {
    const { d, D } = jointPinHole(geom, kind);
    return 2 * plateTiltLimit(d, D, geom.thickness);
  }

  // Axial preload limit: alpha <= e / r_c (axial play e, contact radius r_c).
  function preloadTiltLimit(geom, kind = "arm") {
    const rc = kind === "hub" ? geom.hubRadius : geom.padRadius;
    return Math.max(0, geom.pinAxialPlay ?? 0) / rc;
  }

  function jointPinHole(geom, kind = "arm") {
    if (kind === "hub") return { d: geom.hubPinDiameter ?? geom.pinDiameter, D: geom.hubHoleDiameter ?? geom.holeDiameter };
    return { d: geom.pinDiameter, D: geom.holeDiameter };
  }

  function jointBacklash(geom, kind = "arm") {
    const { d, D } = jointPinHole(geom, kind);
    return Math.max(0, D - d);
  }

  // Kept for callers of the single-plate limit with the arm pin.
  function pinTiltLimit(geom) {
    return plateTiltLimit(geom.pinDiameter, geom.holeDiameter, geom.thickness);
  }

  RAD.geometry = {
    DEFAULT_GEOMETRY, SITES, SITE_ANGLE, SITE_ROT90,
    siteLocal, rot, crossPrimitives, boundingRadius, pinPlay, angularBacklash,
    plateTiltLimit, pinTiltLimit, jointTiltLimit, preloadTiltLimit, jointPinHole, jointBacklash,
  };
  if (typeof module !== "undefined" && module.exports) module.exports = RAD.geometry;
})(typeof window === "undefined" ? globalThis : window);
