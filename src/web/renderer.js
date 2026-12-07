// Three.js view of a RAD lattice: instanced crosses, pins and contact markers
// plus a small orbit/pan/zoom camera controller and cell picking.
(function (root) {
  "use strict";
  const THREE = root.THREE;
  const RAD = (root.RAD = root.RAD || {});

  const PIN_SLACK = new THREE.Color(0x9aa3b2);
  const PIN_LOADED = new THREE.Color(0xe0453a);

  function mergeGeometries(parts) {
    const positions = [], normals = [];
    for (const { geometry, matrix } of parts) {
      const g = (geometry.index ? geometry.toNonIndexed() : geometry).clone();
      if (matrix) g.applyMatrix4(matrix);
      g.computeVertexNormals();
      positions.push(g.attributes.position.array);
      normals.push(g.attributes.normal.array);
    }
    const total = positions.reduce((s, a) => s + a.length, 0);
    const pos = new Float32Array(total), nor = new Float32Array(total);
    let o = 0;
    positions.forEach((a, i) => { pos.set(a, o); nor.set(normals[i], o); o += a.length; });
    const out = new THREE.BufferGeometry();
    out.setAttribute("position", new THREE.BufferAttribute(pos, 3));
    out.setAttribute("normal", new THREE.BufferAttribute(nor, 3));
    return out;
  }

  function ringShape(outer, inner) {
    const shape = new THREE.Shape();
    shape.absarc(0, 0, outer, 0, Math.PI * 2, false);
    const hole = new THREE.Path();
    hole.absarc(0, 0, inner, 0, Math.PI * 2, true);
    shape.holes.push(hole);
    return shape;
  }

  // One cross body: four arms, four drilled pads and a drilled hub, centred
  // on z = 0 with the given thickness.
  function crossGeometry(geom) {
    const t = geom.thickness, r = geom.siteRadius;
    const holeR = geom.holeDiameter / 2;
    const extrude = (shape, depth) => new THREE.ExtrudeGeometry(shape, { depth, bevelEnabled: false, curveSegments: 20 });
    const parts = [];
    const armStart = geom.hubRadius * 0.6, armEnd = r - geom.padRadius * 0.55;
    const armLen = armEnd - armStart;
    for (let k = 0; k < 4; k += 1) {
      const m = new THREE.Matrix4().makeRotationZ((k * Math.PI) / 2)
        .multiply(new THREE.Matrix4().makeTranslation(armStart + armLen / 2, 0, 0));
      parts.push({ geometry: new THREE.BoxGeometry(armLen, geom.armWidth, t * 0.94), matrix: m });
      const pm = new THREE.Matrix4().makeRotationZ((k * Math.PI) / 2)
        .multiply(new THREE.Matrix4().makeTranslation(r, 0, -t / 2));
      parts.push({ geometry: extrude(ringShape(geom.padRadius, holeR), t), matrix: pm });
    }
    parts.push({ geometry: extrude(ringShape(geom.hubRadius, Math.min(holeR, geom.hubRadius * 0.5)), t), matrix: new THREE.Matrix4().makeTranslation(0, 0, -t / 2) });
    return mergeGeometries(parts);
  }

  function createRenderer(mount) {
    const scene = new THREE.Scene();
    const camera = new THREE.PerspectiveCamera(40, 1, 1, 20000);
    camera.up.set(0, 0, 1);
    const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
    renderer.setPixelRatio(Math.min(root.devicePixelRatio || 1, 2));
    mount.appendChild(renderer.domElement);

    scene.add(new THREE.HemisphereLight(0xffffff, 0x8890a0, 0.9));
    const sun = new THREE.DirectionalLight(0xffffff, 0.9);
    sun.position.set(300, -400, 900);
    scene.add(sun);
    const grid = new THREE.GridHelper(2000, 50, 0x8a93a3, 0xc3c9d3);
    grid.rotation.x = Math.PI / 2;
    grid.material.transparent = true;
    grid.material.opacity = 0.35;
    scene.add(grid);

    const cam = { radius: 500, azimuth: -0.9, elevation: 0.75, target: new THREE.Vector3() };
    let meshes = null;
    const dummy = new THREE.Object3D();
    const color = new THREE.Color();

    function updateCamera() {
      const ce = Math.cos(cam.elevation);
      camera.position.set(
        cam.target.x + cam.radius * ce * Math.cos(cam.azimuth),
        cam.target.y + cam.radius * ce * Math.sin(cam.azimuth),
        cam.target.z + cam.radius * Math.sin(cam.elevation),
      );
      camera.lookAt(cam.target);
      camera.near = Math.max(0.5, cam.radius / 200);
      camera.far = cam.radius * 20;
      camera.updateProjectionMatrix();
    }

    function resize() {
      const w = mount.clientWidth || 1, h = mount.clientHeight || 1;
      renderer.setSize(w, h, false);
      camera.aspect = w / h;
      updateCamera();
    }
    root.addEventListener("resize", resize);

    // Orbit (left drag), pan (right or shift drag), zoom (wheel).
    let drag = null;
    const el = renderer.domElement;
    el.addEventListener("contextmenu", (e) => e.preventDefault());
    el.addEventListener("pointerdown", (e) => {
      drag = { x: e.clientX, y: e.clientY, pan: e.button === 2 || e.shiftKey, moved: 0 };
      el.setPointerCapture(e.pointerId);
    });
    el.addEventListener("pointermove", (e) => {
      if (!drag) return;
      const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
      drag.x = e.clientX; drag.y = e.clientY; drag.moved += Math.abs(dx) + Math.abs(dy);
      if (drag.pan) {
        const s = cam.radius / 600;
        const right = new THREE.Vector3(-Math.sin(cam.azimuth), Math.cos(cam.azimuth), 0);
        const fwd = new THREE.Vector3(Math.cos(cam.azimuth), Math.sin(cam.azimuth), 0);
        cam.target.addScaledVector(right, -dx * s).addScaledVector(fwd, dy * s);
        api.onUserPan && api.onUserPan();
      } else {
        cam.azimuth -= dx * 0.008;
        cam.elevation = Math.max(-0.1, Math.min(1.55, cam.elevation + dy * 0.008));
      }
      updateCamera();
    });
    el.addEventListener("pointerup", (e) => {
      if (drag && drag.moved < 4 && api.onPick) api.onPick(pick(e), e);
      drag = null;
    });
    el.addEventListener("wheel", (e) => {
      e.preventDefault();
      cam.radius = Math.max(30, Math.min(15000, cam.radius * Math.exp(e.deltaY * 0.0012)));
      updateCamera();
    }, { passive: false });

    const raycaster = new THREE.Raycaster();
    function pick(e) {
      if (!meshes) return null;
      const rect = el.getBoundingClientRect();
      const ndc = new THREE.Vector2(((e.clientX - rect.left) / rect.width) * 2 - 1, -((e.clientY - rect.top) / rect.height) * 2 + 1);
      raycaster.setFromCamera(ndc, camera);
      const hits = raycaster.intersectObjects([meshes.upper, meshes.lower], false);
      return hits.length ? hits[0].instanceId : null;
    }

    function disposeMeshes() {
      if (!meshes) return;
      for (const m of Object.values(meshes)) {
        if (!m || !m.isObject3D) continue;
        scene.remove(m);
        m.geometry && m.geometry.dispose();
      }
      meshes = null;
    }

    function build(solver) {
      setFrame(null);
      disposeMeshes();
      const { lattice, geom } = solver;
      const n = lattice.cells.length;
      const cross = crossGeometry(geom);
      const mat = () => new THREE.MeshStandardMaterial({ color: 0xffffff, roughness: 0.55, metalness: 0.05 });
      const lower = new THREE.InstancedMesh(cross, mat(), n);
      const upper = new THREE.InstancedMesh(cross, mat(), n);
      const pinGeo = new THREE.CylinderGeometry(geom.pinDiameter / 2, geom.pinDiameter / 2, geom.thickness * 2.3, 14);
      pinGeo.rotateX(Math.PI / 2);
      const pins = new THREE.InstancedMesh(pinGeo, new THREE.MeshStandardMaterial({ color: 0xffffff, roughness: 0.3, metalness: 0.4 }), lattice.pins.length);
      const maxContacts = Math.max(16, 8 * n);
      const contacts = new THREE.InstancedMesh(new THREE.SphereGeometry(1.4, 12, 8), new THREE.MeshBasicMaterial({ color: 0xffc400 }), maxContacts);
      const anchorGeo = new THREE.CylinderGeometry(3.5, 3.5, 10, 18);
      anchorGeo.rotateX(Math.PI / 2);
      const anchors = new THREE.InstancedMesh(anchorGeo, new THREE.MeshStandardMaterial({ color: 0xd64545 }), n);
      const ring = (r, c) => {
        const m = new THREE.Mesh(new THREE.TorusGeometry(r, 0.9, 8, 64), new THREE.MeshBasicMaterial({ color: c }));
        m.visible = false;
        return m;
      };
      const reach = geom.siteRadius + geom.padRadius + 2;
      const selection = ring(reach, 0xffb000), probe = ring(reach + 3, 0x16a9c7);
      const lockRings = new THREE.InstancedMesh(new THREE.TorusGeometry(geom.hubRadius + 2.5, 0.8, 8, 32), new THREE.MeshBasicMaterial({ color: 0x8a4fd6 }), n);
      for (const m of [lower, upper, pins, contacts, anchors, lockRings]) {
        m.instanceMatrix.setUsage(THREE.DynamicDrawUsage);
        m.frustumCulled = false;
      }
      [lower, upper, pins, contacts, anchors, selection, probe, lockRings].forEach((m) => scene.add(m));
      meshes = { lower, upper, pins, contacts, anchors, selection, probe, lockRings };
      return meshes;
    }

    // colors: array of THREE.Color-compatible [r,g,b] per cell (0..1)
    // Matrix of one cross: tilt T (row-major 3x3) times its in-plane spin,
    // at its own centre. With exaggeration k > 1, heights relative to the
    // cell's own interface and plate tilts are magnified k times for display.
    const m4 = new THREE.Matrix4(), mT = new THREE.Matrix4(), mZ = new THREE.Matrix4(), mE = new THREE.Matrix4();
    const axisV = new THREE.Vector3();
    function bodyMatrix(st, b, k, off, zBase) {
      const T = st.T, o = 9 * b;
      mT.set(T[o], T[o + 1], T[o + 2], 0, T[o + 3], T[o + 4], T[o + 5], 0, T[o + 6], T[o + 7], T[o + 8], 0, 0, 0, 0, 1);
      if (k !== 1) {
        const nx = T[o + 2], ny = T[o + 5], nz = T[o + 8];
        const ang = Math.acos(Math.max(-1, Math.min(1, nz)));
        if (ang > 1e-9) {
          axisV.set(-ny, nx, 0).normalize();
          mE.makeRotationAxis(axisV, (k - 1) * ang);
          mT.premultiply(mE);
        }
      }
      mZ.makeRotationZ(st.th[b]);
      m4.multiplyMatrices(mT, mZ);
      // Exaggerate the cell's height, keep each cross's offset from it true.
      const zc = st.z[b >> 1];
      m4.setPosition(st.bx[b] - off[0], st.by[b] - off[1], zBase + k * (zc - zBase) + (st.bz[b] - zc));
      return m4;
    }

    function update(solver, frame) {
      if (!meshes) return;
      const { lattice, geom } = solver;
      const st = solver.state;
      const { x, y, z, mode, anchors } = st;
      const n = lattice.cells.length, t = geom.thickness;
      const off = frame.offset || [0, 0];
      const k = frame.exaggerate || 1;
      let zMean = 0;
      for (let i = 0; i < n; i += 1) zMean += z[i] / n;
      for (let i = 0; i < n; i += 1) {
        meshes.lower.setMatrixAt(i, bodyMatrix(st, 2 * i, k, off, zMean));
        meshes.upper.setMatrixAt(i, bodyMatrix(st, 2 * i + 1, k, off, zMean));
        const c = frame.colors[i];
        color.setRGB(c[0] * 0.72, c[1] * 0.72, c[2] * 0.72);
        meshes.lower.setColorAt(i, color);
        color.setRGB(c[0], c[1], c[2]);
        meshes.upper.setColorAt(i, color);
      }
      meshes.lower.instanceMatrix.needsUpdate = meshes.upper.instanceMatrix.needsUpdate = true;
      meshes.lower.instanceColor.needsUpdate = meshes.upper.instanceColor.needsUpdate = true;

      meshes.pins.visible = frame.showPins;
      if (frame.showPins && frame.pins) {
        const fmax = Math.max(1e-9, ...frame.pins.pins.map((p) => p.force || 0));
        frame.pins.pins.forEach((p, idx) => {
          const zc = 0.5 * (p.a[2] + p.b[2]);
          dummy.position.set(0.5 * (p.a[0] + p.b[0]) - off[0], 0.5 * (p.a[1] + p.b[1]) - off[1], zMean + k * (zc - zMean));
          dummy.rotation.set(0, 0, 0);
          dummy.updateMatrix();
          meshes.pins.setMatrixAt(idx, dummy.matrix);
          // Grey = slack, red = at its clearance limit; brightness ~ force.
          const c = p.engaged ? PIN_LOADED.clone().lerp(new THREE.Color(0xffd0c8), 1 - Math.min(1, (p.force || 0) / fmax)) : PIN_SLACK;
          meshes.pins.setColorAt(idx, c);
        });
        meshes.pins.instanceMatrix.needsUpdate = true;
        if (meshes.pins.instanceColor) meshes.pins.instanceColor.needsUpdate = true;
      }

      const cps = frame.showContacts ? frame.contacts || [] : [];
      const cmax = meshes.contacts.count;
      let shown = 0;
      for (const cp of cps) {
        if (shown >= cmax) break;
        const zc = zMean + k * ((cp.z ?? 0.5 * (z[cp.cellA] + z[cp.cellB])) - zMean);
        dummy.position.set(cp.x - off[0], cp.y - off[1], zc);
        dummy.rotation.set(0, 0, 0);
        dummy.updateMatrix();
        meshes.contacts.setMatrixAt(shown++, dummy.matrix);
      }
      meshes.contacts.count = shown;
      meshes.contacts.instanceMatrix.needsUpdate = true;

      let a = 0, l = 0;
      for (let i = 0; i < n; i += 1) {
        if (anchors.has(i)) {
          dummy.position.set(x[i] - off[0], y[i] - off[1], zMean + k * (z[i] - zMean) + t + 5);
          dummy.rotation.set(0, 0, 0);
          dummy.updateMatrix();
          meshes.anchors.setMatrixAt(a, dummy.matrix);
          meshes.anchors.setColorAt(a, new THREE.Color(anchors.get(i).lockZ ? 0xd64545 : 0xf08a4b));
          a += 1;
        }
        if (mode[i] === "locked") {
          dummy.position.set(x[i] - off[0], y[i] - off[1], zMean + k * (z[i] - zMean) + t + 0.5);
          dummy.rotation.set(0, 0, 0);
          dummy.updateMatrix();
          meshes.lockRings.setMatrixAt(l++, dummy.matrix);
        }
      }
      meshes.anchors.count = a;
      meshes.anchors.instanceMatrix.needsUpdate = true;
      if (meshes.anchors.instanceColor) meshes.anchors.instanceColor.needsUpdate = true;
      meshes.lockRings.count = l;
      meshes.lockRings.instanceMatrix.needsUpdate = true;

      const place = (mesh, id) => {
        mesh.visible = id !== null && id !== undefined && id < n;
        if (mesh.visible) mesh.position.set(x[id] - off[0], y[id] - off[1], zMean + k * (z[id] - zMean) + t + 1);
      };
      place(meshes.selection, frame.selected);
      place(meshes.probe, frame.probe);
      updateFrame(solver, k, zMean, off);
    }

    function fit(solver, offset = [0, 0]) {
      const { x, y, z } = solver.state;
      let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity, zMean = 0;
      for (let i = 0; i < x.length; i += 1) {
        minX = Math.min(minX, x[i]); maxX = Math.max(maxX, x[i]);
        minY = Math.min(minY, y[i]); maxY = Math.max(maxY, y[i]);
        zMean += z[i] / x.length;
      }
      const pad = solver.geom.siteRadius * 2;
      cam.target.set((minX + maxX) / 2 - offset[0], (minY + maxY) / 2 - offset[1], zMean);
      const span = Math.max(maxX - minX, maxY - minY) + 2 * pad;
      cam.radius = Math.max(120, span * 1.15);
      grid.position.set(cam.target.x, cam.target.y, Math.min(0, zMean) - 30);
      updateCamera();
    }

    function setView(view) {
      if (view === "top") { cam.azimuth = -Math.PI / 2; cam.elevation = 1.5699; }
      else if (view === "front") { cam.azimuth = -Math.PI / 2; cam.elevation = 0.05; }
      else { cam.azimuth = -0.9; cam.elevation = 0.75; }
      updateCamera();
    }

    function setTarget(px, py) { cam.target.x = px; cam.target.y = py; updateCamera(); }

    // Target surface z = h(u, v) over the lattice footprint, drawn as a
    // translucent mesh plus wireframe in the lattice-aligned frame.
    let targetMesh = null;
    function setTargetSurface(h, frame, opts = {}) {
      if (targetMesh) { scene.remove(targetMesh); targetMesh.traverse((o) => o.geometry && o.geometry.dispose()); targetMesh = null; }
      if (!h || !frame) return;
      const nu = opts.segments || 40, nv = frame.halfV > 1 ? nu : 1;
      const U = frame.halfU, V = Math.max(frame.halfV, 1);
      const pos = [], idx = [];
      for (let j = 0; j <= nv; j += 1) {
        for (let i = 0; i <= nu; i += 1) {
          const u = -U + (2 * U * i) / nu, v = nv === 1 && frame.halfV <= 1 ? (j ? 8 : -8) : -V + (2 * V * j) / nv;
          const [wx, wy] = frame.toWorld(u, v);
          pos.push(wx, wy, h(u, nv === 1 && frame.halfV <= 1 ? 0 : v));
        }
      }
      for (let j = 0; j < nv; j += 1) {
        for (let i = 0; i < nu; i += 1) {
          const a = j * (nu + 1) + i, b = a + 1, c = a + nu + 1, d = c + 1;
          idx.push(a, b, d, a, d, c);
        }
      }
      const g = new THREE.BufferGeometry();
      g.setAttribute("position", new THREE.Float32BufferAttribute(pos, 3));
      g.setIndex(idx);
      g.computeVertexNormals();
      const surf = new THREE.Mesh(g, new THREE.MeshStandardMaterial({ color: 0x3f9b6b, transparent: true, opacity: 0.28, side: THREE.DoubleSide, depthWrite: false }));
      const wire = new THREE.LineSegments(new THREE.WireframeGeometry(g), new THREE.LineBasicMaterial({ color: 0x2e7d55, transparent: true, opacity: 0.35 }));
      targetMesh = new THREE.Group();
      targetMesh.add(surf, wire);
      targetMesh.userData.k = 1;
      scene.add(targetMesh);
    }
    // Keep the target drawn with the same height exaggeration as the lattice.
    function updateTargetExaggeration(k, zBase) {
      if (!targetMesh) return;
      targetMesh.scale.set(1, 1, k);
      targetMesh.position.z = zBase * (1 - k);
    }
    function showTargetSurface(on) { if (targetMesh) targetMesh.visible = on; }

    // Frame and boundary supports: a base plate under the lattice footprint,
    // a post under every anchored cell (as tall as that cell's height above
    // the plate), a clamp pad under its bottom plate, and rails joining
    // neighbouring posts around the boundary. Posts follow the anchors as
    // they move; the plate stays at the height it was set up with.
    // spec: { baseZ, plate (thickness), frame (lattice frame: toWorld, eu,
    // halfU, halfV), margin, railMax (longest rail, mm) } or null.
    let frameParts = null;
    function setFrame(spec) {
      if (frameParts) {
        for (const o of [frameParts.plate, frameParts.posts, frameParts.pads, frameParts.rails]) { scene.remove(o); o.geometry.dispose(); }
        frameParts = null;
      }
      if (!spec || !meshes) return;
      const n = meshes.lower.count;
      const f = spec.frame, margin = spec.margin ?? 20;
      const metal = (c, extra = {}) => new THREE.MeshStandardMaterial({ color: c, roughness: 0.45, metalness: 0.35, ...extra });
      const plate = new THREE.Mesh(new THREE.BoxGeometry(2 * f.halfU + 2 * margin, 2 * Math.max(f.halfV, 10) + 2 * margin, spec.plate),
        metal(0x7d8796, { transparent: true, opacity: 0.85 }));
      const [cx, cy] = f.toWorld(0, 0);
      plate.position.set(cx, cy, spec.baseZ - spec.plate / 2);
      plate.rotation.z = Math.atan2(f.eu[1], f.eu[0]);
      const postGeo = new THREE.CylinderGeometry(1, 1, 1, 16);
      postGeo.rotateX(Math.PI / 2);
      postGeo.translate(0, 0, 0.5); // unit post from z = 0 to 1
      const posts = new THREE.InstancedMesh(postGeo, metal(0x9aa3b2), n);
      const pads = new THREE.InstancedMesh(new THREE.BoxGeometry(1, 1, 1), metal(0xc0504d), n);
      const railGeo = new THREE.BoxGeometry(1, 1, 1);
      railGeo.translate(0.5, 0, 0); // unit rail from x = 0 to 1
      const rails = new THREE.InstancedMesh(railGeo, metal(0x8a93a3), n + 4);
      for (const m of [posts, pads, rails]) { m.instanceMatrix.setUsage(THREE.DynamicDrawUsage); m.frustumCulled = false; m.count = 0; }
      [plate, posts, pads, rails].forEach((o) => scene.add(o));
      frameParts = { plate, posts, pads, rails, spec };
    }
    function showFrame(on) { if (frameParts) for (const o of [frameParts.plate, frameParts.posts, frameParts.pads, frameParts.rails]) o.visible = on; }
    const railDir = new THREE.Vector3(), xAxis = new THREE.Vector3(1, 0, 0), qRail = new THREE.Quaternion();
    function updateFrame(solver, k, zMean, off) {
      if (!frameParts || !frameParts.plate.visible) return;
      const { spec, posts, pads, rails, plate } = frameParts;
      const st = solver.state, geom = solver.geom, t = geom.thickness;
      const disp = (zv) => zMean + k * (zv - zMean);
      const base = disp(spec.baseZ);
      plate.position.z = base - spec.plate / 2;
      const r = Math.max(1.2, 0.45 * geom.padRadius);
      const tops = [];
      st.anchors.forEach((a, i) => {
        // Bottom face of the anchored cell's lower plate.
        const zTop = disp(st.z[i]) - t;
        const h = Math.max(0.5, zTop - base);
        dummy.position.set(st.bx[2 * i] - off[0], st.by[2 * i] - off[1], base);
        dummy.rotation.set(0, 0, 0);
        dummy.scale.set(r, r, h);
        dummy.updateMatrix();
        posts.setMatrixAt(tops.length, dummy.matrix);
        dummy.position.z = zTop - 0.6;
        dummy.scale.set(2.4 * r, 2.4 * r, 1.2);
        dummy.updateMatrix();
        pads.setMatrixAt(tops.length, dummy.matrix);
        // Rail band centre: just below the clamp pad, so the band that sets the
        // boundary heights shows under the cells.
        tops.push([st.bx[2 * i] - off[0], st.by[2 * i] - off[1], zTop - 1.2 - 1.6 * r]);
      });
      dummy.scale.set(1, 1, 1);
      posts.count = pads.count = tops.length;
      // Rails: walk the anchors around their centroid and join neighbours.
      let nr = 0;
      if (tops.length >= 2) {
        let mx = 0, my = 0;
        for (const p of tops) { mx += p[0]; my += p[1]; }
        mx /= tops.length; my /= tops.length;
        const ring = tops.map((p) => ({ p, a: Math.atan2(p[1] - my, p[0] - mx) })).sort((u, v) => u.a - v.a).map((o) => o.p);
        const railMax = spec.railMax ?? Infinity;
        for (let j = 0; j < ring.length && nr < rails.instanceMatrix.count; j += 1) {
          const a = ring[j], b = ring[(j + 1) % ring.length];
          if (ring.length === 2 && j === 1) break;
          railDir.set(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
          const len = railDir.length();
          if (len < 1e-6 || len > railMax) continue;
          qRail.setFromUnitVectors(xAxis, railDir.normalize());
          m4.compose(new THREE.Vector3(a[0], a[1], a[2]), qRail, new THREE.Vector3(len, 0.7 * r, 3.2 * r));
          rails.setMatrixAt(nr++, m4);
        }
      }
      rails.count = nr;
      posts.instanceMatrix.needsUpdate = pads.instanceMatrix.needsUpdate = rails.instanceMatrix.needsUpdate = true;
    }

    function render() { renderer.render(scene, camera); }

    // Grid-model field view (paper experiments): one tile per cell, sized by
    // its dilation (pitch L sqrt(alpha)), coloured by alpha, at its modeled height.
    let fieldGroup = null;
    function setLatticeVisible(on) {
      if (!meshes) return;
      for (const m of Object.values(meshes)) if (m && m.isObject3D) m.visible = on;
    }
    function setField(field, opts = {}) {
      if (fieldGroup) { scene.remove(fieldGroup); fieldGroup.traverse((o) => o.geometry && o.geometry.dispose()); fieldGroup = null; }
      if (!field) return;
      const L = opts.L || 35, k = opts.exaggerate || 1, n = field.rows * field.cols;
      const geo = new THREE.BoxGeometry(1, 1, 1);
      const mesh = new THREE.InstancedMesh(geo, new THREE.MeshStandardMaterial({ color: 0xffffff, roughness: 0.6 }), n);
      const ramp = (a) => {
        const st = [[0.17, 0.35, 0.75], [0.45, 0.68, 0.92], [0.93, 0.93, 0.9], [0.96, 0.6, 0.42], [0.78, 0.16, 0.14]];
        const u = Math.max(0, Math.min(1, a - 1)) * 4, i = Math.min(3, Math.floor(u)), f = u - i;
        return new THREE.Color(...st[i].map((v, j) => v + (st[i + 1][j] - v) * f));
      };
      const pitch = L;
      for (let r = 0; r < field.rows; r += 1) {
        for (let c = 0; c < field.cols; c += 1) {
          const i = r * field.cols + c, a = field.alpha[i], side = L * Math.sqrt(a) * 0.92;
          dummy.position.set((c - (field.cols - 1) / 2) * pitch * 1.42, (r - (field.rows - 1) / 2) * pitch * 1.42, k * (field.z ? field.z[i] : 0));
          dummy.rotation.set(0, 0, 0);
          dummy.scale.set(side, side, 3);
          dummy.updateMatrix();
          mesh.setMatrixAt(i, dummy.matrix);
          mesh.setColorAt(i, ramp(a));
        }
      }
      dummy.scale.set(1, 1, 1);
      fieldGroup = new THREE.Group();
      fieldGroup.add(mesh);
      scene.add(fieldGroup);
      const span = Math.max(field.cols, field.rows) * pitch * 1.42;
      cam.target.set(0, 0, 0);
      cam.radius = Math.max(150, span * 1.2);
      grid.position.set(0, 0, -40);
      updateCamera();
    }

    const api = { build, update, render, resize, fit, setView, setTarget, setTargetSurface, updateTargetExaggeration, showTargetSurface, setFrame, showFrame, get hasFrame() { return !!frameParts; }, setField, setLatticeVisible, pick, camera: cam, onPick: null, onUserPan: null };
    resize();
    return api;
  }

  RAD.renderer = { createRenderer, crossGeometry };
})(window);
