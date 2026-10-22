// "Paper experiments" workspace: experiment list, parameter forms, worker
// runs, results (summary vs paper, SVG charts, tables), 3D field view,
// measured-data upload, exports, shareable links and the HTML report.
(function () {
  "use strict";
  const { paper: PAPER } = window.RAD;
  const $ = (id) => document.getElementById(id);
  const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));

  const results = new Map(); // id -> result
  const measuredData = new Map(); // id -> parsed measured data
  const paramValues = new Map(); // id -> params
  let current = PAPER.EXPERIMENTS[0].id;
  let showing3D = false;

  // ---- tabs ------------------------------------------------------------------
  let activeTab = "simulate";
  function setTab(tab) {
    activeTab = tab;
    document.querySelectorAll(".tabs [data-tab]").forEach((b) => b.setAttribute("aria-selected", String(b.dataset.tab === tab)));
    document.querySelectorAll("aside section[data-tab]").forEach((s) => { s.hidden = s.dataset.tab !== tab; });
    const exp = tab === "experiments";
    $("expView").hidden = !exp || showing3D;
    $("expBack").hidden = !(exp && showing3D);
    if (window.RADApp) window.RADApp.setExperimentMode(exp && showing3D, exp && showing3D ? (results.get(current) || {}).field : null);
    if (exp) renderList();
  }
  document.querySelectorAll(".tabs [data-tab]").forEach((b) => b.addEventListener("click", () => setTab(b.dataset.tab)));

  // ---- worker ------------------------------------------------------------------
  let worker = null, seq = 0;
  const pending = new Map();
  try {
    worker = new Worker("./worker.js");
    worker.onmessage = (ev) => {
      const job = pending.get(ev.data.id);
      if (!job) return;
      if (ev.data.progress !== undefined) { job.onProgress && job.onProgress(ev.data.progress); return; }
      pending.delete(ev.data.id);
      if (ev.data.error) job.reject(new Error(ev.data.error)); else job.resolve(ev.data.result);
    };
    worker.onerror = () => { worker = null; };
  } catch (err) { worker = null; } // file:// pages cannot start workers: run in the page
  function run(exp, params, measured, onProgress) {
    if (worker) {
      return new Promise((resolve, reject) => {
        const id = ++seq;
        pending.set(id, { resolve, reject, onProgress });
        worker.postMessage({ id, exp, params, measured });
      });
    }
    return new Promise((resolve, reject) => setTimeout(() => {
      try { resolve(PAPER.runExperiment(exp, params, measured, onProgress)); } catch (e) { reject(e); }
    }, 30));
  }

  // ---- list --------------------------------------------------------------------
  function verdict(r) {
    if (!r) return { cls: "info", text: "not run" };
    const st = (r.summary || []).map((s) => s.status);
    const d = st.filter((s) => s === "differs").length, m = st.filter((s) => s === "match").length;
    return d ? { cls: "differs", text: `${m} ✓ · ${d} differ` } : { cls: "match", text: `${m} ✓` };
  }
  function renderList() {
    const ul = $("expList");
    ul.innerHTML = PAPER.EXPERIMENTS.map((e) => {
      const v = running.has(e.id) ? { cls: "running", text: "running…" } : verdict(results.get(e.id));
      return `<li><button type="button" data-exp="${e.id}" aria-current="${e.id === current}"><span><span class="fig">${esc(e.figure)}${e.highFidelity ? " · 3D model" : ""}</span>${esc(e.title)}</span><span class="badge ${v.cls}">${esc(v.text)}</span></button></li>`;
    }).join("");
    ul.querySelectorAll("[data-exp]").forEach((b) => b.addEventListener("click", () => select(b.dataset.exp)));
    const all = PAPER.EXPERIMENTS.filter((e) => results.has(e.id));
    $("expStatus").textContent = all.length ? `${all.length}/${PAPER.EXPERIMENTS.length} run` : "not run";
    $("expReport").disabled = !all.length;
  }

  // ---- parameters ---------------------------------------------------------------
  function expOf(id) { return PAPER.EXPERIMENTS.find((e) => e.id === id); }
  function paramsOf(id) { return { ...PAPER.defaults(expOf(id)), ...(paramValues.get(id) || {}) }; }
  function renderParams() {
    const e = expOf(current), p = paramsOf(current);
    $("expSel").textContent = e.figure;
    $("expParams").innerHTML = e.params.map((q) => {
      const v = p[q.key];
      if (q.type === "bool") return `<label class="toggle" style="grid-column:1/-1"><input type="checkbox" data-key="${q.key}" ${v ? "checked" : ""}/> ${esc(q.label)}</label>`;
      if (q.type === "text") return `<label style="grid-column:1/-1">${esc(q.label)} <input type="text" data-key="${q.key}" value="${esc(v)}"/></label>`;
      if (q.type === "select") return `<label>${esc(q.label)} <select data-key="${q.key}">${q.options.map(([k, t]) => `<option value="${k}" ${k === v ? "selected" : ""}>${esc(t)}</option>`).join("")}</select></label>`;
      return `<label>${esc(q.label)} <input type="number" data-key="${q.key}" value="${v}" step="${q.step || "any"}"/></label>`;
    }).join("");
    $("expParams").querySelectorAll("[data-key]").forEach((el) => el.addEventListener("change", readParams));
    $("expMeasuredRow").hidden = !e.measured;
    $("expMeasuredHint").textContent = e.measured ? `${e.measured}${measuredData.has(current) ? " · loaded" : ""}` : "";
  }
  function readParams() {
    const e = expOf(current), out = {};
    $("expParams").querySelectorAll("[data-key]").forEach((el) => {
      const q = e.params.find((x) => x.key === el.dataset.key);
      out[q.key] = q.type === "bool" ? el.checked : q.type === "text" || q.type === "select" ? el.value : Number(el.value);
    });
    paramValues.set(current, out);
    return out;
  }

  // ---- results -------------------------------------------------------------------
  function renderResult() {
    const e = expOf(current), r = results.get(current);
    $("expTitle").textContent = `${e.figure} — ${e.title}`;
    $("expDesc").textContent = e.description;
    ["expShow3D", "expCSV", "expJSON", "expSVG", "expShare"].forEach((id) => { $(id).disabled = !r; });
    $("expShow3D").disabled = !r || !r.field;
    if (running.has(current)) { $("expBody").innerHTML = `<div class="progress"><div id="expProg" style="width:${(running.get(current) || 0) * 100}%"></div></div><p class="muted">Running…</p>`; return; }
    if (!r) { $("expBody").innerHTML = `<p class="muted">Not run yet. Set the parameters and press Run.</p>`; return; }
    const badge = (st) => `<span class="badge ${st}">${st === "match" ? "matches paper" : st === "differs" ? "differs" : "info"}</span>`;
    $("expBody").innerHTML = `
      <table><thead><tr><th>Quantity</th><th>Paper</th><th>Simulation</th><th></th></tr></thead><tbody>
      ${(r.summary || []).map((s) => `<tr><td>${esc(s.quantity)}</td><td>${esc(s.paper)}</td><td>${esc(s.sim)}</td><td>${badge(s.status)}</td></tr>`).join("")}
      </tbody></table>
      <div class="charts">${(r.charts || []).map((c) => `<div class="chart">${c}</div>`).join("")}</div>
      ${(r.notes || []).map((n) => `<p class="note">${esc(n)}</p>`).join("")}
      ${(r.tables || []).map((t) => `<details><summary>${esc(t.title)}</summary><table><thead><tr>${t.columns.map((c) => `<th>${esc(c)}</th>`).join("")}</tr></thead><tbody>${t.rows.map((row) => `<tr>${row.map((v) => `<td>${esc(v)}</td>`).join("")}</tr>`).join("")}</tbody></table></details>`).join("")}
      <p class="muted small">Ran in ${(r.elapsedMs / 1000).toFixed(1)} s with ${esc(JSON.stringify(r.params))}</p>`;
  }

  function select(id) {
    current = id;
    showing3D = false;
    renderList(); renderParams(); renderResult();
    setTab("experiments");
  }

  const running = new Map();
  async function runOne(id) {
    if (running.has(id)) return results.get(id);
    running.set(id, 0);
    renderList(); if (id === current) renderResult();
    try {
      const r = await run(id, paramsOf(id), measuredData.get(id) || null, (f) => { running.set(id, f); const bar = $("expProg"); if (bar && id === current) bar.style.width = `${f * 100}%`; });
      results.set(id, r);
      return r;
    } catch (err) {
      results.set(id, { summary: [{ quantity: "Run failed", paper: "—", sim: String(err.message).split("\n")[0], status: "differs" }], charts: [], notes: [String(err.message)], params: paramsOf(id), elapsedMs: 0 });
      return null;
    } finally {
      running.delete(id);
      renderList(); if (id === current) renderResult();
    }
  }

  $("expRun").addEventListener("click", () => { readParams(); runOne(current); });
  $("expReset").addEventListener("click", () => { paramValues.delete(current); renderParams(); });
  $("expRunAll").addEventListener("click", async () => {
    $("expRunAll").disabled = true;
    for (const e of PAPER.EXPERIMENTS) {
      if (e.highFidelity && !$("expHifi").checked) continue;
      current = e.id; renderList(); renderParams(); renderResult();
      await runOne(e.id);
    }
    $("expRunAll").disabled = false;
  });
  $("expMeasured").addEventListener("change", async () => {
    const f = $("expMeasured").files[0];
    if (!f) return;
    measuredData.set(current, PAPER.parseMeasured(await f.text()));
    renderParams();
    runOne(current);
  });

  // ---- exports ---------------------------------------------------------------------
  function download(name, text, type) {
    const a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([text], { type }));
    a.download = name; a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 2000);
  }
  $("expCSV").addEventListener("click", () => { const r = results.get(current); if (r) download(`rads_${current}.csv`, PAPER.resultCSV(r), "text/csv"); });
  $("expJSON").addEventListener("click", () => { const r = results.get(current); if (r) download(`rads_${current}.json`, JSON.stringify({ ...r, charts: undefined }, null, 2), "application/json"); });
  $("expSVG").addEventListener("click", () => {
    const r = results.get(current);
    if (!r) return;
    (r.charts || []).forEach((svg, k) => download(`rads_${current}_${k + 1}.svg`, svg.replace("currentColor", "#1d2330").replace(/currentColor/g, "#1d2330"), "image/svg+xml"));
  });
  $("expReport").addEventListener("click", () => {
    const list = PAPER.EXPERIMENTS.filter((e) => results.has(e.id)).map((e) => results.get(e.id));
    const html = PAPER.reportHTML(list, { date: new Date().toLocaleString() });
    download("rads_simulation_report.html", html, "text/html");
  });
  $("expBack").addEventListener("click", () => { showing3D = false; $("expShow3D").textContent = "3D field"; setTab("experiments"); });
  $("expShow3D").addEventListener("click", () => {
    showing3D = !showing3D;
    $("expShow3D").textContent = showing3D ? "Results" : "3D field";
    setTab("experiments");
  });

  // Shareable link: #exp=<id>&p=<base64 params>&run=1
  $("expShare").addEventListener("click", async () => {
    const p = btoa(unescape(encodeURIComponent(JSON.stringify(paramsOf(current)))));
    const url = `${location.href.split("#")[0]}#exp=${current}&p=${p}&run=1`;
    try { await navigator.clipboard.writeText(url); $("expShare").textContent = "Link copied"; }
    catch (err) { prompt("Copy this link", url); }
    setTimeout(() => { $("expShare").textContent = "Copy link"; }, 1500);
  });
  function fromHash() {
    const h = new URLSearchParams(location.hash.slice(1));
    const id = h.get("exp");
    if (!id || !expOf(id)) return;
    try { if (h.get("p")) paramValues.set(id, JSON.parse(decodeURIComponent(escape(atob(h.get("p")))))); } catch (err) { /* ignore a bad link */ }
    select(id);
    if (h.get("run")) runOne(id);
  }
  window.addEventListener("hashchange", fromHash);

  renderParams(); renderResult();
  fromHash();
  window.RADExperiments = { select, runOne, results, setTab };
})();
