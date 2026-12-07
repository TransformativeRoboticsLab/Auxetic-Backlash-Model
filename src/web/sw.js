// Offline cache for the installable app (PWA). Network first, cache fallback,
// so collaborators always get the newest files when online.
const CACHE = "rad-sim-v2";
const FILES = [
  "./index.html", "./styles.css", "./app.js", "./renderer.js", "./charts.js", "./experiments.js", "./worker.js",
  "./manifest.webmanifest", "./icon.svg", "./vendor/three.min.js",
  "../core/geometry.js", "../core/lattice.js", "../core/solver.js", "../core/analysis.js", "../core/inverse.js", "../core/design.js", "../core/plot.js", "../core/paper.js",
];
self.addEventListener("install", (e) => { e.waitUntil(caches.open(CACHE).then((c) => c.addAll(FILES)).then(() => self.skipWaiting())); });
self.addEventListener("activate", (e) => { e.waitUntil(caches.keys().then((ks) => Promise.all(ks.filter((k) => k !== CACHE).map((k) => caches.delete(k)))).then(() => self.clients.claim())); });
self.addEventListener("fetch", (e) => {
  if (e.request.method !== "GET") return;
  e.respondWith(fetch(e.request).then((r) => { const copy = r.clone(); caches.open(CACHE).then((c) => c.put(e.request, copy)); return r; }).catch(() => caches.match(e.request)));
});
