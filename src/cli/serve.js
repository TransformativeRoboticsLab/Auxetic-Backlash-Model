#!/usr/bin/env node
// Zero-dependency static server for the browser simulator.
//   node cli/serve.js [port] [--open] [--lan]
//   --open  open the app in the default browser
//   --lan   listen on all interfaces so collaborators on the same network can
//           connect (http://<this-machine>:<port>/web/index.html). Off by default.
"use strict";
const http = require("http");
const fs = require("fs");
const path = require("path");
const os = require("os");
const { spawn } = require("child_process");

const args = process.argv.slice(2);
const root = path.resolve(__dirname, "..");
const port = Number(args.find((a) => /^\d+$/.test(a)) || process.env.PORT || 8771);
const host = args.includes("--lan") ? "0.0.0.0" : "127.0.0.1";
const types = {
  ".html": "text/html", ".js": "text/javascript", ".css": "text/css", ".json": "application/json",
  ".png": "image/png", ".svg": "image/svg+xml", ".webmanifest": "application/manifest+json", ".csv": "text/csv",
};

http.createServer((req, res) => {
  const url = decodeURIComponent(req.url.split("?")[0]);
  if (url === "/") { res.writeHead(302, { Location: "/web/index.html" }); res.end(); return; }
  const file = path.normalize(path.join(root, url));
  if (!file.startsWith(root + path.sep)) { res.writeHead(403); res.end(); return; }
  fs.readFile(file, (err, data) => {
    if (err) { res.writeHead(404); res.end("not found"); return; }
    res.writeHead(200, { "Content-Type": types[path.extname(file)] || "application/octet-stream", "Cache-Control": "no-cache" });
    res.end(data);
  });
}).listen(port, host, () => {
  const local = `http://127.0.0.1:${port}/web/index.html`;
  console.log(`RAD lattice simulator: ${local}  (Ctrl+C to stop)`);
  if (host === "0.0.0.0") {
    for (const nets of Object.values(os.networkInterfaces())) for (const n of nets || []) if (n.family === "IPv4" && !n.internal) console.log(`  on your network: http://${n.address}:${port}/web/index.html`);
  }
  if (args.includes("--open")) {
    const cmd = process.platform === "darwin" ? "open" : process.platform === "win32" ? "cmd" : "xdg-open";
    spawn(cmd, process.platform === "win32" ? ["/c", "start", "", local] : [local], { detached: true, stdio: "ignore" }).unref();
  }
});
