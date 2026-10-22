// Standalone desktop shell (Electron). Serves the app from a private
// localhost port, because Web Workers and the offline cache do not run from
// file://, and opens it in its own window.
//   npm install            (once; downloads Electron)
//   npm run desktop        (run)
//   npm run desktop:build  (package an installer for this OS into dist/)
"use strict";
const { app, BrowserWindow, shell } = require("electron");
const http = require("http");
const fs = require("fs");
const path = require("path");

const root = path.resolve(__dirname, "..");
const types = { ".html": "text/html", ".js": "text/javascript", ".css": "text/css", ".json": "application/json", ".svg": "image/svg+xml", ".webmanifest": "application/manifest+json" };

function serve() {
  return new Promise((resolve) => {
    const server = http.createServer((req, res) => {
      const url = decodeURIComponent(req.url.split("?")[0]);
      const file = path.normalize(path.join(root, url === "/" ? "/web/index.html" : url));
      if (!file.startsWith(root + path.sep)) { res.writeHead(403); res.end(); return; }
      fs.readFile(file, (err, data) => {
        if (err) { res.writeHead(404); res.end(); return; }
        res.writeHead(200, { "Content-Type": types[path.extname(file)] || "application/octet-stream" });
        res.end(data);
      });
    });
    server.listen(0, "127.0.0.1", () => resolve(server.address().port));
  });
}

app.whenReady().then(async () => {
  const port = await serve();
  const win = new BrowserWindow({ width: 1440, height: 920, title: "RAD Backlash Lattice Simulator", webPreferences: { contextIsolation: true } });
  // Links to other sites (paper, GitHub) open in the system browser.
  win.webContents.setWindowOpenHandler(({ url }) => { if (!url.startsWith(`http://127.0.0.1:${port}`)) shell.openExternal(url); return { action: "deny" }; });
  win.loadURL(`http://127.0.0.1:${port}/web/index.html`);
});
app.on("window-all-closed", () => app.quit());
