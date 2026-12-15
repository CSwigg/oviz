// Self-export: rebuild this figure as a standalone HTML file.
//
// The page never regex-splices its own markup. Every piece it needs is kept
// verbatim in the DOM: the stylesheet, the manifest JSON, the base64 blob
// scripts (untouched, so data is never re-encoded) and the runtime script.
// Export swaps in a new manifest and reassembles the same skeleton the
// Python writer produces.

// The runtime itself is inlined in a script element, so its source must never
// contain a literal closing tag or comment opener: build them from parts.
const OPEN = "<" + "script";
const CLOSE = "<" + "/script>";

function jsonForScript(obj) {
  // \u003c keeps data from ending the element early and stays valid JSON.
  return JSON.stringify(obj).replace(/</g, "\\u003c");
}

function escapeHtml(s) {
  return String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
}

export function buildExportHtml(manifest, { title, theme = "dark", mode } = {}) {
  const doc = document;
  const modeId = mode || manifest.viewer?.mode || "focus";
  const style = doc.getElementById("oviz-style")?.textContent || "";
  const runtime = doc.getElementById("oviz-runtime")?.textContent || "";
  const blobs = [...doc.querySelectorAll("script[data-oviz-blob]")].map((el) => el.outerHTML).join("\n");
  const version = manifest.viewer?.version || "";
  const pageTitle = title ?? (doc.title || manifest.title || "Oviz figure");
  return [
    "<!doctype html>",
    `<html lang="en" data-oviz-theme="${escapeHtml(theme)}" data-oviz-mode="${escapeHtml(modeId)}">`,
    "<head>",
    '<meta charset="utf-8">',
    '<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">',
    `<meta name="generator" content="oviz ${escapeHtml(version)}">`,
    '<meta name="color-scheme" content="dark light">',
    `<title>${escapeHtml(pageTitle)}</title>`,
    `<style id="oviz-style">\n${style.replace(/^\n/, "")}</style>`,
    "</head>",
    "<body>",
    '<div id="oviz-root" class="ov-root" data-boot="loading">',
    '<div class="ov-boot" role="status" aria-live="polite"><div class="ov-boot-mark"><span></span><span></span><span></span></div><div class="ov-boot-text">Loading figure…</div><div class="ov-boot-bar"><i></i></div></div>',
    "</div>",
    `${OPEN} type="application/json" id="oviz-manifest">${jsonForScript(manifest)}${CLOSE}`,
    blobs,
    `${OPEN} id="oviz-runtime">\n${runtime.replace(/^\n/, "")}${CLOSE}`,
    "</body>",
    "</html>",
    "",
  ].join("\n");
}

let fileHandle = null;

/**
 * Save text as an HTML file: the File System Access API when available
 * (subsequent saves overwrite the same file), otherwise a download. `win`
 * is the window that asked: the slides' presenter view saves from its own
 * window, so the dialog opens there and the figure keeps its fullscreen.
 */
export async function saveHtml(text, suggestedName, { reuseHandle = false, win = window } = {}) {
  const doc = win.document;
  if (doc.fullscreenElement) {
    try { await doc.exitFullscreen(); } catch (_) { /* ignore */ }
  }
  const blob = new Blob([text], { type: "text/html" });
  if (win.showSaveFilePicker && win.isSecureContext !== false) {
    try {
      if (reuseHandle && fileHandle) {
        try {
          await writeFile(fileHandle, blob);
          return { ok: true, name: fileHandle.name };
        } catch (_) {
          // Picked in a window that has closed since, or access lapsed: pick again.
          fileHandle = null;
        }
      }
      // (The id makes the dialog open in the folder last saved to.)
      const handle = await win.showSaveFilePicker({
        id: "oviz-figure",
        suggestedName,
        types: [{ description: "Oviz figure", accept: { "text/html": [".html"] } }],
      });
      await writeFile(handle, blob);
      if (reuseHandle) fileHandle = handle;
      return { ok: true, name: handle.name };
    } catch (err) {
      if (err && err.name === "AbortError") return { ok: false, cancelled: true };
      // Fall through to a download (e.g. cross-origin iframes).
    }
  }
  const url = URL.createObjectURL(blob);
  const a = doc.createElement("a");
  a.href = url;
  a.download = suggestedName;
  doc.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 5000);
  return { ok: true, name: suggestedName, downloaded: true };
}

/** Local date and time for a file name: 2026-10-19_16-02-37. */
export function saveStamp(d = new Date()) {
  const p = (n) => String(n).padStart(2, "0");
  return `${d.getFullYear()}-${p(d.getMonth() + 1)}-${p(d.getDate())}_${p(d.getHours())}-${p(d.getMinutes())}-${p(d.getSeconds())}`;
}

/** A file's name without ".html" and without a date and time added by saving. */
export function saveBase(name) {
  return String(name || "").replace(/\.html?$/i, "").replace(/_\d{4}-\d{2}-\d{2}_\d{2}-\d{2}-\d{2}(-\d+)?$/, "");
}

// The folder each figure saves into, kept in this browser (IndexedDB, by key).
const HANDLES = { db: "oviz-save-folders", store: "folders" };

function handleDb() {
  return new Promise((resolve, reject) => {
    const req = indexedDB.open(HANDLES.db, 1);
    req.onupgradeneeded = () => req.result.createObjectStore(HANDLES.store);
    req.onsuccess = () => resolve(req.result);
    req.onerror = () => reject(req.error);
  });
}

async function folderGet(key) {
  try {
    const db = await handleDb();
    return await new Promise((resolve) => {
      const r = db.transaction(HANDLES.store).objectStore(HANDLES.store).get(key);
      r.onsuccess = () => resolve(r.result || null);
      r.onerror = () => resolve(null);
    });
  } catch (_) { return null; }
}

async function folderPut(key, handle) {
  try {
    const db = await handleDb();
    await new Promise((resolve) => {
      const t = db.transaction(HANDLES.store, "readwrite");
      if (handle) t.objectStore(HANDLES.store).put(handle, key); else t.objectStore(HANDLES.store).delete(key);
      t.oncomplete = t.onerror = t.onabort = () => resolve();
    });
  } catch (_) { /* not kept: the folder is asked for again next time */ }
}

/** Forget the folder a figure saves into (the next save asks again). */
export function forgetSaveFolder(key) {
  return folderPut(key, null);
}

/**
 * Save text as a new file named `<base>_<date>_<time>.html` in the figure's
 * folder: picked once (it starts in Downloads), then kept in this browser,
 * so later saves go straight there (the browser may ask once a session to
 * let the page edit the folder). Nothing is ever overwritten. Without the
 * File System Access API (Safari, Firefox) the file is downloaded instead.
 */
export async function saveToFolder(text, base, { key = "default", win = window, choose = false } = {}) {
  const doc = win.document;
  if (doc.fullscreenElement) {
    try { await doc.exitFullscreen(); } catch (_) { /* ignore */ }
  }
  const name = `${base}_${saveStamp()}.html`;
  if (!win.showDirectoryPicker || win.isSecureContext === false) return saveHtml(text, name, { win });
  try {
    let dir = choose ? null : await folderGet(key);
    if (dir) {
      const mode = { mode: "readwrite" };
      let ok = (await dir.queryPermission?.(mode)) === "granted";
      if (!ok) ok = (await dir.requestPermission?.(mode)) === "granted";
      if (!ok) dir = null;
    }
    if (!dir) {
      dir = await win.showDirectoryPicker({ id: "oviz-saves", mode: "readwrite", startIn: "downloads" });
      await folderPut(key, dir);
    }
    let file = name;
    for (let n = 2; await dir.getFileHandle(file).then(() => true, () => false); n++) file = `${base}_${saveStamp()}-${n}.html`;
    const handle = await dir.getFileHandle(file, { create: true });
    await writeFile(handle, new Blob([text], { type: "text/html" }));
    return { ok: true, name: file, folder: dir.name, handle };
  } catch (err) {
    if (err && err.name === "AbortError") return { ok: false, cancelled: true };
    throw err;
  }
}

/** Write the figure into a file picked earlier, if this page may still write it (no prompt). */
export async function writeHtmlTo(handle, text) {
  if ((await handle.queryPermission?.({ mode: "readwrite" })) !== "granted") return false;
  await writeFile(handle, new Blob([text], { type: "text/html" }));
  return true;
}

async function writeFile(handle, blob) {
  const w = await handle.createWritable();
  await w.write(blob);
  await w.close();
}
