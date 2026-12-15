// Boot sequence: manifest → critical blobs → first frame → stream the rest.

import { readManifest, BundleStore } from "../core/loader.js";
import { Viewer, readPadding, setPaddingVars } from "./viewer.js";
import { mountUI } from "../ui/app-ui.js";
import { installApi } from "./api.js";

async function boot() {
  const root = document.getElementById("oviz-root");
  // A copy made with the browser's "Save Page As" holds the interface as it
  // was drawn (cards and buttons that no longer do anything) besides the
  // figure, and none of the views made in it: start clean, and say so.
  const snapshot = [...root.children].some((el) => !el.classList.contains("ov-boot"));
  if (snapshot) {
    root.replaceChildren();
    root.removeAttribute("style");
    for (const k of Object.keys(root.dataset)) delete root.dataset[k];
    root.dataset.boot = "loading";
    const loading = document.createElement("div");
    loading.className = "ov-boot";
    loading.innerHTML = '<div class="ov-boot-text">Loading figure…</div><div class="ov-boot-bar"><i></i></div>';
    root.append(loading);
  }
  const bootEl = root.querySelector(".ov-boot");
  const bootText = root.querySelector(".ov-boot-text");
  const bootBar = root.querySelector(".ov-boot-bar i");
  const t0 = performance.now();
  const timing = {};
  const setBoot = (text, frac) => {
    if (bootText && text) bootText.textContent = text;
    if (bootBar && frac != null) bootBar.style.transform = `scaleX(${Math.max(0.02, Math.min(frac, 1))})`;
  };
  // A page that embeds the figure under a sidebar can ask for padding up
  // front (`?padding=top,right,bottom,left`, CSS px), so the loading
  // screen and the first frame already centre in the uncovered part.
  let padding = {};
  try { padding = readPadding(new URLSearchParams(location.search).get("padding") || ""); } catch (_) { /* file:// quirks */ }
  setPaddingVars(padding);
  try {
    const manifest = readManifest();
    const store = new BundleStore(manifest);
    const criticalBytes = (manifest.blobs || []).filter((b) => (b.priority ?? 1) <= 0).reduce((s, b) => s + b.bytes, 0) || 1;
    let loadedCritical = 0;
    const off = store.onProgress((_, __, d) => {
      if ((d.priority ?? 1) <= 0) {
        loadedCritical += d.bytes;
        setBoot(null, loadedCritical / criticalBytes);
      }
    });
    setBoot("Decoding scene…", 0.05);
    await store.loadPriority(0);
    off();
    timing.critical = performance.now() - t0;
    const stage = document.createElement("div");
    stage.className = "ov-stage";
    root.prepend(stage);
    const tv = performance.now();
    const viewer = new Viewer(stage, manifest, store);
    if (Object.keys(padding).length) viewer.setPadding(padding);
    timing.viewer = performance.now() - tv;
    const ta = performance.now();
    await viewer.attachTraces();
    timing.traces = performance.now() - ta;
    viewer.start();
    const tr = performance.now();
    viewer.renderer.render();
    viewer.gl.finish();
    timing.firstRender = performance.now() - tr;
    timing.firstFrame = performance.now() - t0;
    const ui = mountUI(root, viewer);
    installApi(root, viewer, ui);
    if (snapshot) {
      ui.toast?.("This copy was saved with the browser's own Save Page command, so it has the figure but not the views made in it. Open the file saved with ⌘S instead.", { ms: 20000 });
    }
    root.dataset.boot = "ready";
    // The loading screen dissolves while the chrome rises into place.
    root.dataset.entrance = "true";
    if (bootEl) {
      bootEl.dataset.leaving = "true";
      setTimeout(() => bootEl.remove(), 450);
    }
    setTimeout(() => { delete root.dataset.entrance; }, 1700);
    // Stream heavier assets without blocking interaction.
    viewer.attachImages();
    ui.onBackgroundLoad?.("start");
    viewer.attachVolumes(() => ui.onBackgroundLoad?.("volume")).then(() => {
      timing.volumes = performance.now() - t0;
      ui.onBackgroundLoad?.("volumes-done");
    });
    ui.afterBoot?.();
    root.dataset.bootMs = timing.firstFrame.toFixed(0);
    viewer.timing = timing;
  } catch (err) {
    console.error(err);
    root.dataset.boot = "error";
    setBoot(`This figure could not start: ${err.message || err}`, 1);
    bootEl?.classList.add("ov-boot--error");
  }
}

if (document.readyState === "loading") {
  document.addEventListener("DOMContentLoaded", boot, { once: true });
} else {
  boot();
}
