// Aladin Lite v3 integration: lazy loading, registered camera sync and the
// HiPS layer stack.
//
// Registration: the Sky camera sits at the Sun with galactic +z up. A
// pinhole camera is a gnomonic (TAN) projection, so the Aladin TAN view
// registers exactly when its centre (l, b), horizontal field of view and
// "galactic north up" orientation match the WebGL camera. We push the pose
// to Aladin synchronously from the render loop, every frame the camera moves.

import { surveyResolver } from "./mirrors.js";

// Aladin Lite: the CDS's own build first, as figures have always loaded it.
// When the CDS does not answer, the same library from npm on public CDNs,
// pinned to a release and checked against its hash. npm ships an ES module,
// so that copy is imported (from a Blob URL, once its bytes check out).
const ALADIN_URLS = [
  "https://aladin.cds.unistra.fr/AladinLite/api/v3/latest/aladin.js",
  "https://aladin.u-strasbg.fr/AladinLite/api/v3/latest/aladin.js",
];
export const ALADIN_NPM_VERSION = "3.8.2";
const ALADIN_NPM_SRI = "sha384-/ymkiSIIZYSHUE2kIcPf4PWW4meM/MIvDZbgCurNjz4k6/Fe21cxLQ9cEn0DlBsZ";
const ALADIN_NPM_URLS = [
  `https://cdn.jsdelivr.net/npm/aladin-lite@${ALADIN_NPM_VERSION}/dist/aladin.js`,
  `https://unpkg.com/aladin-lite@${ALADIN_NPM_VERSION}/dist/aladin.js`,
];
// A CDS script still loading after this long gives way to the npm copy.
const SCRIPT_STALL_MS = 8000;

// The sky where no survey is drawn: black, like the stage behind the 3D view.
const SKY_BASE_COLOR = "rgb(0, 0, 0)";

// Hidden overlays kept attached so showing them again is instant.
const MAX_HIDDEN = 6;

// Aladin redraws its full-size canvases on every frame of its own loop,
// whether or not the sky is on screen. Behind the 3D view that halves the
// frame rate and stalls the first frames of a camera move, so the loop is
// left to stop once nothing has needed the sky for this long.
export const SKY_LINGER_MS = 2500;

/** Whether Aladin's loop may stop: nothing has needed the sky for `lingerMs`. */
export function skyLoopMayStop(now, neededAt, lingerMs = SKY_LINGER_MS) {
  return now - neededAt > lingerMs;
}

let loading = null;
let aladinLib = null; // the Aladin Lite in use, once loaded
let aladinFrom = ""; // where it came from

/** A classic script that defines window.A: resolves with A, or null. */
function loadClassicScript(src, stallMs) {
  return new Promise((resolve) => {
    let settled = false;
    const done = (A) => {
      if (settled) return;
      settled = true;
      clearTimeout(timer);
      resolve(A);
    };
    const timer = setTimeout(() => done(null), stallMs);
    const s = document.createElement("script");
    s.src = src;
    s.charset = "utf-8";
    s.async = true;
    s.onload = () => {
      // A stalled copy that arrives after another took over must not replace it.
      if (settled) { if (aladinLib && window.A !== aladinLib) window.A = aladinLib; return; }
      done(window.A?.aladin ? window.A : null);
    };
    s.onerror = () => { s.remove(); done(null); };
    document.head.append(s);
  });
}

/** The npm build (an ES module): fetched, checked against its hash, imported. */
async function importPinnedModule(url, integrity) {
  const res = await fetch(url, { integrity, mode: "cors", credentials: "omit" });
  if (!res.ok) throw new Error(`${url} answered ${res.status}`);
  const code = await res.text();
  const blob = URL.createObjectURL(new Blob([code], { type: "text/javascript" }));
  let mod = null;
  try {
    mod = await import(blob);
  } catch (_) {
    // Some pages cannot import Blob URLs: the same pinned file, directly.
    mod = await import(url);
  } finally {
    URL.revokeObjectURL(blob);
  }
  const A = mod?.default || mod?.A || null;
  return A?.aladin ? A : null;
}

/**
 * Try each source in turn: the classic scripts, then the pinned modules.
 * Resolves with the first Aladin Lite that loads and where it came from.
 * The browser pieces are parameters so tests can stand in for them.
 */
export async function loadAladinFrom({
  scripts = ALADIN_URLS, modules = ALADIN_NPM_URLS, integrity = ALADIN_NPM_SRI, stallMs = SCRIPT_STALL_MS,
  loadScript = loadClassicScript, importModule = importPinnedModule, setGlobal = (A) => { window.A = A; },
} = {}) {
  for (const src of scripts) {
    const t0 = Date.now();
    const A = await Promise.resolve().then(() => loadScript(src, stallMs)).catch(() => null);
    if (A) return { A, from: src };
    // A server that hangs rather than failing: do not wait for its twin too.
    if (Date.now() - t0 >= stallMs) break;
  }
  for (const src of modules) {
    const A = await Promise.resolve().then(() => importModule(src, integrity)).catch(() => null);
    if (A) {
      setGlobal(A);
      return { A, from: src };
    }
  }
  throw new Error("Aladin Lite could not be loaded (offline?).");
}

export function loadAladin() {
  if (loading) return loading;
  // The script can be on the page before its WebAssembly core is ready:
  // always wait for A.init, or Aladin starts half-initialised.
  if (window.A?.aladin) {
    loading = Promise.resolve(window.A.init).then(() => { aladinLib = window.A; return window.A; });
    loading.catch(() => { loading = null; });
    return loading;
  }
  loading = loadAladinFrom().then(({ A, from }) => Promise.resolve(A.init).then(() => {
    aladinLib = A;
    aladinFrom = from;
    // The npm copy cannot look survey IDs up while the CDS is down.
    if (aladinFromNpm()) surveyResolver.urlsOnly = true;
    return A;
  }));
  loading.catch(() => { loading = null; });
  return loading;
}

/** Where the Aladin Lite in use came from ("" until loaded, or when it was on the page). */
export function aladinSource() {
  return aladinFrom;
}

/** Whether that is the npm copy (the CDS's own build did not load). */
export function aladinFromNpm() {
  return !!aladinFrom && !/unistra|u-strasbg/.test(aladinFrom);
}

export class AladinSky {
  constructor(host, resolver = surveyResolver) {
    this.host = host;
    this.resolver = resolver; // where each survey's tiles come from (mirrors.js)
    this.aladin = null;
    this.A = null;
    this.ready = false;
    this.base = null;
    this.overlays = new Map(); // key → {name, hips, url, opacity, used}
    this.order = []; // attached overlays, bottom → top
    this.failed = new Map(); // layer key → load error
    this.tries = new Map(); // layer key → failed attempts so far
    this.waiting = new Set(); // surveys whose source is being settled
    this.lastSig = "";
    this.neededAt = 0; // when the sky was last needed (see keepAwake)
    this.loopStopped = false;
  }

  /** Start Aladin once, however many callers ask at the same time. */
  init(opts = {}) {
    if (!this._init) {
      this._init = this._start(opts);
      this._init.catch(() => { this._init = null; });
    }
    return this._init;
  }

  async _start({ survey = "P/DSS2/color", fov = 60 } = {}) {
    // Settle where the background comes from while the library loads.
    const [A, settled] = await Promise.all([loadAladin(), this.resolver.resolve(survey)]);
    if (this.aladin) return this.aladin;
    this.A = A;
    if (aladinFromNpm()) this.resolver.urlsOnly = true;
    // (Read again: the survey may have settled before Aladin had loaded.)
    const where = this.resolver.peek?.(survey) || settled;
    // A background with no live copy starts Aladin on DSS2, hidden until
    // a survey that is reachable needs the base layer.
    const base = where.url || (await this.resolver.resolve("P/DSS2/color")).url || "P/DSS2/color";
    this.baseId = where.url ? survey : "P/DSS2/color";
    const div = document.createElement("div");
    div.className = "ov-aladin";
    div.style.cssText = "position:absolute;inset:0;";
    this.host.append(div);
    this.host.dataset.aladin = aladinFromNpm() ? "npm" : "cds";
    this.aladin = A.aladin(div, {
      survey: base,
      fov,
      target: "0 0",
      cooFrame: "galactic",
      projection: "TAN",
      showReticle: false,
      showZoomControl: false,
      showFullscreenControl: false,
      showLayersControl: false,
      showGotoControl: false,
      showShareControl: false,
      showSimbadPointerControl: false,
      showCooGridControl: false,
      showSettingsControl: false,
      showProjectionControl: false,
      showStatusBar: false,
      showCooLocation: false,
      showFrame: false,
      showFov: false,
      showContextMenu: false,
      showCooGrid: false,
      lockNorthUp: true,
      inertia: false,
      realFullscreen: false,
      // Where no survey is drawn (layers faded out, outside a footprint) the
      // sky is black, like the stage; Aladin's own default is grey.
      backgroundColor: SKY_BASE_COLOR,
      // The npm copy only loads while the CDS is down, when its usage log
      // (a request to the CDS) cannot answer either.
      ...(this.host.dataset.aladin === "npm" ? { log: false } : {}),
    });
    try { this.aladin.setProjection?.("TAN"); } catch (_) { /* older API */ }
    try { this.aladin.setBackgroundColor?.(SKY_BASE_COLOR); } catch (_) { /* older API: the option above */ }
    // Hook Aladin's animation loop: `redraw` re-requests `this.redrawClbk`
    // every frame, so wrapping that property lets Oviz render in the same
    // callback, immediately before Aladin draws. It also lets the loop
    // stop: a frame that does not call on into Aladin is its last, until
    // keepAwake asks for another. In Sky view Oviz's frame calls keepAwake,
    // so the loop cannot stop there, however long ago its last frame was
    // (a hidden tab, a stalled page).
    const view = this.aladin.view;
    const loop = view && view.redrawClbk;
    if (typeof loop === "function") {
      view.redrawClbk = (t) => {
        try { this.onBeforeDraw?.(t); } catch (err) { console.error(err); }
        if (skyLoopMayStop(performance.now(), this.neededAt)) {
          this.loopStopped = true;
          return undefined;
        }
        return loop(t);
      };
      this.synchronized = true;
      // Time to load the first tiles before the loop may stop.
      this.keepAwake();
    }
    this.base = base;
    this.ready = true;
    this.host.dataset.ready = "true";
    return this.aladin;
  }

  /**
   * Say that the sky is needed now: shown, fading, or about to be. Aladin's
   * loop stops SKY_LINGER_MS after the last call and starts again with the
   * next one, keeping its canvases and tiles, so the sky comes back at once.
   */
  keepAwake(now = performance.now()) {
    this.neededAt = now;
    if (!this.loopStopped) return;
    this.loopStopped = false;
    const view = this.aladin?.view;
    if (typeof view?.redrawClbk === "function") requestAnimationFrame(view.redrawClbk);
  }

  /** Point Aladin at galactic (l, b) with a horizontal field of view. */
  setView(lDeg, bDeg, hfovDeg) {
    const a = this.aladin;
    if (!a) return;
    const sig = `${lDeg.toFixed(6)}|${bDeg.toFixed(6)}|${hfovDeg.toFixed(5)}`;
    if (sig === this.lastSig) return;
    try {
      a.gotoPosition(((lDeg % 360) + 360) % 360, bDeg);
      a.setFoV(Math.min(Math.max(hfovDeg, 1e-4), 179));
      a.view?.requestRedraw?.();
      // Only now is the pose Aladin's: a failed push is retried next frame.
      this.lastSig = sig;
    } catch (err) {
      // Aladin throws while its WebGL context is still warming up.
    }
  }

  /**
   * What Aladin is given for a layer's survey (an ID or a server URL), null
   * when no copy of it answers, undefined while that is being settled (the
   * stack is applied again once it is).
   */
  where(l, { report = true } = {}) {
    const id = l.survey || l.key;
    const r = this.resolver.peek(id);
    if (r) {
      if (r.url == null && report && !this.failed.has(l.key)) {
        const err = new Error(`${id}: no server answers`);
        err.offline = true;
        this.failed.set(l.key, err);
        queueMicrotask(() => this.onLayerStatus?.(l.key, "error", err));
      }
      return r.url;
    }
    if (!this.waiting.has(id)) {
      this.waiting.add(id);
      this.resolver.resolve(id).then(() => {
        this.waiting.delete(id);
        this.onNeedApply?.();
      });
    }
    return undefined;
  }

  _makeHiPS(url, name, opts) {
    const A = this.A || window.A;
    const a = this.aladin;
    if (typeof A.imageHiPS === "function") return A.imageHiPS(url, { name, ...opts });
    if (typeof a.newImageSurvey === "function") return a.newImageSurvey(url, { name, ...opts });
    if (typeof A.HiPS === "function") return A.HiPS(url, { name, ...opts });
    return url;
  }

  /**
   * Apply a layer stack (top first). Aladin's base layer keeps the survey it
   * opened with and stands in for that survey whenever it is the bottom
   * visible layer; every other survey is an overlay. Overlays stay attached
   * (at zero opacity) once used, so switching, blending and State
   * crossfades change opacities instead of re-downloading tiles. Only an
   * order change re-attaches the layers above it. A survey whose source is
   * still being settled joins when it is; while nothing else would show,
   * the sky in view stays as it is.
   */
  applyStack(layers, { backgroundVisible = true } = {}) {
    const a = this.aladin;
    if (!a) return;
    const shown = (l) => backgroundVisible && l.visible !== false && (l.opacity ?? 1) > 0.001;
    const wanted = layers.filter(shown);
    const urls = new Map(wanted.map((l) => [l.key, this.where(l)]));
    const visible = wanted.filter((l) => urls.get(l.key)).reverse(); // bottom → top
    if (!visible.length && wanted.some((l) => urls.get(l.key) === undefined)) return;
    const bottom = visible[0];
    const onBase = bottom && urls.get(bottom.key) === this.base ? bottom : null;
    this._applyBase(onBase);
    const want = visible.filter((l) => l !== onBase).map((l) => l.key);
    const byKey = new Map(layers.map((l) => [l.key, l]));
    // Aladin adds overlays on top: keep the attached ones already in the
    // wanted order (and still from the same server) and re-attach the rest
    // above them.
    let last = -1;
    let from = want.length;
    for (let i = 0; i < want.length; i++) {
      const pos = this.order.indexOf(want[i]);
      if (pos < 0 || pos < last || this.overlays.get(want[i]).url !== urls.get(want[i])) { from = i; break; }
      last = pos;
    }
    for (const key of want.slice(from)) if (this.overlays.has(key)) this._detach(key);
    for (const key of want.slice(from)) this._attach(byKey.get(key), urls.get(key));
    const inView = new Set(want);
    const now = performance.now();
    for (const key of this.order) {
      const o = this.overlays.get(key);
      const l = byKey.get(key);
      const on = inView.has(key) && l;
      const opacity = on ? Math.min(1, Math.max(0, l.opacity ?? 1)) : 0;
      if (Math.abs(o.opacity - opacity) > 1e-4) {
        o.opacity = opacity;
        this._setOpacity(o, opacity);
      }
      if (on) {
        o.used = now;
        this._applyStyle(o, l, () => a.getOverlayImageLayer?.(o.name));
      }
    }
    this._trim(inView);
  }

  /** Opacity and style of the base layer (0 when another survey is at the bottom). */
  _applyBase(l) {
    const a = this.aladin;
    const opacity = l ? Math.min(1, Math.max(0, l.opacity ?? 1)) : 0;
    const layer = (() => { try { return a.getBaseImageLayer?.(); } catch (_) { return null; } })();
    if (!layer) {
      // The base loads asynchronously at start: try again shortly.
      clearTimeout(this._baseRetry);
      this._baseRetry = setTimeout(() => this._applyBase(l), 250);
      return;
    }
    this._watchBase(layer);
    if (Math.abs((this.baseOpacity ?? -1) - opacity) > 1e-4) {
      try { layer.setOpacity?.(opacity); this.baseOpacity = opacity; } catch (_) { /* not ready */ }
    }
    if (l) this._applyStyle((this._baseStyle ||= {}), l, () => layer);
  }

  /**
   * If the base survey cannot load from where it was sent (an ID the npm
   * Aladin cannot look up while the CDS registry is down, say), the next
   * source takes over as an overlay.
   */
  _watchBase(layer) {
    if (this._baseWatched) return;
    this._baseWatched = true;
    const q = layer.query;
    if (!q || typeof q.then !== "function") return;
    q.then(null, () => {
      if (!this.resolver.reportFailure(this.baseId)) return;
      this.base = null;
      this.onNeedApply?.();
    });
  }

  _attach(l, url = this.where(l)) {
    if (!l || !url) return;
    const a = this.aladin;
    const key = l.key;
    const name = `ov-${key}`;
    const settle = (ok, err) => {
      if (this.overlays.get(key)?.hips !== hips) return; // replaced meanwhile
      if (ok) {
        this.tries.delete(key);
        if (this.failed.delete(key)) this.onLayerStatus?.(key, "ready");
        return;
      }
      if (this.failed.has(key)) return;
      // A slow or busy server: attach again (twice) before calling the
      // survey unavailable.
      const tries = (this.tries.get(key) || 0) + 1;
      this.tries.set(key, tries);
      if (tries <= 2) {
        setTimeout(() => {
          if (this.overlays.get(key)?.hips !== hips) return;
          this._detach(key);
          this.onNeedApply?.();
        }, 1200 * tries);
        return;
      }
      // Its server answered but Aladin cannot load it: try the next copy.
      if (this.resolver.reportFailure(l.survey || key)) {
        this.tries.delete(key);
        this._detach(key);
        this.onNeedApply?.();
        return;
      }
      this.failed.set(key, err || new Error("unavailable"));
      this.onLayerStatus?.(key, "error", err);
    };
    // Aladin's metadata query decides (it reports a server that fails);
    // the callbacks are a fallback.
    const verdict = (err) => {
      const q = hips?.query;
      if (q && typeof q.then === "function") q.then(() => settle(true), (e) => settle(false, e || err));
      else settle(false, err);
    };
    const hips = this._makeHiPS(url, l.survey || key, {
      successCallback: () => settle(true),
      errorCallback: (err) => verdict(err),
    });
    const q = hips?.query;
    if (q && typeof q.then === "function") q.then(() => settle(true), () => {});
    try { hips?.setOpacity?.(0); } catch (_) { /* not ready */ }
    try {
      if (typeof a.addImageLayer === "function") a.addImageLayer(hips, name);
      else a.setOverlayImageLayer(hips, name);
    } catch (err) {
      console.warn("Oviz sky: overlay failed", key, err);
      this.failed.set(key, err);
      this.onLayerStatus?.(key, "error", err);
      return;
    }
    this.overlays.set(key, { name, hips, url, opacity: 0, used: performance.now() });
    this.order.push(key);
  }

  /**
   * Attach a survey hidden (opacity 0) ahead of need, e.g. the backgrounds
   * saved views switch to, so their tiles are in when a transition shows them.
   */
  preload(l) {
    if (!this.aladin || !l?.key || this.overlays.has(l.key)) return;
    const layer = { key: l.key, survey: l.survey || l.key };
    const url = this.where(layer, { report: false });
    if (url === undefined) {
      this.resolver.resolve(layer.survey).then(() => this.preload(l));
      return;
    }
    if (!url || url === this.base) return;
    this._attach(layer, url);
    const o = this.overlays.get(l.key);
    if (o) o.used = 0; // first to go if the cache is full
  }

  /** Let go of a survey taken out of the figure (hidden ones stay cached). */
  forget(key) {
    if (this.overlays.has(key)) this._detach(key);
  }

  /** Keep at most MAX_HIDDEN hidden overlays attached (the most recently shown). */
  _trim(wanted) {
    const hidden = this.order.filter((k) => !wanted.has(k));
    if (hidden.length <= MAX_HIDDEN) return;
    hidden.sort((x, y) => this.overlays.get(x).used - this.overlays.get(y).used);
    for (const key of hidden.slice(0, hidden.length - MAX_HIDDEN)) this._detach(key);
  }

  _setOpacity(o, opacity) {
    const a = this.aladin;
    let layer = null;
    try { layer = a.getOverlayImageLayer?.(o.name); } catch (_) { layer = null; }
    const target = layer || o.hips;
    try { target?.setOpacity?.(opacity); } catch (_) { /* retried next apply */ }
    if (!layer) setTimeout(() => {
      try { a.getOverlayImageLayer?.(o.name)?.setOpacity?.(o.opacity); } catch (_) { /* ignore */ }
    }, 250);
  }

  /** Stretch, colormap and cuts of a layer (base or overlay). */
  _applyStyle(o, l, getLayer) {
    const sig = `${l.stretch || ""}|${l.colormap || ""}|${l.cut_min ?? ""}|${l.cut_max ?? ""}`;
    if (o.styleSig === sig) return;
    let layer = null;
    try { layer = getLayer(); } catch (_) { layer = null; }
    if (!layer) return;
    o.styleSig = sig;
    try {
      if (l.colormap || l.stretch || o.styled) {
        layer.setColormap?.(l.colormap || "native", { stretch: l.stretch || "linear" });
        o.styled = true;
      }
      // Like the classic viewer, cuts apply only when both ends are set.
      if (Number.isFinite(l.cut_min) && Number.isFinite(l.cut_max) && l.cut_max > l.cut_min) layer.setCuts?.(l.cut_min, l.cut_max);
    } catch (_) { /* optional features */ }
  }

  _detach(key) {
    const o = this.overlays.get(key);
    if (o) {
      try { this.aladin.removeImageLayer?.(o.name); } catch (_) { /* ignore */ }
    }
    this.overlays.delete(key);
    this.order = this.order.filter((k) => k !== key);
  }

  /** Draw the current Aladin view into a 2D canvas (for screenshots). */
  async drawInto(ctx, w, h) {
    const a = this.aladin;
    if (!a) return;
    try {
      // A padded view's survey spans a frame larger than the window
      // (`frame`, CSS px, set by the Sky plugin): draw the window's part.
      const f = this.frame;
      const kx = f ? w / f.windowWidth : 1, ky = f ? h / f.windowHeight : 1;
      const box = f ? [f.left * kx, f.top * ky, f.width * kx, f.height * ky] : [0, 0, w, h];
      const url = await a.getViewDataURL?.({ format: "image/png", width: Math.round(box[2]), height: Math.round(box[3]) });
      if (!url) return;
      const img = new Image();
      img.src = url;
      await img.decode();
      ctx.drawImage(img, ...box);
    } catch (err) {
      console.warn("Oviz sky: background capture failed", err);
    }
  }
}
