// Slides: the deck model, free of the DOM (tests/viewer_js/slides.test.mjs).
//
// A deck is a presentation inside the figure. Each slide pairs a 3D scene
// (a State, or a small "scene" patch over the figure's opening State) with
// text, images, shapes and plots laid out on a fixed 16:9 page that scales
// to the window. Elements that keep their id from one slide to the next
// stay on screen and move; the rest fade.
//
// Deck shape (manifest.deck, written by oviz/slides.py):
//   { format: "oviz-slides", version: 1, title, size: [W, H], theme,
//     autostart, defaultTransition, assets: {id: {blob|src, mime}},
//     data: {id: plot data}, slides: [slide] }
//   slide = { id, title, notes, scene | state, transition, background,
//             padding, elements: [element], steps: {n: {scene}} }
//   element = { id, kind: text|image|shape|plot, x, y, w, h, build, until,
//               ...kind fields }

export const DECK_FORMAT = "oviz-slides";
export const DECK_VERSION = 1;
export const ELEMENT_KINDS = ["text", "image", "shape", "plot"];

const num = (v, fb) => (Number.isFinite(Number(v)) ? Number(v) : fb);

let uidCounter = 0;
/** A short unique id for new slides and elements. */
export function slideUid(prefix = "el") {
  uidCounter = (uidCounter + 1) % 1e6;
  return `${prefix}-${Math.random().toString(36).slice(2, 7)}${uidCounter.toString(36)}`;
}

/** Whether a manifest block is a slide deck this viewer presents (not the classic placeholder). */
export function isSlideDeck(raw) {
  return !!raw && typeof raw === "object" && raw.format === DECK_FORMAT && Array.isArray(raw.slides);
}

/** A deck with every default filled in (a copy; the input is not changed). */
export function normalizeDeck(raw) {
  const d = raw && typeof raw === "object" ? JSON.parse(JSON.stringify(raw)) : {};
  const size = Array.isArray(d.size) && d.size.length === 2 ? d.size.map((x) => Math.max(1, num(x, 1))) : [1920, 1080];
  const deck = {
    format: DECK_FORMAT,
    version: DECK_VERSION,
    title: String(d.title || ""),
    size,
    theme: { background: "#000000", color: "#f2f4f8", accent: "#7cc4ff", font: "sans", fontSize: 32, ...(d.theme || {}) },
    autostart: d.autostart !== false,
    defaultTransition: {
      duration_ms: Math.max(0, num(d.defaultTransition?.duration_ms, 1400)),
      easing: String(d.defaultTransition?.easing || "easeInOutCubic"),
    },
    assets: d.assets && typeof d.assets === "object" ? d.assets : {},
    data: d.data && typeof d.data === "object" ? d.data : {},
    slides: [],
  };
  const seen = new Set();
  for (const s of Array.isArray(d.slides) ? d.slides : []) {
    if (!s || typeof s !== "object") continue;
    const slide = normalizeSlide(s, size);
    while (seen.has(slide.id)) slide.id = slideUid("slide");
    seen.add(slide.id);
    deck.slides.push(slide);
  }
  return deck;
}

export function normalizeSlide(s, size = [1920, 1080]) {
  const slide = {
    id: String(s.id || slideUid("slide")),
    title: String(s.title || ""),
    notes: String(s.notes || ""),
    scene: s.scene && typeof s.scene === "object" ? s.scene : null,
    state: s.state && typeof s.state === "object" ? s.state : null,
    transition: s.transition && typeof s.transition === "object"
      ? { duration_ms: Math.max(0, num(s.transition.duration_ms ?? s.transition.duration, 1400)), easing: String(s.transition.easing || "easeInOutCubic") }
      : null,
    background: s.background && typeof s.background === "object" ? { fit: "cover", opacity: 1, ...s.background } : null,
    padding: normalizePadding(s.padding),
    steps: s.steps && typeof s.steps === "object" ? s.steps : {},
    hidden: !!s.hidden,
    elements: [],
  };
  const ids = new Set();
  for (const e of Array.isArray(s.elements) ? s.elements : []) {
    const el = normalizeElement(e, size);
    if (!el) continue;
    while (ids.has(el.id)) el.id = slideUid(el.kind);
    ids.add(el.id);
    slide.elements.push(el);
  }
  return slide;
}

function normalizePadding(p) {
  if (!p || typeof p !== "object") return null;
  const out = {};
  for (const k of ["top", "right", "bottom", "left"]) if (Number.isFinite(Number(p[k]))) out[k] = Math.max(0, Number(p[k]));
  return Object.keys(out).length ? out : null;
}

export function normalizeElement(e, size = [1920, 1080]) {
  if (!e || typeof e !== "object") return null;
  const kind = ELEMENT_KINDS.includes(e.kind) ? e.kind : null;
  if (!kind) return null;
  const [W, H] = size;
  const el = {
    ...e,
    id: String(e.id || slideUid(kind)),
    kind,
    x: num(e.x, W * 0.1),
    y: num(e.y, H * 0.1),
    w: Math.max(1, num(e.w, W * 0.3)),
    h: Math.max(1, num(e.h, H * 0.1)),
    rot: num(e.rot, 0),
    build: Math.max(0, Math.round(num(e.build, 0))),
    until: e.until == null ? null : Math.max(0, Math.round(num(e.until, 0))),
    style: e.style && typeof e.style === "object" ? { ...e.style } : {},
  };
  if (kind === "text" && el.html == null) el.html = escapeText(String(e.text ?? ""));
  return el;
}

/** How many steps (builds) a slide has: one, plus one per later build. */
export function slideStepCount(slide) {
  let n = 0;
  for (const el of slide?.elements || []) n = Math.max(n, el.build || 0, el.until != null ? el.until - 1 : 0);
  for (const k of Object.keys(slide?.steps || {})) if (Number.isFinite(Number(k))) n = Math.max(n, Number(k));
  return n + 1;
}

/** Whether an element shows at a step of its slide. */
export function elementVisibleAt(el, step) {
  if (step < (el.build || 0)) return false;
  return el.until == null || step < el.until;
}

// ------------------------------------------------------------------ moving through a talk

/** The next slide after `index` that the talk shows (skipped slides count while editing), or -1. */
export function nextSlideIndex(slides, index, { editing = false } = {}) {
  let i = index + 1;
  while (i < slides.length && slides[i].hidden && !editing) i++;
  return i < slides.length ? i : -1;
}

/** Where "next" goes from a slide and step: its next build, else the next slide shown. Null at the end. */
export function nextPosition(slides, index, step, { editing = false } = {}) {
  const slide = slides[index];
  if (slide && step < slideStepCount(slide) - 1) return { index, step: step + 1 };
  const i = nextSlideIndex(slides, index, { editing });
  return i < 0 ? null : { index: i, step: 0 };
}

/** Where "previous" goes: the slide's previous build, else the last build of the slide shown before. */
export function previousPosition(slides, index, step, { editing = false } = {}) {
  if (step > 0) return { index, step: step - 1 };
  let i = index - 1;
  while (i >= 0 && slides[i].hidden && !editing) i--;
  return i < 0 ? null : { index: i, step: slideStepCount(slides[i]) - 1 };
}

/** What a key does to the slides, in the figure and in the presenter window alike. */
export function slideNavAction(key) {
  if (key === "ArrowRight" || key === "PageDown" || key === " " || key === "Enter") return "next";
  if (key === "ArrowLeft" || key === "PageUp" || key === "Backspace") return "previous";
  if (key === "Home") return "first";
  if (key === "End") return "last";
  return null;
}

/**
 * Where a talk stands, for the presenter view: 1-based slide and build
 * counters, the builds still to come on this slide, the next slide shown
 * (-1 at the end) and whether previous / next go anywhere.
 */
export function presenterInfo(deck, index, step, { editing = false } = {}) {
  const slides = deck?.slides || [];
  const slide = slides[index] || null;
  const steps = slide ? slideStepCount(slide) : 1;
  const at = slide ? step : 0;
  return {
    slide: slide ? index + 1 : 0,
    slides: slides.length,
    step: at + 1,
    steps,
    buildsLeft: slide ? Math.max(0, steps - 1 - at) : 0,
    nextIndex: nextSlideIndex(slides, slide ? index : -1, { editing }),
    canNext: !!nextPosition(slides, slide ? index : -1, at, { editing }),
    canPrevious: !!(slide && previousPosition(slides, index, at, { editing })),
    progress: slide && slides.length ? (index + (at + 1) / steps) / slides.length : 0,
  };
}

// A pausable stopwatch as plain data: `start` is when it last started
// running (ms; null while paused), `acc` the time banked before that.

export function stopwatch(now) {
  return { start: now, acc: 0 };
}

export function stopwatchElapsed(w, now) {
  return w.acc + (w.start == null ? 0 : Math.max(0, now - w.start));
}

/** Pause a running stopwatch, or carry on with a paused one. */
export function stopwatchToggle(w, now) {
  return w.start == null ? { start: now, acc: w.acc } : { start: null, acc: stopwatchElapsed(w, now) };
}

/** Back to zero; a running stopwatch keeps running. */
export function stopwatchReset(w, now) {
  return { start: w.start == null ? null : now, acc: 0 };
}

/** Elapsed time as m:ss, or h:mm:ss from an hour on. */
export function formatElapsed(ms) {
  const s = Math.max(0, Math.floor((Number(ms) || 0) / 1000));
  const hr = Math.floor(s / 3600), min = Math.floor((s % 3600) / 60), sec = s % 60;
  const two = (x) => String(x).padStart(2, "0");
  return hr ? `${hr}:${two(min)}:${two(sec)}` : `${min}:${two(sec)}`;
}

/**
 * Pair the elements of two slides by id: `keep` move from one box to the
 * other, `leave` fade out, `enter` fade in.
 */
export function morphPlan(fromEls, toEls) {
  const byId = new Map((fromEls || []).map((e) => [e.id, e]));
  const keep = [], enter = [];
  const kept = new Set();
  for (const b of toEls || []) {
    const a = byId.get(b.id);
    if (a && a.kind === b.kind) { keep.push([a, b]); kept.add(a.id); } else enter.push(b);
  }
  const leave = (fromEls || []).filter((a) => !kept.has(a.id));
  return { keep, leave, enter };
}

/** Fit a W×H page inside a w×h window: its scale and top-left offset (CSS px). */
export function fitStage(size, w, h) {
  const [W, H] = size;
  const scale = Math.max(1e-6, Math.min(w / W, h / H));
  return { scale, left: (w - W * scale) / 2, top: (h - H * scale) / 2, width: W * scale, height: H * scale };
}

/**
 * Window padding (CSS px) for a slide's page padding: the page edge plus
 * the padded page units, so the 3D view centres in the part the slide's
 * panels leave free.
 */
export function windowPadding(pad, fit, w, h) {
  if (!pad) return { top: 0, right: 0, bottom: 0, left: 0 };
  const s = fit.scale;
  const right = w - (fit.left + fit.width);
  const bottom = h - (fit.top + fit.height);
  return {
    top: pad.top != null ? fit.top + pad.top * s : 0,
    right: pad.right != null ? right + pad.right * s : 0,
    bottom: pad.bottom != null ? bottom + pad.bottom * s : 0,
    left: pad.left != null ? fit.left + pad.left * s : 0,
  };
}

// ------------------------------------------------------------------ scenes

/**
 * Resolve a slide's scene patch over `base` (the figure's opening State) to
 * a full State. `env` supplies what needs the live viewer:
 *   { manifest, timeToFrame(t), poseFromEyeTarget(eye, target, fov), makePose(p) }
 */
export function resolveSceneState(base, scene, env) {
  const st = JSON.parse(JSON.stringify(base));
  if (!scene || typeof scene !== "object") return st;
  const m = env.manifest || {};
  if (scene.group && typeof scene.group === "string") st.group = scene.group;
  // View mode and camera.
  if (scene.mode === "sky" || scene.mode === "3d") st.view.mode = scene.mode;
  const pose = scenePose(scene.camera, st.view.mode, env);
  if (pose) st.view.pose = pose;
  if (scene.returnCamera) {
    const back = scenePose(scene.returnCamera, "3d", env);
    if (back) st.view.returnPose = back;
  } else if (st.view.mode === "sky" && !st.view.returnPose && base.view?.mode !== "sky") {
    st.view.returnPose = JSON.parse(JSON.stringify(base.view.pose));
  }
  if (st.view.mode !== "sky") delete st.view.returnPose;
  if (scene.anchor != null) {
    const a = scene.anchor;
    st.view.anchor = typeof a === "string" ? { kind: a } : { ...a };
  } else if (pose) {
    // A new camera without an anchor: the viewer infers it on apply.
    delete st.view.anchor;
  }
  // Time.
  if (Number.isFinite(Number(scene.time))) st.time.frame = env.timeToFrame(Number(scene.time));
  if (Number.isFinite(Number(scene.frame))) st.time.frame = Number(scene.frame);
  if (Number.isFinite(Number(scene.speed))) st.time.speed = Number(scene.speed);
  delete st.time.playing;
  delete st.time.direction;
  if (scene.playing === -1 || scene.playing === 1 || scene.playing === true) {
    st.time.playing = true;
    st.time.direction = scene.playing === -1 ? -1 : 1;
  }
  // Layers: "only" first, then show / hide, then per-layer styles.
  const layers = layerIndex(m);
  const setVisible = (ref, on) => {
    for (const hit of layers.find(ref)) {
      if (hit.type === "trace") {
        const t = (st.traces[hit.key] ||= {});
        t.visible = on;
        if (on) t.inGroup = true;
      } else if (hit.type === "volume") {
        if (st.volumes[hit.key]) st.volumes[hit.key].visible = on;
      } else if (hit.type === "image") {
        (st.images[hit.key] ||= { opacity: 1 }).visible = on;
      }
    }
  };
  if (Array.isArray(scene.only)) {
    // (Not the grid's reference traces: G shows and hides those.)
    for (const t of m.traces || []) {
      if (t.showInLegend === false && !(st.volumes && t.key in st.volumes)) continue;
      if (st.traces[t.key]) st.traces[t.key].visible = false; else st.traces[t.key] = { visible: false };
    }
    for (const k of Object.keys(st.volumes || {})) st.volumes[k].visible = false;
    for (const k of Object.keys(st.images || {})) st.images[k].visible = false;
    for (const ref of scene.only) setVisible(ref, true);
  }
  for (const ref of scene.show || []) setVisible(ref, true);
  for (const ref of scene.hide || []) setVisible(ref, false);
  for (const [ref, patch] of Object.entries(scene.traces || {})) {
    for (const hit of layers.find(ref)) if (hit.type === "trace") Object.assign((st.traces[hit.key] ||= {}), patch);
  }
  for (const [ref, patch] of Object.entries(scene.volumes || {})) {
    for (const hit of layers.find(ref)) if (hit.type === "volume" && st.volumes[hit.key]) Object.assign(st.volumes[hit.key], patch);
  }
  for (const [ref, patch] of Object.entries(scene.images || {})) {
    for (const hit of layers.find(ref)) if (hit.type === "image") Object.assign((st.images[hit.key] ||= { visible: true, opacity: 1 }), patch);
  }
  if (scene.global && typeof scene.global === "object") Object.assign(st.global, scene.global);
  if (scene.sky && typeof scene.sky === "object") st.sky = { ...(st.sky || {}), ...scene.sky };
  // Sky backgrounds by key, survey or label: "skyOnly" first, then per-layer patches.
  if (Array.isArray(st.sky?.layers) && (Array.isArray(scene.skyOnly) || (scene.skyLayers && typeof scene.skyLayers === "object"))) {
    const same = (l, ref) => [l.key, l.survey, l.label].some((n) => n != null && String(n).toLowerCase() === String(ref).toLowerCase());
    st.sky.layers = st.sky.layers.map((l) => ({ ...l }));
    if (Array.isArray(scene.skyOnly)) for (const l of st.sky.layers) l.visible = scene.skyOnly.some((ref) => same(l, ref));
    for (const [ref, layerPatch] of Object.entries(scene.skyLayers || {})) {
      for (const l of st.sky.layers) if (same(l, ref)) Object.assign(l, layerPatch);
    }
  }
  if (scene.ext && typeof scene.ext === "object") st.ext = { ...(st.ext || {}), ...scene.ext };
  return st;
}

/** A camera pose from a scene's camera: eye/target, orbit angles (degrees), or a Sky gaze (l, b). */
export function scenePose(cam, mode, env) {
  if (!cam || typeof cam !== "object") return null;
  const fov = num(cam.fov, mode === "sky" ? 60 : 45);
  const vec = (v) => (Array.isArray(v) && v.length === 3 && v.every((x) => Number.isFinite(Number(x))) ? v.map(Number) : null);
  if (mode === "sky" && (cam.l != null || cam.b != null)) {
    const l = num(cam.l, 0) * Math.PI / 180, b = num(cam.b, 0) * Math.PI / 180;
    return env.makePose({ target: [0, 0, 0], distance: 0, yaw: l, pitch: b, fov });
  }
  const eye = vec(cam.eye), target = vec(cam.target);
  if (eye && target) {
    const p = env.poseFromEyeTarget(eye, target, fov);
    if (mode === "sky") { p.target = [0, 0, 0]; p.distance = 0; }
    return p;
  }
  if (target || cam.distance != null || cam.yaw != null || cam.pitch != null) {
    return env.makePose({
      target: target || [0, 0, 0],
      distance: Math.max(0, num(cam.distance, 1000)),
      yaw: num(cam.yaw, 0) * Math.PI / 180,
      pitch: num(cam.pitch, 25) * Math.PI / 180,
      fov,
    });
  }
  return null;
}

/** Find layers by key or (case-insensitive) name. */
export function layerIndex(m) {
  const entries = [];
  for (const t of m.traces || []) entries.push({ type: "trace", key: t.key, names: [t.key, t.name] });
  const seenVol = new Set();
  for (const v of m.volumes || []) {
    if (seenVol.has(v.stateKey)) continue;
    seenVol.add(v.stateKey);
    entries.push({ type: "volume", key: v.stateKey, names: [v.stateKey, v.key, v.name, v.groupName] });
  }
  for (const img of m.images || []) entries.push({ type: "image", key: img.key, names: [img.key, img.name] });
  const norm = (s) => String(s ?? "").trim().toLowerCase();
  return {
    entries,
    find(ref) {
      const r = norm(ref);
      if (!r) return [];
      const exact = entries.filter((e) => e.names.some((n) => n != null && norm(n) === r));
      return exact;
    },
  };
}

// ------------------------------------------------------------------ text

export function escapeText(s) {
  return String(s).replace(/[&<>]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;" }[c])).replace(/\n/g, "<br>");
}

const ALLOWED_TAGS = new Set(["b", "strong", "i", "em", "u", "s", "sub", "sup", "br", "span", "a", "div", "p", "ul", "ol", "li", "code", "small"]);
const ALLOWED_STYLE = new Set(["color", "font-weight", "font-style", "font-size", "text-decoration", "background-color", "opacity", "font-family", "letter-spacing"]);

/**
 * Keep the rich-text subset slides use (bold, italics, colour, size,
 * links, lists); drop every other tag, attribute and script.
 */
export function sanitizeSlideHtml(html, makeDoc) {
  const doc = makeDoc ? makeDoc() : (typeof document !== "undefined" ? document.implementation.createHTMLDocument("") : null);
  if (!doc) return escapeText(String(html ?? ""));
  const box = doc.createElement("div");
  box.innerHTML = String(html ?? "");
  const walk = (node) => {
    for (const child of [...node.childNodes]) {
      if (child.nodeType === 3) continue;
      if (child.nodeType !== 1) { child.remove(); continue; }
      const tag = child.tagName.toLowerCase();
      if (!ALLOWED_TAGS.has(tag)) {
        if (["script", "style", "iframe", "object", "embed", "img", "svg", "math", "link", "meta"].includes(tag)) { child.remove(); continue; }
        // Unknown inline wrapper: keep its text.
        walk(child);
        child.replaceWith(...child.childNodes);
        continue;
      }
      for (const attr of [...child.attributes]) {
        const name = attr.name.toLowerCase();
        if (name === "style") {
          const kept = [];
          for (const decl of attr.value.split(";")) {
            const i = decl.indexOf(":");
            if (i < 0) continue;
            const prop = decl.slice(0, i).trim().toLowerCase();
            const val = decl.slice(i + 1).trim();
            if (ALLOWED_STYLE.has(prop) && !/url\(|expression|javascript:/i.test(val)) kept.push(`${prop}: ${val}`);
          }
          if (kept.length) child.setAttribute("style", kept.join("; "));
          else child.removeAttribute("style");
        } else if (tag === "a" && name === "href") {
          if (!/^(https?:|mailto:|#)/i.test(attr.value.trim())) child.removeAttribute("href");
        } else if (!(tag === "a" && (name === "target" || name === "rel"))) {
          child.removeAttribute(attr.name);
        }
      }
      if (tag === "a") { child.setAttribute("target", "_blank"); child.setAttribute("rel", "noopener noreferrer"); }
      walk(child);
    }
  };
  walk(box);
  return box.innerHTML;
}

/** The plain text of a slide (its title, else its first text element), for lists and search. */
export function slideLabel(slide, index) {
  if (slide.title) return slide.title;
  for (const el of slide.elements || []) {
    if (el.kind !== "text") continue;
    const t = String(el.html || "").replace(/<br\s*\/?>/gi, " ").replace(/<[^>]+>/g, "").replace(/&nbsp;/g, " ")
      .replace(/&amp;/g, "&").replace(/&lt;/g, "<").replace(/&gt;/g, ">").replace(/\s+/g, " ").trim();
    if (t) return t.length > 60 ? `${t.slice(0, 58)}…` : t;
  }
  return `Slide ${index + 1}`;
}
