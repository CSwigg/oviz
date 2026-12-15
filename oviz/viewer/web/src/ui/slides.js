// Slides: a presentation that lives in the figure.
//
// Every slide is a 3D scene (a full viewer State, or a scene patch over the
// figure's opening State) plus text, images, shapes and linked plots laid
// out on a 16:9 page that scales to the window. Moving between slides flies
// the camera, sweeps time and fades layers like saved views do; elements
// that keep their id stay on screen and glide to their new place. The 3D
// view stays live: drag to look around, then carry on.
//
// E edits the deck in place (drag, resize, double-click to type, add text,
// images, shapes and plots, capture the current view into the slide,
// reorder slides) and ⌘S saves the figure with it. Edits autosave in this
// browser until then.
//
// H opens the presenter view (slides-presenter.js): the notes, the next
// slide, the counter and a timer in a second window for the speaker.

import { h, icon, iconButton, clear, kbd, MOD } from "./dom.js";
import { captureState } from "../app/states.js";
import { makePose, poseFromEyeTarget } from "../engine/camera.js";
import { readDraft, writeDraft, deleteDraft } from "../app/drafts.js";
import { figureId } from "./story.js";
import { clamp } from "../core/math.js";
import { rafThrottle } from "../core/emitter.js";
import {
  isSlideDeck, normalizeDeck, normalizeSlide, normalizeElement, slideStepCount, elementVisibleAt,
  morphPlan, fitStage, windowPadding, resolveSceneState, sanitizeSlideHtml, slideLabel, slideUid,
  nextPosition, previousPosition, slideNavAction, DECK_FORMAT, DECK_VERSION,
} from "./slides-model.js";
import { createSlidePlot } from "./slides-plots.js";
import { SlidesPresenter } from "./slides-presenter.js";

const FONTS = {
  sans: 'var(--ov-font, -apple-system, "Helvetica Neue", Arial, sans-serif)',
  mono: '"SF Mono", ui-monospace, Menlo, Monaco, "Roboto Mono", monospace',
  serif: '"Iowan Old Style", "Palatino Linotype", Georgia, serif',
};
const HANDLES = ["nw", "n", "ne", "e", "se", "s", "sw", "w"];
const UNDO_LIMIT = 80;

export class SlidesPlugin {
  constructor() {
    this.name = "slides";
    this.deck = null;
    this.index = -1;
    this.step = 0;
    this.presenting = false;
    this.editing = false;
    this.nodes = new Map();
    this.stateCache = new Map();
    this.thumbs = new Map();
    this.assetUrls = new Map();
    this.undoStack = [];
    this.redoStack = [];
    this.selected = null;
    this.dirty = false;
    this.navToken = 0;
    // Bumped on every deck edit, so the presenter window redraws what changed.
    this.deckRev = 0;
    this.presenter = null;
  }

  // ------------------------------------------------------------ setup

  attach(ui) {
    this.ui = ui;
    ui.slides = this;
    const v = (this.viewer = ui.viewer);
    this.sky = ui.plugins.find((p) => p.name === "sky") || null;
    this.deck = isSlideDeck(v.manifest.deck) ? normalizeDeck(v.manifest.deck) : null;
    this.figureKey = figureId(v.manifest);
    this.draftKey = `oviz.deck.${this.figureKey}`;
    this.build();
    const relayout = rafThrottle(() => this.layout());
    window.addEventListener("resize", relayout);
    v.on("time", () => this.syncTimeReadout());
    window.addEventListener("pagehide", () => {
      // Notes still being typed in the presenter window are kept first.
      this.presenter?.commitNotes();
      this.flushDraft();
      this.presenter?.disconnect();
    });
  }

  get story() {
    return this.ui.plugins.find((p) => p.name === "states");
  }

  afterBoot() {
    const v = this.viewer;
    // Slides resolve their scenes over the figure as it opened.
    this.base = captureState(v, this.sky);
    if (this.base.ext) delete this.base.ext.ui;
    this.syncResume();
    if (!this.deck) return;
    this.restoreDraft().then(() => this.syncResume());
    if (this.deck.autostart && this.deck.slides.length && !location.hash) this.start(0, { instant: true });
  }

  build() {
    const ui = this.ui;
    // The page: a fixed-size 16:9 sheet scaled to fit the window.
    this.page = h("div", { class: "ov-sl-page" });
    this.layer = h("div", { class: "ov-slides", "data-open": "false", "aria-live": "polite" }, this.page);
    // Slide backgrounds sit behind the 3D canvas (it is transparent).
    const stage = this.viewer.container || this.viewer.renderer?.canvas?.parentElement;
    this.bgA = h("div", { class: "ov-sl-bg" });
    this.bgB = h("div", { class: "ov-sl-bg" });
    if (stage) stage.prepend(this.bgA, this.bgB);
    this.bgFront = this.bgA;
    // Navigation: counter, steps, overview, edit, exit.
    this.counter = h("span", { class: "ov-sl-count" });
    this.prevBtn = iconButton("stepBack", "Previous", () => this.previous(), { shortcut: "←" });
    this.nextBtn = iconButton("stepFwd", "Next", () => this.next(), { shortcut: "→" });
    this.gridBtn = iconButton("grid", "All slides", () => this.toggleOverview(), { shortcut: "G" });
    this.editBtn = iconButton("pen", "Edit slides", () => this.setEditing(!this.editing), { shortcut: "E" });
    this.notesBtn = iconButton("text", "Speaker notes", () => this.toggleNotes(), { shortcut: "N" });
    this.presenterBtn = iconButton("presenter", "Presenter view (second window)", () => this.openPresenter(), { shortcut: "H", cls: "ov-sl-presenter-btn" });
    this.exitBtn = iconButton("close", "Explore (leave slides)", () => this.stop(), { shortcut: "Esc" });
    this.nav = h("div", { class: "ov-sl-nav ov-glass", role: "toolbar", "aria-label": "Slides" },
      this.prevBtn, this.counter, this.nextBtn, h("span", { class: "ov-toolbar-sep" }), this.gridBtn, this.notesBtn, this.presenterBtn, this.editBtn, this.exitBtn);
    this.progress = h("div", { class: "ov-sl-progress" }, h("i"));
    this.timeTag = h("div", { class: "ov-sl-time" });
    this.notesEl = h("div", { class: "ov-sl-notes ov-glass", hidden: true });
    this.resumeBtn = h("button", { class: "ov-sl-resume ov-glass", type: "button", hidden: true, onclick: () => this.start(Math.max(0, this.index)) },
      icon("present"), h("span", null, "Slides"), kbd("P"));
    this.layer.append(this.nav, this.progress, this.timeTag, this.notesEl);
    ui.ui.append(this.layer, this.resumeBtn);
    this.buildEditor();
    this.bindPage();
    let idleTimer = 0;
    const wake = () => {
      this.layer.dataset.idle = "false";
      clearTimeout(idleTimer);
      idleTimer = setTimeout(() => { this.layer.dataset.idle = "true"; }, 2600);
    };
    ui.root.addEventListener("pointermove", wake, { passive: true });
    this.nav.addEventListener("pointerenter", () => clearTimeout(idleTimer));
    this.nav.addEventListener("pointerleave", wake);
  }

  syncResume() {
    this.resumeBtn.hidden = !this.deck || !this.deck.slides.length || this.presenting;
  }

  // ------------------------------------------------------------ assets & data

  assetUrl(id) {
    if (!id || !this.deck) return null;
    if (typeof id === "string" && /^(data:|https?:|blob:)/.test(id)) return id;
    const a = this.deck.assets[id];
    if (!a) return null;
    if (a.src) return a.src;
    return this.assetUrls.get(id) || null;
  }

  /** Resolve an asset to a URL (media blobs decode on first use). */
  async loadAsset(id) {
    const direct = this.assetUrl(id);
    if (direct) return direct;
    const a = this.deck?.assets[id];
    if (!a?.blob) return null;
    if (!this._assetLoads) this._assetLoads = new Map();
    if (!this._assetLoads.has(id)) {
      this._assetLoads.set(id, this.viewer.store.get(a.blob).then((blob) => {
        const b = blob instanceof Blob ? blob : new Blob([blob], { type: a.mime || "image/png" });
        const url = URL.createObjectURL(b);
        this.assetUrls.set(id, url);
        return url;
      }).catch(() => null));
    }
    return this._assetLoads.get(id);
  }

  resolveData(ref) {
    if (ref && typeof ref === "object") return ref;
    if (typeof ref === "string" && this.deck?.data?.[ref]) return this.deck.data[ref];
    return null;
  }

  plotContext() {
    return {
      viewer: this.viewer,
      ui: this.ui,
      resolveData: (ref) => this.resolveData(ref),
      assetUrl: (id) => this.assetUrl(id),
      loadAsset: (id) => this.loadAsset(id),
      editing: () => this.editing,
      hoverObject: (hit) => this.viewer.setHover(hit && this.viewer.traceByKey.has(hit.trace) ? hit : null),
      selectObject: (hit) => { if (hit && this.viewer.traceByKey.has(hit.trace)) this.ui.select(hit); },
    };
  }

  // ------------------------------------------------------------ states

  env() {
    const v = this.viewer;
    return {
      manifest: v.manifest,
      timeToFrame: (t) => v.timeline.timeToFrame(t),
      poseFromEyeTarget,
      makePose,
    };
  }

  /** The full State for a slide at a step (scene patches resolve over the opening State). */
  stateFor(index, step = 0) {
    const key = `${index}:${step}`;
    if (this.stateCache.has(key)) return this.stateCache.get(key);
    const slide = this.deck.slides[index];
    let st;
    if (step > 0) {
      const patch = slide.steps?.[step]?.scene;
      st = patch ? resolveSceneState(this.stateFor(index, step - 1), patch, this.env()) : this.stateFor(index, step - 1);
    } else if (slide.state) {
      st = JSON.parse(JSON.stringify(slide.state));
    } else {
      st = resolveSceneState(this.base || captureState(this.viewer, this.sky), slide.scene, this.env());
    }
    // Slides leave the interface alone (they keep it hidden while presenting).
    if (st.ext) delete st.ext.ui;
    this.stateCache.set(key, st);
    return st;
  }

  invalidateStates(index = null) {
    if (index == null) this.stateCache.clear();
    else for (const k of [...this.stateCache.keys()]) if (k.startsWith(`${index}:`)) this.stateCache.delete(k);
  }

  // ------------------------------------------------------------ presenting

  start(index = 0, { instant = false } = {}) {
    if (!this.deck || !this.deck.slides.length) {
      this.ui.toast("This figure has no slides yet · press E to make some");
      return;
    }
    const story = this.story;
    if (story?.presenting) story.present(false);
    this.presenting = true;
    this.ui.root.dataset.slides = "on";
    this.layer.dataset.open = "true";
    // Slides hide the figure's chrome (without the zen-mode hint).
    this.ui._zenHinted = true;
    this.ui.setZen(true);
    this.ui.select(null, { recordUndo: false });
    this.syncResume();
    this.layout();
    this.go(clamp(index, 0, this.deck.slides.length - 1), 0, { instant });
  }

  stop() {
    if (!this.presenting) return;
    if (this.editing) this.setEditing(false);
    this.toggleOverview(false);
    this.presenting = false;
    this.ui.root.dataset.slides = "off";
    this.layer.dataset.open = "false";
    this.clearElements();
    this.setBackground(null);
    this.viewer.setPadding({ top: 0, right: 0, bottom: 0, left: 0 }, { duration: 500 });
    this.ui.setZen(false);
    this.syncResume();
    this.syncPresenter();
  }

  next() {
    if (!this.deck) return;
    const to = nextPosition(this.deck.slides, this.index, this.step, { editing: this.editing });
    if (to) return this.go(to.index, to.step);
  }

  previous() {
    if (!this.deck) return;
    const to = previousPosition(this.deck.slides, this.index, this.step, { editing: this.editing });
    if (to) return this.go(to.index, to.step);
  }

  /** Show slide `index` at `step`: fly the scene and morph the page. */
  go(index, step = 0, { instant = false, duration = null } = {}) {
    const deck = this.deck;
    if (!deck || !deck.slides[index]) return Promise.resolve();
    const slide = deck.slides[index];
    step = clamp(step, 0, slideStepCount(slide) - 1);
    const from = this.index;
    const fromSlide = deck.slides[from] || null;
    const jump = Math.abs(index - from) > 1;
    this.index = index;
    this.step = step;
    const token = ++this.navToken;
    const spec = slide.transition || deck.defaultTransition;
    const reduce = window.matchMedia?.("(prefers-reduced-motion: reduce)").matches;
    let ms = instant || reduce ? 0 : Number(duration ?? spec.duration_ms);
    // Overview jumps and step changes travel faster than a full transition.
    if (!instant && jump) ms = Math.min(ms, 1100);
    if (!instant && from === index) ms = Math.min(ms, slide.steps?.[step]?.duration_ms ?? ms);
    this.renderPage(slide, step, fromSlide, { ms: instant ? 0 : Math.min(Math.max(ms, 280), 900) });
    this.setBackground(slide.background, { ms: instant ? 0 : Math.min(ms, 900) });
    this.applyPadding(slide, { ms: instant ? 0 : ms });
    this.renderChrome();
    this.renderNotes();
    this.ui.select(null, { recordUndo: false });
    const story = this.story;
    const st = this.stateFor(index, step);
    const arrive = story
      ? story.applyState(st, { instant: ms <= 0, duration_ms: ms, easing: spec.easing })
      : Promise.resolve();
    this.emitDom("oviz:slide", { index: index + 1, step, id: slide.id });
    return arrive.then(() => {
      if (token !== this.navToken) return;
      this.captureThumb(slide);
      if (this.editing) this.renderRail();
    });
  }

  emitDom(type, detail) {
    try { this.ui.root.dispatchEvent(new CustomEvent(type, { detail, bubbles: true })); } catch (_) { /* old browsers */ }
  }

  async captureThumb(slide) {
    const story = this.story;
    if (!story?.thumbnail || this.thumbs.has(slide.id)) return;
    await new Promise((r) => setTimeout(r, 120));
    if (this.deck.slides[this.index] !== slide) return;
    const url = await story.thumbnail();
    if (!url) return;
    this.thumbs.set(slide.id, url);
    this.syncPresenter();
  }

  // ------------------------------------------------------------ layout

  layout() {
    if (!this.deck) return;
    const root = this.ui.root;
    const w = root.clientWidth || window.innerWidth, hgt = root.clientHeight || window.innerHeight;
    // Editing, the page sits between the slide list and the inspector, under the toolbar.
    const room = this.editing && w > 900 ? { left: 238, right: 262, top: 62, bottom: 58 } : { left: 0, right: 0, top: 0, bottom: 0 };
    const fit = fitStage(this.deck.size, w - room.left - room.right, hgt - room.top - room.bottom);
    fit.left += room.left;
    fit.top += room.top;
    this.fit = fit;
    const [W, H] = this.deck.size;
    Object.assign(this.page.style, {
      width: `${W}px`, height: `${H}px`,
      transform: `translate(${fit.left.toFixed(2)}px, ${fit.top.toFixed(2)}px) scale(${fit.scale.toFixed(5)})`,
    });
    this.layer.style.setProperty("--ov-sl-scale", fit.scale.toFixed(5));
    const t = this.deck.theme || {};
    this.page.style.setProperty("--ov-sl-color", t.color || "#f2f4f8");
    this.page.style.setProperty("--ov-sl-accent", t.accent || "#7cc4ff");
    this.page.style.setProperty("--ov-sl-font", FONTS[t.font] || t.font || FONTS.sans);
    if (this.presenting && this.deck.slides[this.index]) this.applyPadding(this.deck.slides[this.index], { ms: 0 });
  }

  applyPadding(slide, { ms = 0 } = {}) {
    if (!this.fit) this.layout();
    const root = this.ui.root;
    const w = root.clientWidth || window.innerWidth, hgt = root.clientHeight || window.innerHeight;
    const pad = windowPadding(slide.padding, this.fit, w, hgt);
    this.viewer.setPadding(pad, { duration: ms });
  }

  setBackground(bg, { ms = 0 } = {}) {
    const back = this.bgFront === this.bgA ? this.bgB : this.bgA;
    const front = this.bgFront;
    const sig = bg ? JSON.stringify(bg) : "";
    if (sig === this._bgSig) return;
    this._bgSig = sig;
    const show = (el, b) => {
      el.style.transition = ms ? `opacity ${ms}ms ease` : "none";
      if (!b) { el.style.opacity = "0"; return; }
      el.style.backgroundColor = b.color || "transparent";
      el.style.backgroundSize = b.fit === "contain" ? "contain" : b.fit === "fill" ? "100% 100%" : "cover";
      el.style.backgroundPosition = b.position || "center";
      el.style.filter = b.dim ? `brightness(${1 - clamp(b.dim, 0, 1)})` : "";
      const url = this.assetUrl(b.asset);
      if (url) el.style.backgroundImage = `url("${url}")`;
      else if (b.asset) {
        el.style.backgroundImage = "";
        this.loadAsset(b.asset).then((u) => { if (u && this._bgSig === sig) el.style.backgroundImage = `url("${u}")`; });
      } else el.style.backgroundImage = "";
      requestAnimationFrame(() => { el.style.opacity = String(clamp(Number(b.opacity ?? 1), 0, 1)); });
    };
    if (!bg) { show(front, null); show(back, null); return; }
    show(back, bg);
    show(front, null);
    back.style.zIndex = "0";
    front.style.zIndex = "0";
    this.bgFront = back;
  }

  // ------------------------------------------------------------ page rendering

  renderPage(slide, step, fromSlide, { ms = 600 } = {}) {
    const visible = slide.elements.filter((el) => elementVisibleAt(el, step));
    const current = [...this.nodes.values()].map((n) => n.el);
    const plan = morphPlan(current, visible);
    this.page.style.setProperty("--ov-sl-ms", `${ms}ms`);
    for (const a of plan.leave) {
      const n = this.nodes.get(a.id);
      this.nodes.delete(a.id);
      if (!n) continue;
      n.node.dataset.state = "leave";
      n.node.style.pointerEvents = "none";
      setTimeout(() => { n.plot?.destroy(); n.node.remove(); }, ms + 60);
    }
    for (const [, b] of plan.keep) {
      const n = this.nodes.get(b.id);
      if (!n) continue;
      n.el = b;
      this.updateNode(n, b);
    }
    plan.enter.forEach((b, k) => {
      const n = this.createNode(b);
      this.nodes.set(b.id, n);
      n.node.dataset.state = "enter";
      n.node.style.setProperty("--ov-sl-delay", `${Math.min(k * 40, 240) + (fromSlide ? ms * 0.25 : 0)}ms`);
      this.page.append(n.node);
      requestAnimationFrame(() => requestAnimationFrame(() => { if (n.node.dataset.state === "enter") n.node.dataset.state = "in"; }));
    });
    // Keep the page's stacking order the slide's order.
    let z = 1;
    for (const el of visible) { const n = this.nodes.get(el.id); if (n) n.node.style.zIndex = String(el.z ?? z++); }
    if (this.selected && !this.nodes.has(this.selected)) this.select(null);
    else if (this.selected) this.select(this.selected);
  }

  clearElements() {
    for (const n of this.nodes.values()) { n.plot?.destroy(); n.node.remove(); }
    this.nodes.clear();
    this.page.replaceChildren();
  }

  createNode(el) {
    const node = h("div", { class: `ov-sl-el ov-sl-el--${el.kind}`, "data-id": el.id });
    const n = { el, node, plot: null, sig: "" };
    this.updateNode(n, el, { initial: true });
    return n;
  }

  /** Position and fill an element node (in page units). */
  updateNode(n, el, { initial = false } = {}) {
    const node = n.node;
    Object.assign(node.style, {
      left: `${el.x}px`, top: `${el.y}px`, width: `${el.w}px`, height: `${el.h}px`,
      transform: el.rot ? `rotate(${el.rot}deg)` : "",
      opacity: el.opacity != null && el.kind !== "image" ? String(el.opacity) : "",
    });
    node.dataset.panel = el.panel ? "true" : "false";
    node.classList.toggle("ov-sl-el--interactive", el.kind === "plot" || !!el.link || /<a\s/i.test(el.html || ""));
    const contentSig = JSON.stringify({ ...el, x: 0, y: 0, w: el.kind === "plot" ? el.w : 0, h: el.kind === "plot" ? el.h : 0 });
    if (!initial && contentSig === n.sig) return;
    n.sig = contentSig;
    if (el.kind === "text") this.fillText(n, el);
    else if (el.kind === "image") this.fillImage(n, el);
    else if (el.kind === "shape") this.fillShape(n, el);
    else if (el.kind === "plot") this.fillPlot(n, el);
    if (this.editing && this.selected === el.id) this.decorateSelection(node);
  }

  fillText(n, el) {
    const s = el.style || {};
    const box = n.node.querySelector(".ov-sl-text") || h("div", { class: "ov-sl-text" }, h("div", { class: "ov-sl-text-inner" }));
    const inner = box.firstChild;
    if (inner.getAttribute("contenteditable") !== "true") inner.innerHTML = sanitizeSlideHtml(el.html || "");
    Object.assign(box.style, {
      fontSize: s.size ? `${s.size}px` : "",
      color: s.color || "",
      fontWeight: s.weight ? String(s.weight) : "",
      fontStyle: s.italic ? "italic" : "",
      textAlign: s.align || "",
      fontFamily: FONTS[s.font] || s.font || "",
      lineHeight: s.lineHeight ? String(s.lineHeight) : "",
      letterSpacing: s.letterSpacing != null ? `${s.letterSpacing}em` : "",
      justifyContent: s.valign === "middle" ? "center" : s.valign === "bottom" ? "flex-end" : "flex-start",
      textShadow: s.shadow === false ? "none" : "",
    });
    if (!box.isConnected) n.node.replaceChildren(box);
  }

  fillImage(n, el) {
    const img = h("img", { class: "ov-sl-img", alt: el.alt || "", draggable: "false" });
    Object.assign(img.style, {
      objectFit: el.fit === "cover" ? "cover" : el.fit === "fill" ? "fill" : "contain",
      opacity: el.opacity != null ? String(el.opacity) : "",
    });
    const c = el.crop;
    if (c && [c.x, c.y, c.w, c.h].every(Number.isFinite)) {
      // The whole picture sits at the crop box; the element shows its own part.
      Object.assign(img.style, { position: "absolute", left: `${c.x}px`, top: `${c.y}px`, width: `${c.w}px`, height: `${c.h}px`, objectFit: "fill", maxWidth: "none" });
    }
    const url = this.assetUrl(el.asset || el.src);
    if (url) img.src = url;
    else this.loadAsset(el.asset).then((u) => { if (u) img.src = u; });
    const frame = h("div", { class: "ov-sl-imgframe", "data-clip": el.clip || "none" }, img);
    if (el.border) frame.style.boxShadow = `0 0 0 ${Number(el.border.width ?? 2)}px ${el.border.color || "rgba(255,255,255,0.8)"}`;
    n.node.replaceChildren(frame);
  }

  fillShape(n, el) {
    const NS = "http://www.w3.org/2000/svg";
    const s = document.createElementNS(NS, "svg");
    s.setAttribute("viewBox", `0 0 ${el.w} ${el.h}`);
    s.setAttribute("preserveAspectRatio", "none");
    s.setAttribute("class", "ov-sl-shape");
    const stroke = el.stroke || "rgba(255,255,255,0.85)";
    const sw = Number(el.strokeWidth ?? 3);
    const fill = el.fill || "none";
    const add = (tag, attrs) => { const e = document.createElementNS(NS, tag); for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, String(v)); s.append(e); return e; };
    const common = { stroke, "stroke-width": sw, fill, "vector-effect": "non-scaling-stroke" };
    if (el.dash) common["stroke-dasharray"] = Array.isArray(el.dash) ? el.dash.join(" ") : "10 8";
    const shape = el.shape || "rect";
    if (shape === "ellipse") add("ellipse", { cx: el.w / 2, cy: el.h / 2, rx: Math.max(0, el.w / 2 - sw / 2), ry: Math.max(0, el.h / 2 - sw / 2), ...common });
    else if (shape === "line" || shape === "arrow") {
      const [x1, y1, x2, y2] = Array.isArray(el.points) ? el.points : [0, el.h / 2, el.w, el.h / 2];
      add("line", { x1, y1, x2, y2, ...common, fill: "none" });
      if (shape === "arrow") {
        const ang = Math.atan2(y2 - y1, x2 - x1), L = Math.max(12, sw * 5);
        const p = (a) => `${x2 - L * Math.cos(ang + a)},${y2 - L * Math.sin(ang + a)}`;
        add("polygon", { points: `${x2},${y2} ${p(0.42)} ${p(-0.42)}`, fill: stroke, stroke: "none" });
      }
    } else add("rect", { x: sw / 2, y: sw / 2, width: Math.max(0, el.w - sw), height: Math.max(0, el.h - sw), rx: Number(el.radius ?? 0), ...common });
    n.node.replaceChildren(s);
  }

  fillPlot(n, el) {
    if (n.plot && n.plot.el.plot === el.plot) {
      n.plot.setElement(el);
      return;
    }
    n.plot?.destroy();
    try {
      n.plot = createSlidePlot(el, this.plotContext());
      n.node.replaceChildren(n.plot.node);
    } catch (err) {
      console.warn("Oviz slides: plot failed", el.id, err);
      n.node.replaceChildren(h("div", { class: "ov-sl-plot-error" }, `Plot unavailable (${el.plot})`));
    }
  }

  renderChrome() {
    const n = this.deck.slides.length;
    const slide = this.deck.slides[this.index];
    const steps = slideStepCount(slide);
    this.counter.textContent = `${this.index + 1} / ${n}${steps > 1 ? ` · ${this.step + 1}/${steps}` : ""}`;
    this.prevBtn.disabled = !previousPosition(this.deck.slides, this.index, this.step, { editing: this.editing });
    this.nextBtn.disabled = !nextPosition(this.deck.slides, this.index, this.step, { editing: this.editing });
    const fill = this.progress.firstChild;
    fill.style.width = `${((this.index + (this.step + 1) / steps) / n) * 100}%`;
    this.syncTimeReadout();
    this.syncPresenter();
  }

  syncTimeReadout() {
    if (!this.presenting || !this.deck) return;
    const slide = this.deck.slides[this.index];
    const show = !!slide?.showTime;
    this.timeTag.hidden = !show;
    if (!show) return;
    const t = this.viewer.timeline.time;
    this.timeTag.textContent = Math.abs(t) < 0.05 ? "Present day" : `${Math.abs(t).toFixed(Math.abs(t) < 10 ? 1 : 0)} Myr ago`;
  }

  toggleNotes(on = this.notesEl.hidden) {
    this.notesEl.hidden = !on;
    this.renderNotes();
  }

  renderNotes() {
    if (this.notesEl.hidden || !this.deck) return;
    const slide = this.deck.slides[this.index];
    const nextSlide = this.deck.slides[this.index + 1];
    clear(this.notesEl);
    this.notesEl.append(
      h("div", { class: "ov-sl-notes-head" }, h("b", null, `${this.index + 1}. ${slideLabel(slide, this.index)}`), h("span", { class: "ov-grow" }), nextSlide ? h("span", { class: "ov-faint" }, `Next: ${slideLabel(nextSlide, this.index + 1)}`) : null),
      h("div", { class: "ov-sl-notes-body" }, slide.notes || h("span", { class: "ov-faint" }, "No notes for this slide.")));
  }

  // ------------------------------------------------------------ overview

  toggleOverview(on = !this.overview || this.overview.hidden) {
    if (!on) {
      if (this.overview) this.overview.hidden = true;
      return;
    }
    if (!this.deck) return;
    if (!this.overview) {
      this.overview = h("div", { class: "ov-sl-overview", role: "dialog", "aria-label": "All slides" });
      this.ui.ui.append(this.overview);
      this.overview.addEventListener("click", (e) => { if (e.target === this.overview) this.toggleOverview(false); });
    }
    clear(this.overview);
    const grid = h("div", { class: "ov-sl-grid" });
    this.deck.slides.forEach((slide, i) => {
      const card = h("button", { class: "ov-sl-card", type: "button", "aria-current": i === this.index ? "true" : "false", "data-hidden": slide.hidden ? "true" : "false", onclick: () => { this.toggleOverview(false); if (!this.presenting) this.start(i); else this.go(i, 0); } },
        this.miniPage(slide),
        h("span", { class: "ov-sl-card-meta" }, h("b", null, String(i + 1)), h("span", null, slideLabel(slide, i))));
      grid.append(card);
    });
    this.overview.append(h("div", { class: "ov-sl-overview-head" }, h("b", null, this.deck.title || "Slides"), h("span", { class: "ov-grow" }), iconButton("close", "Close", () => this.toggleOverview(false))), grid);
    this.overview.hidden = false;
    requestAnimationFrame(() => grid.querySelector('[aria-current="true"]')?.scrollIntoView({ block: "center" }));
  }

  /** A small static rendering of a slide: its last 3D view and its page. */
  miniPage(slide) {
    const [W, H] = this.deck.size;
    const box = h("span", { class: "ov-sl-mini" });
    const thumb = this.thumbs.get(slide.id);
    if (thumb) box.style.backgroundImage = `url("${thumb}")`;
    const bg = slide.background;
    if (bg && (bg.asset || bg.color)) {
      const b = h("span", { class: "ov-sl-mini-bg" });
      if (bg.color) b.style.backgroundColor = bg.color;
      const u = this.assetUrl(bg.asset);
      if (u) b.style.backgroundImage = `url("${u}")`;
      box.append(b);
    }
    const inner = h("span", { class: "ov-sl-mini-page", style: { width: `${W}px`, height: `${H}px` } });
    for (const el of slide.elements) {
      if (!elementVisibleAt(el, slideStepCount(slide) - 1)) continue;
      const e = h("span", { class: `ov-sl-mini-el ov-sl-mini-el--${el.kind}`, style: { left: `${el.x}px`, top: `${el.y}px`, width: `${el.w}px`, height: `${el.h}px` } });
      if (el.kind === "text") {
        const s = el.style || {};
        e.innerHTML = sanitizeSlideHtml(el.html || "");
        Object.assign(e.style, { fontSize: `${s.size || 32}px`, color: s.color || "", fontWeight: String(s.weight || ""), textAlign: s.align || "", fontFamily: FONTS[s.font] || s.font || FONTS[this.deck.theme.font] || "" });
      } else if (el.kind === "image") {
        const u = this.assetUrl(el.asset || el.src);
        if (u) e.append(h("img", { src: u, alt: "", style: { objectFit: el.fit === "cover" ? "cover" : "contain", borderRadius: el.clip === "circle" ? "50%" : "" } }));
      } else if (el.kind === "plot") {
        e.append(h("span", { class: "ov-sl-mini-plot" }, el.options?.title || el.plot));
      }
      if (el.panel) e.dataset.panel = "true";
      inner.append(e);
    }
    box.append(inner);
    requestAnimationFrame(() => {
      const r = box.getBoundingClientRect();
      if (r.width) inner.style.transform = `scale(${r.width / W})`;
    });
    return box;
  }

  // ------------------------------------------------------------ keys & commands

  /**
   * Keys while the slides show. The shell calls this before its own keys
   * (even the fly keys, so S and E reach the slides); when nothing here
   * applies, the figure's keys work as usual.
   */
  handleKey(e) {
    if (!this.deck || !this.presenting) return false;
    const mod = e.metaKey || e.ctrlKey;
    const k = e.key;
    if (k === "Escape" && (this.ui.closeMenu({ refocus: true }) || this.ui.closeSheet())) return true;
    if (this.editing && this.handleEditKey(e)) return true;
    if (mod || e.altKey) return false;
    if (k === "h" || k === "H") { if (!e.repeat) this.openPresenter(); return true; }
    if (this.overview && !this.overview.hidden) {
      if (k === "Escape" || k === "g" || k === "G") { this.toggleOverview(false); return true; }
      return false;
    }
    if (this.editing) {
      // Editing keeps the fly keys for framing the view; E and S still work.
      if (k === "e" || k === "E") { this.setEditing(false); return true; }
      return false;
    }
    if (this.navKey(e)) return true;
    if (k === "Escape" || k === "p" || k === "P") { this.stop(); return true; }
    if (k === "g" || k === "G") { this.toggleOverview(true); return true; }
    if (k === "e" || k === "E") { this.setEditing(true); return true; }
    if (k === "n" || k === "N") { this.toggleNotes(); return true; }
    return false;
  }

  /**
   * Moving through the talk: next, previous, first, last, and a typed
   * slide number then Enter. The figure and the presenter window share it.
   */
  navKey(e) {
    const k = e.key;
    if (/^[0-9]$/.test(k)) {
      this._typed = `${this._typed || ""}${k}`.slice(-3);
      clearTimeout(this._typedTimer);
      this._typedTimer = setTimeout(() => { this._typed = ""; }, 1500);
      return true;
    }
    const act = slideNavAction(k);
    if (!act) return false;
    if (k === "Enter" && this._typed) {
      const n = Number(this._typed);
      this._typed = "";
      if (n >= 1 && n <= this.deck.slides.length) this.go(n - 1, 0);
      return true;
    }
    if (act === "next") { if (!e.repeat) this.next(); } else if (act === "previous") { if (!e.repeat) this.previous(); } else if (act === "first") this.go(0, 0);
    else this.go(this.deck.slides.length - 1, 0);
    return true;
  }

  /** Keys when the slides are not showing: P brings them back, H with the presenter view. */
  onKey(e) {
    if (!this.deck || this.presenting || e.metaKey || e.ctrlKey || e.altKey) return false;
    if (e.key === "p" || e.key === "P") { this.start(Math.max(0, this.index)); return true; }
    if (e.key === "h" || e.key === "H") { this.openPresenter(); return true; }
    return false;
  }

  commands() {
    if (!this.deck) return [{ title: "Make slides from this figure", icon: "present", keywords: "slides deck presentation new", run: () => this.newDeck() }];
    return [
      { title: this.presenting ? "Leave slides" : "Present slides", icon: "present", shortcut: "P", keywords: "slides deck presentation talk", run: () => (this.presenting ? this.stop() : this.start(Math.max(0, this.index))) },
      { title: "Presenter view", sub: "Notes, next slide and a timer in a second window", icon: "presenter", shortcut: "H", keywords: "presenter speaker notes second screen window display laptop timer next slide", run: () => this.openPresenter() },
      ...(this.presenter?.open ? [{ title: "Close presenter view", icon: "close", keywords: "presenter speaker window", run: () => this.presenter.close() }] : []),
      { title: "All slides", icon: "grid", shortcut: "G", keywords: "slides overview", run: () => this.toggleOverview(true) },
      { title: this.editing ? "Stop editing slides" : "Edit slides", icon: "pen", shortcut: "E", keywords: "slides edit", run: () => { if (!this.presenting) this.start(Math.max(0, this.index)); this.setEditing(!this.editing); } },
    ];
  }

  helpGroups() {
    if (!this.deck) return [];
    return [["Slides", [
      ["Next / previous", "→ ←"], ["Go to a slide (type its number)", "0–9 Enter"], ["All slides", "G"], ["Speaker notes", "N"],
      ["Presenter view (second window)", "H"], ["Edit slides", "E"], ["Leave / back to slides", "Esc P"],
    ]]];
  }

  // ------------------------------------------------------------ presenter view

  /** Open the presenter view (or bring it forward), showing the slides too. */
  openPresenter() {
    if (!this.deck || !this.deck.slides.length) {
      this.ui.toast("This figure has no slides yet · press E to make some");
      return false;
    }
    if (!this.presenter) this.presenter = new SlidesPresenter(this);
    const opening = !this.presenter.open && !!document.fullscreenElement;
    // The window opens first, while the key press or click still allows a pop-up.
    if (!this.presenter.show()) {
      this.ui.toast("The presenter view opens in a new window: allow pop-ups for this page, then press H again", { ms: 6000 });
      return false;
    }
    if (!this.presenting) this.start(Math.max(0, this.index));
    else this.syncPresenter();
    // Browsers end fullscreen when a page opens a window: tell the speaker, not the audience.
    if (opening) {
      const note = () => {
        document.removeEventListener("fullscreenchange", note);
        if (!document.fullscreenElement) this.presenter.flash("The figure left fullscreen: click it and press M", { ms: 9000, tone: "note" });
      };
      document.addEventListener("fullscreenchange", note);
      setTimeout(() => document.removeEventListener("fullscreenchange", note), 5000);
    }
    return true;
  }

  syncPresenter() {
    if (this.presenter?.open) this.presenter.render();
  }

  paletteItems() {
    if (!this.deck) return [];
    return this.deck.slides.map((s, i) => ({ title: slideLabel(s, i), sub: `Slide ${i + 1}`, icon: "present", hint: String(i + 1), run: () => (this.presenting ? this.go(i, 0) : this.start(i)) }));
  }

  /** Start an empty deck whose first slide is the current view. */
  newDeck() {
    this.deck = normalizeDeck({ format: DECK_FORMAT, version: DECK_VERSION, title: this.viewer.manifest.title || "Slides", slides: [] });
    this.base = this.base || captureState(this.viewer, this.sky);
    const st = captureState(this.viewer, this.sky);
    if (st.ext) delete st.ext.ui;
    this.deck.slides.push(normalizeSlide({ title: "Slide 1", state: st, elements: [{ kind: "text", x: 120, y: 80, w: 1200, h: 140, html: this.viewer.manifest.title || "Title", style: { size: 64, weight: 700 } }] }, this.deck.size));
    this.changed();
    this.start(0, { instant: true });
    this.setEditing(true);
  }

  // ------------------------------------------------------------ export & drafts

  exportManifest(m) {
    if (!this.deck) return;
    m.deck = this.deckJson();
  }

  deckJson() {
    return JSON.parse(JSON.stringify(this.deck));
  }

  changed({ index = null, keepStates = false } = {}) {
    this.dirty = true;
    this.deckRev++;
    if (!keepStates) this.invalidateStates(index);
    this.saveDraft();
    if (this.editing) { this.renderRail(); this.renderInspector(); }
    this.syncResume();
    this.syncPresenter();
  }

  saveDraft() {
    clearTimeout(this._draftTimer);
    this._draftTimer = setTimeout(() => this.flushDraft(), 400);
  }

  flushDraft() {
    clearTimeout(this._draftTimer);
    if (!this.dirty || !this.deck) return Promise.resolve();
    return writeDraft(this.draftKey, JSON.stringify({ savedAt: Date.now(), deck: this.deck })).then((ok) => {
      if (!ok && !this._draftWarned) {
        this._draftWarned = true;
        this.ui.toast(`Slide edits could not be autosaved in this browser: save the figure (${MOD === "⌘" ? "⌘" : "Ctrl"} S) to keep them`, { ms: 6000 });
      }
    });
  }

  async restoreDraft() {
    const raw = await readDraft(this.draftKey);
    if (!raw) return;
    try {
      const d = JSON.parse(raw);
      if (!isSlideDeck(d.deck)) return;
      const next = normalizeDeck(d.deck);
      if (JSON.stringify(next) === JSON.stringify(this.deck)) return;
      const backup = this.deck;
      this.deck = next;
      this.invalidateStates();
      this.dirty = true;
      this.deckRev++;
      if (this.presenting) this.go(clamp(this.index, 0, next.slides.length - 1), 0, { instant: true });
      else this.syncPresenter();
      this.ui.toast("Restored your unsaved slide edits from this browser", {
        ms: 6500,
        action: { label: "Discard", run: () => {
          this.deck = backup; this.invalidateStates(); this.dirty = false; this.deckRev++; deleteDraft(this.draftKey);
          if (this.presenting) this.go(clamp(this.index, 0, backup.slides.length - 1), 0, { instant: true });
          else this.syncPresenter();
        } },
      });
    } catch (_) { /* corrupt draft */ }
  }

  // ------------------------------------------------------------ editing

  buildEditor() {
    const btn = (ic, label, run, extra = {}) => h("button", { class: "ov-btn ov-btn--sm ov-btn--ghost", type: "button", onclick: run, "data-tip": label, ...extra }, icon(ic), h("span", { class: "ov-btn-label" }, label));
    this.editBar = h("div", { class: "ov-sl-editbar ov-glass", role: "toolbar", "aria-label": "Edit slides", hidden: true },
      btn("text", "Text", () => this.addElement("text")),
      btn("download", "Image", () => this.pickImage()),
      btn("box", "Shape", (e) => this.shapeMenu(e.currentTarget)),
      btn("chart", "Plot", (e) => this.plotMenu(e.currentTarget)),
      h("span", { class: "ov-toolbar-sep" }),
      btn("camera", "Use this view", () => this.captureView()),
      btn("globe", "Background", (e) => this.backgroundMenu(e.currentTarget)),
      btn("edit", "Notes", () => this.editNotes()),
      btn("play", "Transition", () => this.editTransition()),
      h("span", { class: "ov-toolbar-sep" }),
      iconButton("undo", `Undo  ${MOD}Z`, () => this.undo()),
      iconButton("redo", `Redo  ${MOD}⇧Z`, () => this.redo()),
      h("button", { class: "ov-btn ov-btn--sm ov-btn--primary", type: "button", onclick: () => this.setEditing(false) }, "Done"));
    this.rail = h("aside", { class: "ov-sl-rail ov-glass", "aria-label": "Slides", hidden: true });
    this.inspector = h("aside", { class: "ov-sl-inspector ov-glass", "aria-label": "Element", hidden: true });
    this.fileInput = h("input", { type: "file", accept: "image/*", hidden: true });
    this.fileInput.addEventListener("change", () => this.readImageFile(this.fileInput.files?.[0]));
    this.ui.ui.append(this.editBar, this.rail, this.inspector, this.fileInput);
  }

  setEditing(on) {
    if (on && !this.deck) { this.newDeck(); return; }
    if (on && !this.presenting) this.start(Math.max(0, this.index), { instant: true });
    this.editing = !!on;
    this.ui.root.dataset.slidesEdit = String(this.editing);
    this.editBar.hidden = !this.editing;
    this.rail.hidden = !this.editing;
    this.inspector.hidden = true;
    this.editBtn.setAttribute("aria-pressed", String(this.editing));
    this.layout();
    if (!this.editing) {
      this.select(null);
      this.finishTextEdit();
      // Back to how the slide presents (all its builds stay as authored).
      if (this.presenting) this.go(this.index, this.step, { instant: true });
    } else {
      this.renderRail();
      // Editing shows everything on the slide at once.
      const slide = this.deck.slides[this.index];
      if (slide) { this.step = slideStepCount(slide) - 1; this.renderPage(slide, this.step, null, { ms: 0 }); this.renderChrome(); }
    }
  }

  current() {
    return this.deck?.slides[this.index] || null;
  }

  element(id) {
    return this.current()?.elements.find((e) => e.id === id) || null;
  }

  pushUndo() {
    this.undoStack.push(JSON.stringify({ deck: this.deck, index: this.index, selected: this.selected }));
    if (this.undoStack.length > UNDO_LIMIT) this.undoStack.shift();
    this.redoStack = [];
  }

  restoreSnapshot(json) {
    const s = JSON.parse(json);
    this.deck = normalizeDeck(s.deck);
    this.invalidateStates();
    this.index = clamp(s.index, 0, this.deck.slides.length - 1);
    this.clearElements();
    const slide = this.current();
    if (slide) this.renderPage(slide, slideStepCount(slide) - 1, null, { ms: 0 });
    this.select(s.selected && this.element(s.selected) ? s.selected : null);
    this.changed({ keepStates: true });
    this.renderChrome();
  }

  undo() {
    const s = this.undoStack.pop();
    if (!s) return;
    this.redoStack.push(JSON.stringify({ deck: this.deck, index: this.index, selected: this.selected }));
    this.restoreSnapshot(s);
  }

  redo() {
    const s = this.redoStack.pop();
    if (!s) return;
    this.undoStack.push(JSON.stringify({ deck: this.deck, index: this.index, selected: this.selected }));
    this.restoreSnapshot(s);
  }

  /** Re-render the current slide's page after an edit (no transition). */
  refreshPage() {
    const slide = this.current();
    if (!slide) return;
    this.renderPage(slide, this.editing ? slideStepCount(slide) - 1 : this.step, null, { ms: 0 });
    this.renderChrome();
  }

  select(id) {
    this.selected = id;
    for (const n of this.nodes.values()) {
      const on = this.editing && n.el.id === id;
      n.node.dataset.selected = on ? "true" : "false";
      n.node.querySelectorAll(".ov-sl-handle").forEach((x) => x.remove());
      if (on) this.decorateSelection(n.node);
    }
    this.renderInspector();
  }

  decorateSelection(node) {
    if (node.querySelector(".ov-sl-handle")) return;
    for (const hd of HANDLES) node.append(h("span", { class: "ov-sl-handle", "data-handle": hd }));
  }

  bindPage() {
    // Elements: select, move, resize and (text) edit in place.
    this.page.addEventListener("pointerdown", (e) => {
      if (!this.editing || e.button !== 0) return;
      const node = e.target.closest?.(".ov-sl-el");
      if (!node) return;
      if (e.target.closest?.('[contenteditable="true"]')) return;
      const el = this.element(node.dataset.id);
      if (!el) return;
      e.preventDefault();
      e.stopPropagation();
      this.select(el.id);
      const handle = e.target.dataset?.handle || null;
      const start = { x: e.clientX, y: e.clientY, box: { x: el.x, y: el.y, w: el.w, h: el.h } };
      const snapshot = JSON.stringify({ deck: this.deck, index: this.index, selected: el.id });
      let moved = false;
      const s = this.fit?.scale || 1;
      const move = (ev) => {
        const dx = (ev.clientX - start.x) / s, dy = (ev.clientY - start.y) / s;
        if (!moved && Math.hypot(dx, dy) < 2) return;
        moved = true;
        const snap = (v) => (ev.altKey ? v : Math.round(v / 5) * 5);
        const b = { ...start.box };
        if (!handle) { b.x = snap(start.box.x + dx); b.y = snap(start.box.y + dy); }
        else {
          if (handle.includes("e")) b.w = Math.max(10, snap(start.box.w + dx));
          if (handle.includes("s")) b.h = Math.max(10, snap(start.box.h + dy));
          if (handle.includes("w")) { const w = Math.max(10, snap(start.box.w - dx)); b.x = start.box.x + start.box.w - w; b.w = w; }
          if (handle.includes("n")) { const hh = Math.max(10, snap(start.box.h - dy)); b.y = start.box.y + start.box.h - hh; b.h = hh; }
          if (ev.shiftKey && el.kind !== "text") {
            const k = start.box.w / start.box.h;
            if (handle === "e" || handle === "w") b.h = b.w / k; else b.w = b.h * k;
          }
        }
        Object.assign(el, b);
        const n = this.nodes.get(el.id);
        if (n) this.updateNode(n, el);
        this.renderInspector({ quiet: true });
      };
      const up = () => {
        window.removeEventListener("pointermove", move);
        window.removeEventListener("pointerup", up);
        window.removeEventListener("pointercancel", up);
        if (moved) {
          this.undoStack.push(snapshot);
          if (this.undoStack.length > UNDO_LIMIT) this.undoStack.shift();
          this.redoStack = [];
          this.changed({ keepStates: true });
        }
      };
      window.addEventListener("pointermove", move);
      window.addEventListener("pointerup", up);
      window.addEventListener("pointercancel", up);
    });
    this.page.addEventListener("dblclick", (e) => {
      if (!this.editing) return;
      const node = e.target.closest?.(".ov-sl-el--text");
      if (node) this.beginTextEdit(node.dataset.id);
    });
    // A click on empty space (the 3D view) clears the selection while editing.
    this.ui.root.addEventListener("pointerdown", (e) => {
      if (!this.editing || e.target.closest?.(".ov-sl-el, .ov-sl-editbar, .ov-sl-rail, .ov-sl-inspector, .ov-menu, .ov-sheet, .ov-sl-nav")) return;
      if (this.selected) this.select(null);
    }, true);
  }

  beginTextEdit(id) {
    const el = this.element(id);
    const n = this.nodes.get(id);
    if (!el || !n) return;
    const box = n.node.querySelector(".ov-sl-text-inner");
    if (!box) return;
    this.finishTextEdit();
    this.pushUndo();
    box.setAttribute("contenteditable", "true");
    box.spellcheck = true;
    n.node.dataset.editingText = "true";
    box.focus();
    const range = document.createRange();
    range.selectNodeContents(box);
    const sel = window.getSelection();
    sel.removeAllRanges();
    sel.addRange(range);
    this._textEdit = { id, box };
    const onKey = (e) => {
      e.stopPropagation();
      if (e.key === "Escape") { e.preventDefault(); box.blur(); }
      // Rich text basics.
      if ((e.metaKey || e.ctrlKey) && ["b", "i", "u"].includes(e.key.toLowerCase())) {
        e.preventDefault();
        document.execCommand({ b: "bold", i: "italic", u: "underline" }[e.key.toLowerCase()]);
      }
    };
    box.addEventListener("keydown", onKey);
    box.addEventListener("blur", () => { box.removeEventListener("keydown", onKey); this.finishTextEdit(); }, { once: true });
  }

  finishTextEdit() {
    const t = this._textEdit;
    if (!t) return;
    this._textEdit = null;
    const el = this.element(t.id);
    const n = this.nodes.get(t.id);
    t.box.setAttribute("contenteditable", "false");
    if (n) delete n.node.dataset.editingText;
    if (!el) return;
    const html = sanitizeSlideHtml(t.box.innerHTML);
    if (html !== el.html) {
      el.html = html;
      if (n) n.sig = "";
      this.changed({ keepStates: true });
    } else this.undoStack.pop();
  }

  handleEditKey(e) {
    const mod = e.metaKey || e.ctrlKey;
    const k = e.key;
    if (mod && (k === "z" || k === "Z")) { if (e.shiftKey) this.redo(); else this.undo(); return true; }
    if (mod && (k === "d" || k === "D") && this.selected) { this.duplicateElement(this.selected); return true; }
    if (mod) return false;
    const el = this.selected ? this.element(this.selected) : null;
    if (el && (k === "Delete" || k === "Backspace")) { this.removeElement(el.id); return true; }
    if (el && k.startsWith("Arrow")) {
      this.pushUndo();
      const d = e.shiftKey ? 10 : 1;
      if (k === "ArrowLeft") el.x -= d;
      if (k === "ArrowRight") el.x += d;
      if (k === "ArrowUp") el.y -= d;
      if (k === "ArrowDown") el.y += d;
      const n = this.nodes.get(el.id);
      if (n) this.updateNode(n, el);
      this.changed({ keepStates: true });
      return true;
    }
    if (el && k === "Enter" && el.kind === "text") { this.beginTextEdit(el.id); return true; }
    if (k === "Escape") {
      if (this.selected) { this.select(null); return true; }
      this.setEditing(false);
      return true;
    }
    return false;
  }

  addElement(kind, extra = {}) {
    const slide = this.current();
    if (!slide) return;
    this.pushUndo();
    const [W, H] = this.deck.size;
    const base = {
      text: { kind: "text", x: W * 0.1, y: H * 0.12, w: W * 0.5, h: 120, html: "Double-click to edit", style: { size: 44 } },
      shape: { kind: "shape", shape: "rect", x: W * 0.35, y: H * 0.3, w: 420, h: 260, stroke: "#ffffff", strokeWidth: 3 },
      image: { kind: "image", x: W * 0.3, y: H * 0.2, w: 640, h: 420, fit: "contain" },
      plot: { kind: "plot", x: 80, y: 120, w: 760, h: 520, panel: true },
    }[kind] || { kind, x: 100, y: 100, w: 400, h: 200 };
    const el = normalizeElement({ ...base, ...extra, id: slideUid(kind) }, this.deck.size);
    slide.elements.push(el);
    this.refreshPage();
    this.select(el.id);
    this.changed({ keepStates: true });
    if (kind === "text") setTimeout(() => this.beginTextEdit(el.id), 30);
  }

  duplicateElement(id) {
    const slide = this.current();
    const el = this.element(id);
    if (!slide || !el) return;
    this.pushUndo();
    const copy = { ...JSON.parse(JSON.stringify(el)), id: slideUid(el.kind), x: el.x + 20, y: el.y + 20 };
    slide.elements.push(copy);
    this.refreshPage();
    this.select(copy.id);
    this.changed({ keepStates: true });
  }

  removeElement(id) {
    const slide = this.current();
    if (!slide) return;
    const i = slide.elements.findIndex((e) => e.id === id);
    if (i < 0) return;
    this.pushUndo();
    slide.elements.splice(i, 1);
    this.select(null);
    this.refreshPage();
    this.changed({ keepStates: true });
  }

  reorderElement(id, dir) {
    const slide = this.current();
    const i = slide?.elements.findIndex((e) => e.id === id) ?? -1;
    if (i < 0) return;
    const j = dir === "front" ? slide.elements.length - 1 : dir === "back" ? 0 : clamp(i + dir, 0, slide.elements.length - 1);
    if (i === j) return;
    this.pushUndo();
    const [el] = slide.elements.splice(i, 1);
    slide.elements.splice(j, 0, el);
    this.refreshPage();
    this.changed({ keepStates: true });
  }

  pickImage() {
    this.fileInput.value = "";
    this.fileInput.click();
  }

  readImageFile(file) {
    if (!file) return;
    const reader = new FileReader();
    reader.onload = () => {
      const src = String(reader.result || "");
      const img = new Image();
      img.onload = () => {
        const id = slideUid("asset");
        this.deck.assets[id] = { src, mime: file.type, name: file.name, width: img.naturalWidth, height: img.naturalHeight };
        const [W, H] = this.deck.size;
        const k = Math.min((W * 0.5) / img.naturalWidth, (H * 0.6) / img.naturalHeight, 1);
        if (this._bgPick) {
          this._bgPick = false;
          this.pushUndo();
          this.current().background = { asset: id, fit: "cover", opacity: 1 };
          this.setBackground(this.current().background, { ms: 300 });
          this.changed({ keepStates: true });
          return;
        }
        this.addElement("image", { asset: id, w: Math.round(img.naturalWidth * k), h: Math.round(img.naturalHeight * k), alt: file.name });
      };
      img.src = src;
    };
    reader.readAsDataURL(file);
  }

  shapeMenu(anchor) {
    this.ui.menu(anchor, [
      { label: "Rectangle", icon: "box", run: () => this.addElement("shape", { shape: "rect" }) },
      { label: "Ellipse", icon: "bubble", run: () => this.addElement("shape", { shape: "ellipse" }) },
      { label: "Line", icon: "curve", run: () => this.addElement("shape", { shape: "line", h: 40 }) },
      { label: "Arrow", icon: "arrow", run: () => this.addElement("shape", { shape: "arrow", h: 40 }) },
    ], { title: "Add a shape", align: "left" });
  }

  plotMenu(anchor) {
    const items = [];
    for (const [key, d] of Object.entries(this.deck.data || {})) {
      const kind = d?.kind || (Array.isArray(d?.stars) ? "cmd" : Array.isArray(d?.bins) ? "imf" : d?.extentKpc ? "minimap" : "series");
      items.push({ label: d?.title || key, icon: "chart", run: () => this.addElement("plot", { plot: kind, data: key, options: { title: d?.title || "" , ...(d?.defaultOptions || {}) } }) });
    }
    if (!items.length) items.push({ label: "No plot data in this figure", icon: "info", run: () => {} });
    this.ui.menu(anchor, items, { title: "Add a plot", align: "left" });
  }

  backgroundMenu(anchor) {
    const slide = this.current();
    this.ui.menu(anchor, [
      { label: "Image…", icon: "download", run: () => { this._bgPick = true; this.pickImage(); } },
      { label: "Black", icon: "moon", run: () => { this.pushUndo(); slide.background = { color: "#000000", opacity: 1 }; this.setBackground(slide.background, { ms: 300 }); this.changed({ keepStates: true }); } },
      { label: "None (the 3D view)", icon: "cube", run: () => { this.pushUndo(); slide.background = null; this.setBackground(null, { ms: 300 }); this.changed({ keepStates: true }); } },
    ], { title: "Background", align: "left" });
  }

  /** Use the current 3D view (camera, time, layers, styles) for this slide. */
  captureView() {
    const slide = this.current();
    if (!slide) return;
    this.pushUndo();
    const st = captureState(this.viewer, this.sky);
    if (st.ext) delete st.ext.ui;
    if (this.step > 0 && slide.steps?.[this.step]) {
      // A build step keeps its own scene: store the full State on the step.
      slide.steps[this.step] = { ...slide.steps[this.step], scene: null };
    }
    slide.state = st;
    slide.scene = null;
    this.thumbs.delete(slide.id);
    this.changed({ index: this.index });
    this.captureThumb(slide);
    this.ui.toast(`Slide ${this.index + 1} now opens with this view`, { icon: icon("camera") });
  }

  editNotes() {
    const slide = this.current();
    if (!slide) return;
    const ta = h("textarea", { class: "ov-input ov-sl-notes-input", rows: "8" }, slide.notes || "");
    ta.addEventListener("keydown", (e) => e.stopPropagation());
    const save = h("button", { class: "ov-btn ov-btn--primary", type: "button", onclick: () => { this.pushUndo(); slide.notes = ta.value; this.changed({ keepStates: true }); this.renderNotes(); this.ui.closeSheet(); } }, "Save notes");
    this.ui.sheet(`Notes · slide ${this.index + 1}`, h("div", { class: "ov-dialog-grid" }, h("div", { class: "ov-note" }, "Shown with N while presenting."), ta, h("div", null, save)));
    setTimeout(() => ta.focus(), 30);
  }

  editTransition() {
    const slide = this.current();
    if (!slide) return;
    const def = this.deck.defaultTransition;
    const input = h("input", { class: "ov-input", type: "number", min: "0", max: "20", step: "0.1", value: ((slide.transition?.duration_ms ?? def.duration_ms) / 1000).toFixed(1) });
    input.addEventListener("keydown", (e) => e.stopPropagation());
    const save = h("button", { class: "ov-btn ov-btn--primary", type: "button", onclick: () => {
      const s = clamp(Number(input.value) || 0, 0, 20);
      this.pushUndo();
      slide.transition = { duration_ms: Math.round(s * 1000), easing: slide.transition?.easing || def.easing };
      this.changed({ keepStates: true });
      this.ui.closeSheet();
    } }, "Save");
    this.ui.sheet(`Transition into slide ${this.index + 1}`, h("div", { class: "ov-dialog-grid" },
      h("div", { class: "ov-note" }, "How long the camera, time and layers take to reach this slide (seconds)."), input, h("div", null, save)));
  }

  // ---- slide list

  renderRail() {
    if (!this.editing || !this.deck) return;
    clear(this.rail);
    const list = h("div", { class: "ov-sl-rail-list", role: "list" });
    this.deck.slides.forEach((slide, i) => {
      const item = h("div", { class: "ov-sl-rail-item", role: "listitem", draggable: "true", "data-active": String(i === this.index), "data-hidden": slide.hidden ? "true" : "false" },
        h("span", { class: "ov-sl-rail-num" }, String(i + 1)),
        this.miniPage(slide),
        h("span", { class: "ov-sl-rail-name" }, slideLabel(slide, i)));
      item.addEventListener("click", () => this.go(i, 0));
      item.addEventListener("contextmenu", (e) => { e.preventDefault(); this.slideMenu(item, i); });
      item.addEventListener("dragstart", (e) => { e.dataTransfer.setData("text/oviz-slide", String(i)); item.dataset.dragging = "true"; });
      item.addEventListener("dragend", () => { item.dataset.dragging = "false"; });
      item.addEventListener("dragover", (e) => { e.preventDefault(); item.dataset.over = "true"; });
      item.addEventListener("dragleave", () => { item.dataset.over = "false"; });
      item.addEventListener("drop", (e) => {
        e.preventDefault();
        item.dataset.over = "false";
        const from = Number(e.dataTransfer.getData("text/oviz-slide"));
        if (Number.isInteger(from) && from !== i) this.moveSlide(from, i);
      });
      list.append(item);
    });
    const head = h("div", { class: "ov-sl-rail-head" }, h("b", null, `${this.deck.slides.length} slides`), h("span", { class: "ov-grow" }),
      iconButton("plus", "New slide (this view)", () => this.addSlide()),
      iconButton("copy", "Duplicate slide", () => this.duplicateSlide(this.index)),
      iconButton("more", "Slide options", (e) => this.slideMenu(e.currentTarget, this.index)));
    this.rail.append(head, list);
    requestAnimationFrame(() => list.querySelector('[data-active="true"]')?.scrollIntoView({ block: "nearest" }));
  }

  slideMenu(anchor, i) {
    const slide = this.deck.slides[i];
    this.ui.menu(anchor, [
      { label: "Duplicate", icon: "copy", run: () => this.duplicateSlide(i) },
      { label: slide.hidden ? "Show in the talk" : "Skip in the talk", icon: slide.hidden ? "eye" : "eyeOff", run: () => { this.pushUndo(); slide.hidden = !slide.hidden; this.changed({ keepStates: true }); } },
      { label: "Rename…", icon: "edit", run: () => this.renameSlide(i) },
      ...(i > 0 ? [{ label: "Move earlier", icon: "stepBack", run: () => this.moveSlide(i, i - 1) }] : []),
      ...(i < this.deck.slides.length - 1 ? [{ label: "Move later", icon: "stepFwd", run: () => this.moveSlide(i, i + 1) }] : []),
      "-",
      { label: "Delete slide", icon: "trash", run: () => this.removeSlide(i) },
    ], { title: `Slide ${i + 1}`, align: "left" });
  }

  renameSlide(i) {
    const slide = this.deck.slides[i];
    const input = h("input", { class: "ov-input", value: slide.title || slideLabel(slide, i) });
    input.addEventListener("keydown", (e) => { e.stopPropagation(); if (e.key === "Enter") save.click(); });
    const save = h("button", { class: "ov-btn ov-btn--primary", type: "button", onclick: () => { this.pushUndo(); slide.title = input.value.trim(); this.changed({ keepStates: true }); this.ui.closeSheet(); } }, "Rename");
    this.ui.sheet(`Slide ${i + 1}`, h("div", { class: "ov-dialog-grid" }, input, h("div", null, save)));
    setTimeout(() => input.select(), 30);
  }

  addSlide() {
    this.pushUndo();
    const st = captureState(this.viewer, this.sky);
    if (st.ext) delete st.ext.ui;
    const slide = normalizeSlide({ title: "", state: st, elements: [{ kind: "text", x: 96, y: 60, w: 1400, h: 110, html: "New slide", style: { size: 56, weight: 700 } }] }, this.deck.size);
    this.deck.slides.splice(this.index + 1, 0, slide);
    this.invalidateStates();
    this.changed();
    this.go(this.index + 1, 0, { instant: true });
  }

  duplicateSlide(i) {
    const src = this.deck.slides[i];
    if (!src) return;
    this.pushUndo();
    const copy = JSON.parse(JSON.stringify(src));
    copy.id = slideUid("slide");
    copy.title = src.title ? `${src.title} (copy)` : "";
    // A copy that only patched the opening view keeps the same view.
    if (!copy.state) copy.state = this.stateFor(i, 0);
    copy.scene = null;
    this.deck.slides.splice(i + 1, 0, normalizeSlide(copy, this.deck.size));
    this.invalidateStates();
    this.changed();
    this.go(i + 1, 0, { instant: true });
  }

  moveSlide(from, to) {
    const slides = this.deck.slides;
    if (!slides[from] || to < 0 || to >= slides.length) return;
    this.pushUndo();
    const cur = slides[this.index];
    const [s] = slides.splice(from, 1);
    slides.splice(to, 0, s);
    this.index = slides.indexOf(cur);
    this.invalidateStates();
    this.changed();
    this.renderChrome();
  }

  removeSlide(i) {
    if (this.deck.slides.length <= 1) { this.ui.toast("A deck keeps at least one slide"); return; }
    this.pushUndo();
    this.deck.slides.splice(i, 1);
    this.invalidateStates();
    this.changed();
    this.go(clamp(i, 0, this.deck.slides.length - 1), 0, { instant: true });
    this.ui.toast(`Deleted slide ${i + 1}`, { action: { label: "Undo", run: () => this.undo() } });
  }

  // ---- element inspector

  renderInspector({ quiet = false } = {}) {
    const el = this.editing && this.selected ? this.element(this.selected) : null;
    this.inspector.hidden = !el;
    if (!el) return;
    if (quiet && this._inspectFor === el.id && this._boxInputs) {
      for (const k of ["x", "y", "w", "h"]) if (document.activeElement !== this._boxInputs[k]) this._boxInputs[k].value = String(Math.round(el[k]));
      return;
    }
    this._inspectFor = el.id;
    clear(this.inspector);
    const commit = (fn) => { this.pushUndo(); fn(); const n = this.nodes.get(el.id); if (n) { n.sig = ""; this.updateNode(n, el); } this.changed({ keepStates: true }); };
    const row = (label, ...ctl) => h("label", { class: "ov-sl-row" }, h("span", null, label), ...ctl);
    const numIn = (val, onSet, attrs = {}) => {
      const i = h("input", { class: "ov-input", type: "number", value: String(Math.round(val * 100) / 100), ...attrs });
      i.addEventListener("keydown", (e) => e.stopPropagation());
      i.addEventListener("change", () => { const x = Number(i.value); if (Number.isFinite(x)) commit(() => onSet(x)); });
      return i;
    };
    const colorIn = (val, onSet) => {
      const i = h("input", { class: "ov-sl-color", type: "color", value: toHex(val) || "#ffffff" });
      i.addEventListener("change", () => commit(() => onSet(i.value)));
      return i;
    };
    const sel = (val, options, onSet) => {
      const s = h("select", { class: "ov-input" }, ...options.map(([v, l]) => h("option", { value: v, selected: String(v) === String(val) ? true : null }, l)));
      s.addEventListener("change", () => commit(() => onSet(s.value)));
      s.addEventListener("keydown", (e) => e.stopPropagation());
      return s;
    };
    const check = (val, onSet) => {
      const c = h("input", { type: "checkbox", checked: val ? true : null });
      c.addEventListener("change", () => commit(() => onSet(c.checked)));
      return c;
    };
    this._boxInputs = {};
    const box = h("div", { class: "ov-sl-boxrow" });
    for (const k of ["x", "y", "w", "h"]) {
      const i = numIn(el[k], (x) => { el[k] = k === "w" || k === "h" ? Math.max(10, x) : x; });
      this._boxInputs[k] = i;
      box.append(h("label", null, h("span", null, k.toUpperCase()), i));
    }
    const kindName = { text: "Text", image: "Image", shape: "Shape", plot: `Plot · ${el.plot || ""}` }[el.kind];
    this.inspector.append(h("div", { class: "ov-sl-inspector-head" }, h("b", null, kindName), h("span", { class: "ov-grow" }),
      iconButton("copy", `Duplicate  ${MOD}D`, () => this.duplicateElement(el.id)),
      iconButton("trash", "Delete  ⌫", () => this.removeElement(el.id))), box);
    const s = el.style || (el.style = {});
    if (el.kind === "text") {
      this.inspector.append(
        row("Size", numIn(s.size || this.deck.theme.fontSize || 32, (x) => { s.size = clamp(x, 6, 400); })),
        row("Colour", colorIn(s.color || this.deck.theme.color, (x) => { s.color = x; })),
        row("Font", sel(s.font || "", [["", "Deck font"], ["sans", "Sans"], ["mono", "Mono"], ["serif", "Serif"]], (x) => { if (x) s.font = x; else delete s.font; })),
        row("Align", sel(s.align || "left", [["left", "Left"], ["center", "Centre"], ["right", "Right"]], (x) => { s.align = x; })),
        row("Vertical", sel(s.valign || "top", [["top", "Top"], ["middle", "Middle"], ["bottom", "Bottom"]], (x) => { s.valign = x; })),
        row("Bold", check(Number(s.weight) >= 600, (x) => { s.weight = x ? 700 : 400; })),
        row("Panel", check(!!el.panel, (x) => { el.panel = x; })),
        h("button", { class: "ov-btn ov-btn--sm", type: "button", onclick: () => this.beginTextEdit(el.id) }, icon("edit"), "Edit text"));
    } else if (el.kind === "image") {
      this.inspector.append(
        row("Fit", sel(el.fit || "contain", [["contain", "Contain"], ["cover", "Cover"], ["fill", "Stretch"]], (x) => { el.fit = x; })),
        row("Shape", sel(el.clip || "none", [["none", "Rectangle"], ["round", "Rounded"], ["circle", "Circle"]], (x) => { el.clip = x; })),
        row("Opacity", numIn(el.opacity ?? 1, (x) => { el.opacity = clamp(x, 0, 1); }, { step: "0.05", min: "0", max: "1" })),
        row("Border", check(!!el.border, (x) => { el.border = x ? { color: "rgba(255,255,255,0.85)", width: 3 } : null; })));
    } else if (el.kind === "shape") {
      this.inspector.append(
        row("Shape", sel(el.shape || "rect", [["rect", "Rectangle"], ["ellipse", "Ellipse"], ["line", "Line"], ["arrow", "Arrow"]], (x) => { el.shape = x; })),
        row("Stroke", colorIn(el.stroke || "#ffffff", (x) => { el.stroke = x; })),
        row("Width", numIn(el.strokeWidth ?? 3, (x) => { el.strokeWidth = clamp(x, 0, 40); })),
        row("Fill", check(!!el.fill && el.fill !== "none", (x) => { el.fill = x ? "rgba(255,255,255,0.12)" : "none"; })),
        row("Dashed", check(!!el.dash, (x) => { el.dash = x ? [10, 8] : null; })));
    } else if (el.kind === "plot") {
      const o = el.options || (el.options = {});
      const title = h("input", { class: "ov-input", value: o.title || "" });
      title.addEventListener("keydown", (e) => e.stopPropagation());
      title.addEventListener("change", () => commit(() => { o.title = title.value; }));
      this.inspector.append(row("Title", title), row("Panel", check(!!el.panel, (x) => { el.panel = x; })));
      if (el.plot === "imf") {
        for (const [k, l] of [["dots", "Stars as dots"], ["line", "Power law"], ["lifetimes", "Lifetimes"]]) this.inspector.append(row(l, check(!!o[k], (x) => { o[k] = x; })));
        this.inspector.append(row("Bars", sel(o.bars || "outline", [["outline", "Outlined"], ["fill", "Filled"]], (x) => { o.bars = x; })));
      }
      if (el.plot === "series") this.inspector.append(row("Time cursor", check(o.cursor !== false, (x) => { o.cursor = x; })), row("Drag scrubs time", check(o.scrub !== false, (x) => { o.scrub = x; })));
    }
    const builds = slideStepCount(this.current());
    this.inspector.append(
      row("Appears on", numIn((el.build || 0) + 1, (x) => { el.build = clamp(Math.round(x) - 1, 0, 30); }, { min: "1", step: "1" }), h("span", { class: "ov-faint" }, `of ${builds}`)),
      h("div", { class: "ov-sl-order" },
        h("button", { class: "ov-btn ov-btn--sm ov-btn--ghost", type: "button", onclick: () => this.reorderElement(el.id, "front") }, "To front"),
        h("button", { class: "ov-btn ov-btn--sm ov-btn--ghost", type: "button", onclick: () => this.reorderElement(el.id, "back") }, "To back")));
  }

  // ------------------------------------------------------------ public API

  api() {
    return {
      get available() { return !!this._p.deck; },
      _p: this,
      list: () => (this.deck?.slides || []).map((s, i) => ({ index: i + 1, id: s.id, title: slideLabel(s, i), steps: slideStepCount(s), hidden: s.hidden })),
      current: () => (this.deck && this.index >= 0 ? { index: this.index + 1, step: this.step, id: this.deck.slides[this.index]?.id, presenting: this.presenting, editing: this.editing } : null),
      goTo: (target, step = 0, opts = {}) => {
        if (!this.deck) return Promise.resolve();
        const i = typeof target === "number" ? target - 1 : this.deck.slides.findIndex((s) => s.id === target || s.title === target);
        if (i < 0 || i >= this.deck.slides.length) return Promise.resolve();
        if (!this.presenting) { this.start(i, opts); return Promise.resolve(); }
        return this.go(i, step, opts);
      },
      next: () => this.next(),
      previous: () => this.previous(),
      start: (n = 1, opts) => this.start(Math.max(0, n - 1), opts),
      stop: () => this.stop(),
      edit: (on = true) => this.setEditing(on),
      undo: () => this.undo(),
      redo: () => this.redo(),
      overview: (on = true) => this.toggleOverview(on),
      /** Open (true) or close (false) the presenter view; true when it is open. */
      presenter: (on = true) => {
        if (on) return this.openPresenter();
        this.presenter?.close();
        return false;
      },
      deck: () => (this.deck ? this.deckJson() : null),
      setDeck: (json) => {
        if (!isSlideDeck(json)) return false;
        this.deck = normalizeDeck(json);
        this.invalidateStates();
        this.changed();
        if (this.presenting) this.go(clamp(this.index, 0, this.deck.slides.length - 1), 0, { instant: true });
        return true;
      },
    };
  }
}

function toHex(c) {
  if (!c) return null;
  const s = String(c).trim();
  if (/^#[0-9a-f]{6}$/i.test(s)) return s;
  if (/^#[0-9a-f]{3}$/i.test(s)) return `#${s[1]}${s[1]}${s[2]}${s[2]}${s[3]}${s[3]}`;
  const m = s.match(/rgba?\(\s*(\d+)[ ,]+(\d+)[ ,]+(\d+)/i);
  if (m) return `#${[m[1], m[2], m[3]].map((x) => Number(x).toString(16).padStart(2, "0")).join("")}`;
  return null;
}
