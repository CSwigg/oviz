// Text mode (Shift+T): titles, captions and notes over the figure.
//
// Words sit over the 3D view, pinned to the screen (the default) or to a
// place in the scene. Each saved view keeps the text it shows, so a talk is
// a list of views: presenting them (P) flies the camera and moves the words
// with it. Boxes that keep their id between views glide; the rest fade.
// What you write on a view is that view's (the Story plugin keeps it); a new
// view (N) starts without it, except boxes kept on new views.
//
// In text mode: the bar at the top adds a title, text or a caption and fades
// the scene behind the view's words, and a double-click on the view adds
// text there. Drag a box to move it (it snaps to the centre lines, margins
// and other boxes; Alt drags freely), pull its sides to change the width,
// and double-click it to type. Shift-click selects several. The small bar by
// the selected box sets the style, size, bold, italics, colour, alignment
// (of the words, and of boxes to the view or each other), lists, a glass
// panel, keeping it on new views, and whether it is pinned in 3D.
// The model (layout, anchors, transitions) is text-model.js.

import { h, icon, iconButton, MOD } from "./dom.js";
import { slider } from "./controls.js";
import { sanitizeSlideHtml } from "./slides-model.js";
import { resolveAnnotPoint } from "./annotate-model.js";
import { cloneJson } from "../app/state.js";
import { rafThrottle } from "../core/emitter.js";
import {
  TEXT_PRESETS, TEXT_COLORS, TEXT_FADE_MAX, emptyText, normalizeText, newTextItem, applyPreset, textScale, screenBox, pinnedBox,
  anchorFromRect, rectToAnchor, snapRect, alignBoxes, distributeBoxes, textTransitionPlan, lerpTextItem, swapOpacity, fadeIn, fadeOut, textPlain,
} from "./text-model.js";

const FONTS = { sans: "var(--ov-font)", serif: '"Iowan Old Style", "Palatino Linotype", Georgia, serif', mono: "var(--ov-mono)" };
const SIZES = [12, 14, 16, 18, 20, 22, 24, 28, 32, 36, 40, 44, 52, 60, 64, 72, 84, 96, 120, 144];
const HISTORY = 120;
// Where a 3D box starts relative to its point (reference px).
const PIN_OFFSET = { dx: 14, dy: -10 };

export class TextPlugin {
  constructor() {
    this.name = "text";
    this.active = false;
    this.doc = emptyText();
    // The selected box (the small bar is its) and any others selected with it (Shift-click).
    this.sel = null;
    this.also = new Set();
    this.editingId = null;
    this.history = [];
    this.future = [];
    this.nodes = new Map();
    // While a saved view's transition runs: the items in between, as [{key, item, opacity, dy}], and the fade.
    this.frameView = null;
    this.frameFade = null;
  }

  // ------------------------------------------------------------ setup

  attach(ui) {
    this.ui = ui;
    ui.text = this;
    const v = (this.viewer = ui.viewer);
    this.doc = normalizeText(v.manifest.text);
    v.stateExtensions.set("text", {
      capture: () => cloneJson(this.doc),
      // A view saved before text existed leaves the words as they are.
      apply: (d) => {
        this.frameView = null;
        this.frameFade = null;
        // Each view has its own undo: what was done on another never comes back here.
        this.history = [];
        this.future = [];
        if (d && typeof d === "object") this.setDoc(normalizeText(d), { history: false });
        else this.render();
      },
      transition: (a, b) => this.transition(a, b),
    });
    const host = v.container || v.canvas.parentElement;
    // Under the words: the scene fades behind a view's words as far as the view says.
    this.fadeEl = h("div", { class: "ov-text-fade", "aria-hidden": "true", hidden: true });
    this.layer = h("div", { class: "ov-text-layer" });
    this.guideX = h("div", { class: "ov-text-guide", "data-axis": "x", hidden: true });
    this.guideY = h("div", { class: "ov-text-guide", "data-axis": "y", hidden: true });
    this.layer.append(this.guideX, this.guideY);
    host.append(this.fadeEl, this.layer);
    this.buildBar();
    this.buildFormatBar();
    this.button = iconButton("text", "Text", () => this.setActive(!this.active), { cls: "ov-text-btn", shortcut: "⇧T" });
    this.button.setAttribute("aria-pressed", "false");
    ui.addToolbarButton?.(this.button);
    this.bindPointer(host);
    const relayout = rafThrottle(() => this.layout());
    window.addEventListener("resize", relayout);
    v.on("padding", relayout);
    // Captions keep clear of the bar at the bottom, which changes when presenting or hiding the interface.
    new MutationObserver(relayout).observe(ui.root, { attributes: true, attributeFilter: ["data-presenting", "data-zen", "style"] });
    v.renderer.overlays.push({ update: () => this.placePinned() });
    this.render();
  }

  afterBoot() {
    // The saved views plugin attaches after this one: only now is it known whether the figure is present-only.
    this.button.hidden = !this.editable;
  }

  get story() {
    return this.ui.plugins.find((p) => p.name === "states");
  }

  /** Present-only figures show their text but do not edit it. */
  get editable() {
    return !this.story?.readOnly;
  }

  buildBar() {
    const add = (preset, label) => h("button", { class: "ov-btn ov-btn--sm ov-btn--ghost", type: "button", "data-tip": `Add ${label.toLowerCase()}`, onclick: () => this.add(preset) }, icon("plus"), label);
    this.undoBtn = iconButton("undo", "Undo", () => this.undo(), { shortcut: `${MOD}Z` });
    this.redoBtn = iconButton("redo", "Redo", () => this.redo(), { shortcut: `⇧${MOD}Z` });
    this.fadeBtn = iconButton("fade", "Fade the scene behind the words", (e) => this.fadeMenu(e.currentTarget));
    this.bar = h("div", { class: "ov-text-bar ov-glass", role: "toolbar", "aria-label": "Text", hidden: true },
      add("title", "Title"), add("body", "Text"), add("caption", "Caption"),
      h("span", { class: "ov-annot-sep" }), this.fadeBtn,
      h("span", { class: "ov-annot-sep" }), this.undoBtn, this.redoBtn, h("span", { class: "ov-annot-sep" }),
      h("button", { class: "ov-annot-done", type: "button", onclick: () => this.setActive(false) }, "Done"));
    this.hintRow = h("div", { class: "ov-text-hint", hidden: true, "aria-live": "polite" });
    this.ui.ui.append(this.bar, this.hintRow);
    this.syncHint();
  }

  /** The hint under the bar says where the words go: into the view you are on, or the next one you save. */
  syncHint() {
    if (!this.hintRow) return;
    const s = this.story;
    const it = s?.current;
    const n = it ? s.project.items.indexOf(it) + 1 : 0;
    this.hintRow.textContent = n
      ? `Writing on view ${n} · double-click to add text · drag to move · N starts a new view`
      : "Double-click the view to add text · drag to move · N saves a view with these words";
  }

  /** How far the scene fades behind the words (the view's, or the figure's off any view). */
  fadeMenu(anchor) {
    let pushed = false;
    const set = (pct) => {
      // One undo step for the whole drag.
      if (!pushed) { this.pushHistory(); pushed = true; }
      const f = Math.min(TEXT_FADE_MAX, Math.max(0, pct / 100));
      if (f > 0.001) this.doc.fade = Math.round(f * 100) / 100;
      else delete this.doc.fade;
      this.changed();
    };
    const body = h("div", { class: "ov-pop-body" },
      slider({ label: "Fade the scene", min: 0, max: TEXT_FADE_MAX * 100, step: 5, value: Math.round((this.doc.fade || 0) * 100), format: (x) => (x > 0.5 ? `${Math.round(x)}%` : "Off"), onInput: set, onChange: set }),
      h("div", { class: "ov-note" }, this.story?.current ? "Behind this view's words. A new view starts without it." : "Behind the words on the figure."));
    this.ui.menu(anchor, [{ body }], { title: "Fade", align: "center", cls: "ov-text-fade-menu" });
  }

  /** The scene fades behind the words: the document's fade, or a transition's in-between. */
  paintFade() {
    const f = this.frameFade ?? this.doc.fade ?? 0;
    this.fadeEl.hidden = !(f > 0.001);
    this.fadeEl.style.opacity = String(Math.round(f * 1000) / 1000);
    this.fadeBtn?.setAttribute("aria-pressed", String((this.doc.fade || 0) > 0));
  }

  /** The small bar by the selected box. Its buttons keep the focus, so typing carries on. */
  buildFormatBar() {
    const keep = { onmousedown: (e) => e.preventDefault() };
    const btn = (content, label, run, cls = "") => h("button", { class: `ov-ibtn ov-text-fmt-btn ${cls}`, type: "button", "aria-label": label, "data-tip": label, onclick: run, ...keep }, content);
    this.presetBtns = new Map();
    const presets = h("div", { class: "ov-text-presets", role: "radiogroup", "aria-label": "Style" });
    for (const [id, p] of Object.entries(TEXT_PRESETS)) {
      const b = h("button", { class: "ov-text-preset", type: "button", role: "radio", onclick: () => this.restyleAll((it) => applyPreset(it, id)), ...keep }, p.label);
      this.presetBtns.set(id, b);
      presets.append(b);
    }
    // What the selected box has, every selected box gets (one undo step).
    const toggleStyle = (key, on, off) => {
      const it = this.item(this.sel);
      if (!it) return;
      const to = it.style[key] === on ? off : on;
      this.restyleAll((x) => ({ ...x, style: { ...x.style, [key]: to } }));
    };
    this.boldBtn = btn(h("b", null, "B"), `Bold  ${MOD}B`, () => this.format("bold"));
    this.italicBtn = btn(h("i", null, "I"), `Italic  ${MOD}I`, () => this.format("italic"));
    this.underlineBtn = btn(h("u", null, "U"), `Underline  ${MOD}U (while typing)`, () => this.format("underline"));
    this.colorDot = h("span", { class: "ov-text-colordot" });
    this.colorBtn = btn(this.colorDot, "Colour", () => this.showRow(this.swatches.hidden ? "swatches" : null));
    this.alignBtn = btn(icon("alignLeft"), "Align", () => this.showRow(this.aligns.hidden ? "aligns" : null));
    this.listBtn = btn(icon("list"), "Bulleted list", () => this.format("insertUnorderedList"));
    this.panelBtn = btn(icon("panel"), "Glass panel behind the text", () => toggleStyle("panel", true, false));
    this.keepBtn = btn(icon("keep"), "Keep on new views", () => this.toggleKeep());
    this.pinBtn = btn(icon("cube"), "Pin to a place in 3D", () => this.togglePin());
    this.fontBtn = btn(h("span", { class: "ov-text-font-glyph" }, "Aa"), "Font", () => {
      const it = this.item(this.sel);
      if (it) toggleStyle("font", { sans: "serif", serif: "mono", mono: "sans" }[it.style.font], it.style.font);
    });
    const custom = h("input", { class: "ov-text-custom-color", type: "color", "aria-label": "Custom colour", value: "#ffffff" });
    custom.addEventListener("input", () => this.setColor(custom.value));
    this.swatches = h("div", { class: "ov-text-swatches", hidden: true },
      ...TEXT_COLORS.map((c) => h("button", { class: "ov-text-swatch", type: "button", "aria-label": `Colour ${c}`, style: { background: c }, onclick: () => this.setColor(c), ...keep })),
      custom);
    // Alignment: of the words in their box, then of boxes (to the view, or to each other), then even spacing.
    this.wordAlignBtns = new Map(["left", "center", "right"].map((a) => [a, btn(icon({ left: "alignLeft", center: "alignCenter", right: "alignRight" }[a]), `Words ${a === "center" ? "centred" : `to the ${a}`}`, () => this.restyleAll((x) => ({ ...x, style: { ...x.style, align: a } })))]));
    this.boxAlignBtns = new Map([["l", "boxLeft"], ["c", "boxCenter"], ["r", "boxRight"], ["t", "boxTop"], ["m", "boxMiddle"], ["b", "boxBottom"]]
      .map(([edge, ic]) => [edge, btn(icon(ic), "", () => this.alignSelected(edge))]));
    this.spreadBtns = [btn(icon("spreadX"), "Space evenly across", () => this.spreadSelected("x")), btn(icon("spreadY"), "Space evenly down", () => this.spreadSelected("y"))];
    this.spreadSep = h("span", { class: "ov-annot-sep" });
    this.aligns = h("div", { class: "ov-text-aligns", role: "group", "aria-label": "Alignment", hidden: true },
      ...this.wordAlignBtns.values(), h("span", { class: "ov-annot-sep" }), ...this.boxAlignBtns.values(), this.spreadSep, ...this.spreadBtns);
    this.fmt = h("div", { class: "ov-text-fmt ov-glass", role: "toolbar", "aria-label": "Text style", hidden: true },
      h("div", { class: "ov-text-fmt-row" },
        presets, h("span", { class: "ov-annot-sep" }),
        btn(h("span", { class: "ov-text-a ov-text-a--small" }, "A"), "Smaller", () => this.resize(-1)),
        btn(h("span", { class: "ov-text-a" }, "A"), "Larger", () => this.resize(1)),
        h("span", { class: "ov-annot-sep" }), this.boldBtn, this.italicBtn, this.underlineBtn, this.colorBtn, this.fontBtn,
        h("span", { class: "ov-annot-sep" }), this.alignBtn, this.listBtn, this.panelBtn, this.keepBtn, this.pinBtn,
        h("span", { class: "ov-annot-sep" }), btn(icon("trash"), "Delete  ⌫", () => this.removeSelected())),
      this.swatches, this.aligns);
    this.ui.ui.append(this.fmt);
  }

  /** The colours or the alignment under the bar (one at a time), or neither. */
  showRow(which) {
    this.swatches.hidden = which !== "swatches";
    this.aligns.hidden = which !== "aligns";
    this.positionFormatBar();
  }

  // ------------------------------------------------------------ mode

  setActive(on) {
    on = !!on && this.editable;
    if (on === this.active) return;
    if (on) this.ui.annotate?.setActive(false);
    if (on) this.syncHint();
    this.active = on;
    this.ui.root.dataset.textMode = String(on);
    this.ui.syncSlideContent?.();
    this.ui.setOverlay?.("text", on);
    if (!on) {
      this.endEdit();
      this.select(null);
      this.showGuides([]);
    }
    this.bar.hidden = !on;
    this.hintRow.hidden = !on;
    this.button.setAttribute("aria-pressed", String(on));
    this.syncBar();
    this.render();
  }

  syncBar() {
    this.undoBtn.disabled = !this.history.length;
    this.redoBtn.disabled = !this.future.length;
  }

  item(id) {
    return id ? this.doc.items.find((it) => it.id === id) || null : null;
  }

  // ------------------------------------------------------------ the document

  /** Replace the document (from a saved view, or undo). Only a change you make (`edit`) goes into the view you are on. */
  setDoc(doc, { history = true, edit = history } = {}) {
    if (history) this.pushHistory();
    this.endEdit();
    this.doc = doc;
    this.changed({ edit });
  }

  pushHistory(snapshot = JSON.stringify(this.doc)) {
    this.history.push(snapshot);
    if (this.history.length > HISTORY) this.history.shift();
    this.future = [];
  }

  /** Call after every edit: redraws, refreshes the bars and tells the saved views (the view you are on keeps it). */
  changed({ edit = true } = {}) {
    this.render();
    this.syncBar();
    if (edit) this.viewer.emit("content-edit", { key: "text" });
  }

  undo() {
    // Words being typed become their own step first.
    this.endEdit();
    const prev = this.history.pop();
    if (prev == null) return;
    this.future.push(JSON.stringify(this.doc));
    this.doc = normalizeText(JSON.parse(prev));
    this.changed();
  }

  redo() {
    this.endEdit();
    const next = this.future.pop();
    if (next == null) return;
    this.history.push(JSON.stringify(this.doc));
    this.doc = normalizeText(JSON.parse(next));
    this.changed();
  }

  /** Add a box in a preset's place and start typing in it. */
  add(preset = "body", fields = {}) {
    if (!this.editable) return null;
    if (!this.active) this.setActive(true);
    this.endEdit();
    this.pushHistory();
    const it = newTextItem(preset, fields);
    this.doc.items.push(it);
    this.changed();
    this.beginEdit(it.id);
    return it;
  }

  /** Add text centred where the view was double-clicked. */
  addAt(x, y) {
    const view = this.viewRect();
    const { f } = textScale(view);
    const p = TEXT_PRESETS.body;
    const width = Math.min(p.place.w * f, view.w - 24), height = p.size * f * 1.3;
    return this.add("body", rectToAnchor({ left: x - width / 2, top: y - height / 2, width, height }, view, null));
  }

  remove(id) {
    if (!this.item(id)) return;
    this.endEdit();
    this.pushHistory();
    this.doc.items = this.doc.items.filter((it) => it.id !== id);
    this.select(null);
    this.changed();
  }

  /** Delete every selected box (one undo step). */
  removeSelected() {
    const ids = this.selectedIds();
    if (!ids.length) return;
    this.endEdit();
    this.pushHistory();
    this.doc.items = this.doc.items.filter((it) => !ids.includes(it.id));
    this.select(null);
    this.changed();
  }

  duplicate(id) {
    const it = this.item(id);
    if (!it) return;
    this.endEdit();
    this.pushHistory();
    const copy = newTextItem(it.style.preset, { ...cloneJson(it), id: undefined });
    if (copy.pin === "screen") copy.y += copy.anchor[0] === "b" ? 40 : -40;
    else copy.dy -= 40;
    this.doc.items.push(copy);
    this.changed();
    this.select(copy.id);
  }

  /** Change the selected box with `fn(item) → item` (one undo step). */
  restyle(fn) {
    const it = this.item(this.sel);
    if (!it) return;
    this.syncTyping();
    this.pushHistory();
    const next = fn(cloneJson(it));
    this.doc.items[this.doc.items.indexOf(it)] = next;
    this.changed();
  }

  /** Change every selected box with `fn(item) → item` (one undo step). */
  restyleAll(fn) {
    const ids = this.selectedIds();
    if (!ids.length) return;
    this.syncTyping();
    this.pushHistory();
    for (const id of ids) {
      const it = this.item(id);
      this.doc.items[this.doc.items.indexOf(it)] = fn(cloneJson(it));
    }
    this.changed();
  }

  /** Keep the selected boxes on the new views made from this one (N), or stop. */
  toggleKeep() {
    const it = this.item(this.sel);
    if (!it) return;
    const on = !it.keep;
    this.restyleAll((x) => {
      const out = { ...x };
      if (on) out.keep = true;
      else delete out.keep;
      return out;
    });
    this.ui.toast(on ? "Kept on new views: N carries it into the next view" : "No longer kept on new views", { ms: 2400 });
  }

  /** Line the selected screen boxes up: one with the view, several with each other. */
  alignSelected(edge) {
    const boxes = this.screenSelection();
    if (!boxes.length) return;
    this.syncTyping();
    this.pushHistory();
    alignBoxes(boxes, edge, this.viewRect()).forEach((place, i) => Object.assign(boxes[i].item, place));
    this.changed();
  }

  /** Space three or more selected screen boxes evenly. */
  spreadSelected(axis) {
    const boxes = this.screenSelection();
    if (boxes.length < 3) return;
    this.syncTyping();
    this.pushHistory();
    distributeBoxes(boxes, axis, this.viewRect()).forEach((place, i) => Object.assign(boxes[i].item, place));
    this.changed();
  }

  /** The selected boxes pinned to the screen, with where they are now (layer px). */
  screenSelection() {
    return this.selectedIds().map((id) => ({ item: this.item(id), n: this.nodes.get(id) }))
      .filter(({ item, n }) => item.pin === "screen" && n && n.el.style.visibility !== "hidden")
      .map(({ item, n }) => ({ item, rect: this.rectOf(n) }));
  }

  resize(dir) {
    this.restyleAll((it) => {
      const i = SIZES.findIndex((s) => s >= it.style.size - 0.01);
      const at = i < 0 ? SIZES.length - 1 : i;
      const to = SIZES[Math.max(0, Math.min(SIZES.length - 1, SIZES[at] > it.style.size + 0.01 && dir > 0 ? at : at + dir))];
      return { ...it, style: { ...it.style, size: to } };
    });
  }

  /** Bold, italics, underline and lists: on the typed selection, else on the whole box. */
  format(cmd) {
    const it = this.item(this.sel);
    if (!it) return;
    const n = this.nodes.get(it.id);
    const sel = window.getSelection();
    const inBox = this.editingId === it.id && sel && sel.rangeCount && n.inner.contains(sel.anchorNode);
    if (cmd === "insertUnorderedList" || cmd === "underline") {
      if (!inBox) {
        this.beginEdit(it.id);
        const r = document.createRange();
        r.selectNodeContents(n.inner);
        sel.removeAllRanges();
        sel.addRange(r);
      }
      document.execCommand(cmd);
      this.syncTyping();
      return;
    }
    if (inBox && !sel.isCollapsed) {
      document.execCommand(cmd);
      this.syncTyping();
      return;
    }
    // Every selected box goes the way the one with the bar goes.
    const bold = it.style.weight < 600, italic = !it.style.italic;
    this.restyleAll((x) => (cmd === "bold"
      ? { ...x, style: { ...x.style, weight: bold ? 700 : Math.min(TEXT_PRESETS[x.style.preset]?.weight ?? 450, 500) } }
      : { ...x, style: { ...x.style, italic } }));
  }

  setColor(c) {
    const it = this.item(this.sel);
    if (!it) return;
    const n = this.nodes.get(it.id);
    const sel = window.getSelection();
    if (this.editingId === it.id && sel && !sel.isCollapsed && n.inner.contains(sel.anchorNode)) {
      document.execCommand("styleWithCSS", false, true);
      document.execCommand("foreColor", false, c);
      this.syncTyping();
      return;
    }
    this.restyleAll((x) => ({ ...x, style: { ...x.style, color: c } }));
  }

  /** Pin the selected box in 3D at the place under it, or back onto the screen where it is. */
  togglePin() {
    const it = this.item(this.sel);
    const n = it && this.nodes.get(it.id);
    if (!n) return;
    const view = this.viewRect();
    const rect = this.rectOf(n);
    if (it.pin === "3d") {
      this.restyle((x) => {
        const out = { ...x, pin: "screen", ...anchorFromRect(rect, view) };
        delete out.at; delete out.dx; delete out.dy;
        return out;
      });
      return;
    }
    const { f } = textScale(view);
    const px = rect.left - PIN_OFFSET.dx * f, py = rect.top + rect.height - PIN_OFFSET.dy * f;
    const hit = this.placeAt(px, py);
    if (!hit) { this.ui.toast("Nothing to pin to there: move the box over the scene"); return; }
    this.restyle((x) => {
      const out = { ...x, pin: "3d", at: hit.point, ...PIN_OFFSET };
      delete out.anchor; delete out.x; delete out.y;
      return out;
    });
  }

  /** A place in the scene under (x, y): a cluster (riding with it), the dust, or the plane through the orbit centre. */
  placeAt(x, y, e) {
    const a = this.ui.annotate;
    if (a?.placeAt) return a.placeAt(x, y, e);
    return null;
  }

  // ------------------------------------------------------------ typing

  beginEdit(id, { at = null } = {}) {
    const it = this.item(id);
    const n = this.nodes.get(id);
    if (!it || !n || !this.editable) return;
    if (this.editingId === id) return;
    this.endEdit();
    this.select(id);
    this.editingId = id;
    this.editBefore = JSON.stringify(this.doc);
    const inner = n.inner;
    inner.setAttribute("contenteditable", "true");
    inner.spellcheck = true;
    n.el.dataset.editing = "true";
    inner.focus({ preventScroll: true });
    const sel = window.getSelection();
    const caret = at && document.caretRangeFromPoint ? document.caretRangeFromPoint(at.clientX, at.clientY) : null;
    const r = caret && inner.contains(caret.startContainer) ? caret : document.createRange();
    if (r !== caret) { r.selectNodeContents(inner); r.collapse(false); }
    sel.removeAllRanges();
    sel.addRange(r);
    const onKey = (e) => {
      e.stopPropagation();
      const mod = e.metaKey || e.ctrlKey;
      const k = e.key.toLowerCase();
      if (e.key === "Escape" || (mod && e.key === "Enter")) { e.preventDefault(); this.endEdit(); return; }
      // (⌘S never gets here: the saved views catch it first and finish the typing.)
      if (mod && (k === "b" || k === "i" || k === "u")) { e.preventDefault(); document.execCommand({ b: "bold", i: "italic", u: "underline" }[k]); this.syncTyping(); }
    };
    const onInput = () => this.syncTyping();
    const onBlur = () => { if (this.editingId === id) this.endEdit(); };
    inner.addEventListener("keydown", onKey);
    inner.addEventListener("input", onInput);
    inner.addEventListener("blur", onBlur);
    this._editOff = () => {
      inner.removeEventListener("keydown", onKey);
      inner.removeEventListener("input", onInput);
      inner.removeEventListener("blur", onBlur);
    };
    this.syncEmpty(n);
    this.positionFormatBar();
  }

  /** Copy what has been typed into the document (no undo step: the edit is one, taken at the start). */
  syncTyping() {
    const id = this.editingId;
    const it = this.item(id);
    const n = this.nodes.get(id);
    if (!it || !n) return;
    it.html = sanitizeSlideHtml(n.inner.innerHTML);
    this.syncEmpty(n);
    this.layoutNode(n, this.viewRect());
    this.positionFormatBar();
  }

  endEdit() {
    const id = this.editingId;
    if (!id) return;
    this.editingId = null;
    this._editOff?.();
    this._editOff = null;
    const n = this.nodes.get(id);
    const it = this.item(id);
    if (n) {
      n.inner.removeAttribute("contenteditable");
      delete n.el.dataset.editing;
    }
    if (!it) return;
    const html = n ? sanitizeSlideHtml(n.inner.innerHTML) : it.html;
    const before = this.editBefore;
    this.editBefore = null;
    if (!textPlain(html)) {
      // A box left empty goes away: a new one as if never added, else one undo step brings back its words.
      this.doc.items = this.doc.items.filter((x) => x.id !== id);
      const now = JSON.stringify(this.doc);
      const had = before ? JSON.parse(before).items.find((x) => x.id === id) : null;
      if (!had || !textPlain(had.html)) {
        if (this.history[this.history.length - 1] === now) this.history.pop();
      } else if (before !== now) this.pushHistory(before);
      this.unselect(id);
    } else {
      it.html = html;
      if (before && before !== JSON.stringify(this.doc)) this.pushHistory(before);
    }
    if (n) n.sig = "";
    this.changed();
  }

  syncEmpty(n) {
    n.el.dataset.empty = String(!textPlain(n.inner.innerHTML));
  }

  // ------------------------------------------------------------ selection

  /** Select a box (the small bar is its); `add` keeps the boxes already selected. */
  select(id, { add = false } = {}) {
    if (add && this.sel && id !== this.sel) this.also.add(this.sel);
    else if (!add) this.also.clear();
    this.sel = id && this.item(id) ? id : null;
    if (this.sel) this.also.delete(this.sel);
    this.paintSelection();
  }

  /** Take a box out of the selection (another selected box takes the bar). */
  unselect(id) {
    if (id && id === this.sel) {
      const rest = [...this.also];
      this.sel = rest.pop() ?? null;
      this.also = new Set(rest);
    } else this.also.delete(id);
    this.paintSelection();
  }

  /** Every selected box, the one with the bar first. */
  selectedIds() {
    return [this.sel, ...this.also].filter((id) => id && this.item(id));
  }

  /** Outline the selected boxes; only a box selected alone gets the handles to change its width. */
  paintSelection() {
    if (this.sel && !this.item(this.sel)) this.sel = null;
    for (const id of [...this.also]) if (!this.item(id)) this.also.delete(id);
    if (!this.sel && this.also.size) {
      const rest = [...this.also];
      this.sel = rest.pop();
      this.also = new Set(rest);
    }
    const alone = this.also.size === 0;
    for (const [key, n] of this.nodes) {
      const on = this.active && (key === this.sel || this.also.has(key));
      n.el.dataset.selected = String(on);
      const handles = on && alone;
      if (handles && !n.el.querySelector(".ov-text-handle")) {
        n.el.append(h("span", { class: "ov-text-handle", "data-handle": "w" }), h("span", { class: "ov-text-handle", "data-handle": "e" }));
      } else if (!handles) n.el.querySelectorAll(".ov-text-handle").forEach((x) => x.remove());
    }
    if (!this.sel) this.showRow(null);
    this.syncFormatBar();
  }

  syncFormatBar() {
    const it = this.active ? this.item(this.sel) : null;
    this.fmt.hidden = !it;
    if (!it) return;
    for (const [id, b] of this.presetBtns) b.setAttribute("aria-checked", String(id === it.style.preset));
    this.boldBtn.setAttribute("aria-pressed", String(it.style.weight >= 600));
    this.italicBtn.setAttribute("aria-pressed", String(!!it.style.italic));
    this.colorDot.style.background = it.style.color;
    this.alignBtn.replaceChildren(icon({ left: "alignLeft", center: "alignCenter", right: "alignRight" }[it.style.align]));
    for (const [a, b] of this.wordAlignBtns) b.setAttribute("aria-pressed", String(it.style.align === a));
    // One box lines up with the view; several with each other. 3D boxes hang off their point.
    const n = this.screenSelection().length;
    const several = n > 1;
    const tips = several
      ? { l: "Line up left edges", c: "Line up centres", r: "Line up right edges", t: "Line up tops", m: "Line up middles", b: "Line up bottoms" }
      : { l: "To the view's left margin", c: "Centre across the view", r: "To the view's right margin", t: "To the view's top margin", m: "Centre down the view", b: "To the view's bottom margin" };
    for (const [edge, b] of this.boxAlignBtns) {
      b.setAttribute("aria-label", tips[edge]);
      b.dataset.tip = tips[edge];
      b.disabled = !n;
    }
    this.spreadSep.hidden = n < 3;
    for (const b of this.spreadBtns) b.hidden = n < 3;
    this.panelBtn.setAttribute("aria-pressed", String(!!it.style.panel));
    this.keepBtn.setAttribute("aria-pressed", String(!!it.keep));
    const keepLabel = it.keep ? "Kept on new views · press to stop" : "Keep on new views (N carries it into the next view)";
    this.keepBtn.setAttribute("aria-label", keepLabel);
    this.keepBtn.dataset.tip = keepLabel;
    this.pinBtn.setAttribute("aria-pressed", String(it.pin === "3d"));
    const pinLabel = it.pin === "3d" ? "Pinned in 3D · press to pin to the screen" : "Pin to a place in 3D";
    this.pinBtn.setAttribute("aria-label", pinLabel);
    this.pinBtn.dataset.tip = pinLabel;
    this.positionFormatBar();
  }

  positionFormatBar() {
    const it = this.active ? this.item(this.sel) : null;
    const n = it && this.nodes.get(it.id);
    if (!n || this.fmt.hidden) return;
    const r = this.rectOf(n);
    const view = this.viewRect();
    const bw = this.fmt.offsetWidth, bh = this.fmt.offsetHeight;
    let top = r.top - bh - 14;
    if (top < view.y + 64) top = r.top + r.height + 14;
    const left = Math.max(view.x + 8, Math.min(view.x + view.w - bw - 8, r.left + r.width / 2 - bw / 2));
    this.fmt.style.transform = `translate(${Math.round(left)}px, ${Math.round(top)}px)`;
  }

  // ------------------------------------------------------------ rendering

  /** What is on screen: the document, or a transition's in-between. */
  shown() {
    return this.frameView || this.doc.items.map((item) => ({ key: item.id, item, opacity: 1, dy: 0 }));
  }

  render() {
    const keep = new Set();
    for (const s of this.shown()) {
      keep.add(s.key);
      let n = this.nodes.get(s.key);
      if (!n) {
        n = this.createNode(s.key);
        this.nodes.set(s.key, n);
      }
      n.item = s.item;
      n.opacity = s.opacity;
      n.dy = s.dy || 0;
      this.fill(n, s.item);
    }
    for (const [key, n] of this.nodes) {
      if (keep.has(key)) continue;
      n.el.remove();
      n.dot?.remove();
      n.leader?.remove();
      this.nodes.delete(key);
    }
    this.layout();
    this.paintSelection();
    this.paintFade();
  }

  createNode(key) {
    const inner = h("div", { class: "ov-text-inner", "data-placeholder": "Type here" });
    const el = h("div", { class: "ov-text-box", "data-id": key }, inner);
    this.layer.append(el);
    return { el, inner, sig: "", item: null, opacity: 1, dy: 0 };
  }

  fill(n, item) {
    const sig = JSON.stringify([item.html, item.style, item.pin, !!item.keep]);
    if (n.sig === sig) return;
    n.sig = sig;
    if (this.editingId !== item.id) n.inner.innerHTML = sanitizeSlideHtml(item.html);
    const s = item.style;
    n.el.dataset.panel = String(!!s.panel);
    n.el.dataset.preset = s.preset;
    n.el.dataset.pin = item.pin;
    n.el.dataset.keep = String(!!item.keep);
    Object.assign(n.inner.style, {
      color: s.color, fontWeight: String(s.weight), fontStyle: s.italic ? "italic" : "", textAlign: s.align, fontFamily: FONTS[s.font] || FONTS.sans,
    });
    this.syncEmpty(n);
  }

  /** The part of the window the figure leaves uncovered (CSS px, layer coordinates). */
  viewRect() {
    const W = this.layer.clientWidth || window.innerWidth, H = this.layer.clientHeight || window.innerHeight;
    const p = this.viewer.padding || {};
    const l = p.left || 0, t = p.top || 0;
    return { x: l, y: t, w: Math.max(1, W - l - (p.right || 0)), h: Math.max(1, H - t - (p.bottom || 0)) };
  }

  /** How far above the view's bottom the bar there reaches (the time bar, or the presenter's buttons), in px. */
  bottomClear(view) {
    const root = this.ui.root;
    const bar = root.dataset.presenting === "true" ? root.querySelector(".ov-present[data-open='true'] .ov-present-controls")
      : root.dataset.zen === "true" ? null : this.ui.dock?.el;
    const r = bar && !bar.hidden ? bar.getBoundingClientRect() : null;
    if (!r?.height) return 0;
    const L = this.layer.getBoundingClientRect();
    return Math.max(0, L.top + view.y + view.h - r.top + 12);
  }

  layout() {
    const view = this.viewRect();
    const clear = this.bottomClear(view);
    for (const n of this.nodes.values()) this.layoutNode(n, view, clear);
    this.positionFormatBar();
  }

  layoutNode(n, view, clear = this.bottomClear(view)) {
    if (!n.item) return;
    if (n.item.pin === "3d") this.placeNode(n, pinnedBox(n.item, this.project(n.item), view), view);
    else this.placeNode(n, screenBox(n.item, view, { clear }), view);
  }

  /** Move 3D boxes with the camera (every frame the figure draws). */
  placePinned() {
    let view = null;
    for (const n of this.nodes.values()) {
      if (n.item?.pin !== "3d") continue;
      view ||= this.viewRect();
      this.placeNode(n, pinnedBox(n.item, this.project(n.item), view), view);
    }
    if (view && this.sel && this.nodes.get(this.sel)?.item?.pin === "3d") this.positionFormatBar();
  }

  project(item) {
    const p = item._pos || resolveAnnotPoint(item.at, (t, i) => this.viewer.objectPosition(t, i));
    return p ? this.viewer.renderer.camera.project(p, [0, 0, 0]) : null;
  }

  placeNode(n, b, view) {
    const el = n.el;
    if (!b) {
      el.style.visibility = "hidden";
      if (n.dot) n.dot.hidden = true;
      if (n.leader) n.leader.hidden = true;
      return;
    }
    el.style.visibility = "";
    el.style.width = `${b.width}px`;
    el.style.fontSize = `${n.item.style.size * b.font}px`;
    el.style.opacity = String(n.opacity ?? 1);
    el.style.transform = `translate(${b.left.toFixed(1)}px, ${(b.top + n.dy).toFixed(1)}px) translate(${b.tx}%, ${b.ty}%)`;
    if (n.item.pin === "3d") this.placeDot(n, b, view);
    else {
      if (n.dot) n.dot.hidden = true;
      if (n.leader) n.leader.hidden = true;
    }
  }

  /** A 3D box's point, and a hairline to it when the box hangs away from it. */
  placeDot(n, b) {
    const s = this.project(n.item);
    if (!s) return;
    if (!n.dot) {
      n.dot = h("span", { class: "ov-text-dot", "data-id": n.el.dataset.id, "data-tip": "Drag to pin somewhere else" });
      n.leader = h("span", { class: "ov-text-leader" });
      this.layer.append(n.leader, n.dot);
    }
    const ex = b.left, ey = b.top;
    const dx = ex - s[0], dy = ey - s[1];
    const len = Math.hypot(dx, dy);
    n.dot.hidden = false;
    n.dot.style.transform = `translate(${s[0].toFixed(1)}px, ${s[1].toFixed(1)}px)`;
    n.dot.style.opacity = String(n.opacity ?? 1);
    n.leader.hidden = len < 28;
    n.leader.style.width = `${Math.max(0, len - 4).toFixed(1)}px`;
    n.leader.style.opacity = String(n.opacity ?? 1);
    n.leader.style.transform = `translate(${s[0].toFixed(1)}px, ${s[1].toFixed(1)}px) rotate(${Math.atan2(dy, dx)}rad)`;
  }

  rectOf(n) {
    const r = n.el.getBoundingClientRect(), L = this.layer.getBoundingClientRect();
    return { left: r.left - L.left, top: r.top - L.top, width: r.width, height: r.height };
  }

  showGuides(guides) {
    const gx = guides.find((g) => g.axis === "x"), gy = guides.find((g) => g.axis === "y");
    this.guideX.hidden = !gx;
    this.guideY.hidden = !gy;
    if (gx) this.guideX.style.transform = `translateX(${gx.at}px)`;
    if (gy) this.guideY.style.transform = `translateY(${gy.at}px)`;
  }

  // ------------------------------------------------------------ pointer

  bindPointer(host) {
    const v = this.viewer;
    const local = (e) => { const L = this.layer.getBoundingClientRect(); return [e.clientX - L.left, e.clientY - L.top]; };
    // In text mode a double-click on the view adds text there (instead of re-centring the camera).
    host.addEventListener("dblclick", (e) => {
      if (!this.active || e.target !== v.canvas) return;
      e.stopImmediatePropagation();
      e.preventDefault();
      this.addAt(...local(e));
    }, true);
    // A press on the view lets go of the box (the camera still turns).
    host.addEventListener("pointerdown", (e) => {
      if (this.active && e.target === v.canvas && (this.sel || this.editingId)) { this.endEdit(); this.select(null); }
    }, true);
    this.layer.addEventListener("dblclick", (e) => {
      const el = e.target.closest?.(".ov-text-box");
      if (!this.active || !el) return;
      e.stopPropagation();
      this.beginEdit(el.dataset.id, { at: e });
    });
    this.layer.addEventListener("pointerdown", (e) => this.pointerDown(e, local));
  }

  pointerDown(e, local) {
    if (!this.active || e.button !== 0) return;
    const el = e.target.closest?.(".ov-text-box, .ov-text-dot");
    const id = el?.dataset.id;
    const it = this.item(id);
    if (!it) return;
    // While typing, presses in the words place the caret.
    if (this.editingId === id && e.target.closest(".ov-text-inner")) return;
    e.preventDefault();
    e.stopPropagation();
    if (this.editingId && this.editingId !== id) this.endEdit();
    const kind = el.classList.contains("ov-text-dot") ? "pin" : e.target.dataset?.handle || "move";
    // Shift-click adds a box to the selection, or takes it out; dragging any selected box moves them all.
    const picked = id === this.sel || this.also.has(id);
    let dropOnClick = false, aloneOnClick = false;
    if (e.shiftKey && kind === "move") {
      if (picked) dropOnClick = true;
      else this.select(id, { add: true });
    } else if (picked && kind === "move" && this.also.size) {
      // Pressing one of several: they move together, and a click (no drag) selects it alone.
      aloneOnClick = true;
      if (id !== this.sel) { this.also.add(this.sel); this.also.delete(id); this.sel = id; this.paintSelection(); }
    } else this.select(id);
    const n = this.nodes.get(id);
    const view = this.viewRect();
    const { f } = textScale(view);
    const start = { x: e.clientX, y: e.clientY, item: cloneJson(it), rect: this.rectOf(n) };
    const group = new Map(kind === "move" ? this.selectedIds().filter((x) => x !== id && this.nodes.get(x))
      .map((x) => [x, { item: cloneJson(this.item(x)), rect: this.rectOf(this.nodes.get(x)) }]) : []);
    // Boxes that stay put are what a moving box snaps to.
    const others = kind === "move" ? [...this.nodes].filter(([key, m]) => key !== id && !group.has(key) && m.item?.pin === "screen" && m.el.style.visibility !== "hidden")
      .map(([, m]) => this.rectOf(m)) : [];
    const moveGroup = (ddx, ddy) => {
      for (const [gid, g0] of group) {
        const g = this.item(gid), gn = this.nodes.get(gid);
        if (!g || !gn) continue;
        if (g.pin === "3d") { g.dx = g0.item.dx + ddx / f; g.dy = g0.item.dy + ddy / f; }
        else Object.assign(g, anchorFromRect({ ...g0.rect, left: g0.rect.left + ddx, top: g0.rect.top + ddy }, view));
        gn.item = g;
        this.fill(gn, g);
        this.layoutNode(gn, view);
      }
    };
    const before = JSON.stringify(this.doc);
    let moved = false;
    const move = (ev) => {
      const dx = ev.clientX - start.x, dy = ev.clientY - start.y;
      if (!moved && Math.hypot(dx, dy) < 3) return;
      moved = true;
      const cur = this.item(id);
      if (!cur) return;
      if (kind === "move" && cur.pin === "3d") {
        cur.dx = start.item.dx + dx / f;
        cur.dy = start.item.dy + dy / f;
        moveGroup(dx, dy);
      } else if (kind === "move") {
        let rect = { ...start.rect, left: start.rect.left + dx, top: start.rect.top + dy };
        let guides = [];
        if (!ev.altKey) ({ rect, guides } = snapRect(rect, view, { others }));
        Object.assign(cur, anchorFromRect(rect, view));
        this.showGuides(guides);
        moveGroup(rect.left - start.rect.left, rect.top - start.rect.top);
      } else if (kind === "e" || kind === "w") {
        const grow = kind === "e" ? dx : -dx;
        const width = Math.max(60, start.rect.width + grow);
        cur.w = width / f;
        if (cur.pin === "3d") {
          if (kind === "w") cur.dx = start.item.dx - (width - start.rect.width) / f;
        } else {
          // The opposite side stays put; so does the edge the box is measured from.
          const left = kind === "e" ? start.rect.left : start.rect.left + start.rect.width - width;
          Object.assign(cur, rectToAnchor({ left, top: start.rect.top, width, height: start.rect.height }, view, cur.anchor));
        }
      } else if (kind === "pin") {
        n.dot.style.transform = `translate(${local(ev)[0]}px, ${local(ev)[1]}px)`;
        return;
      }
      n.item = cur;
      this.fill(n, cur);
      this.layoutNode(n, view);
      this.positionFormatBar();
    };
    const up = (ev) => {
      window.removeEventListener("pointermove", move);
      window.removeEventListener("pointerup", up);
      window.removeEventListener("pointercancel", up);
      this.showGuides([]);
      if (kind === "pin" && moved) {
        const hit = this.placeAt(...local(ev), ev);
        const cur = this.item(id);
        if (hit && cur) cur.at = hit.point;
      }
      if (moved) {
        this.pushHistory(before);
        this.changed();
      } else if (dropOnClick) this.unselect(id);
      else if (aloneOnClick) this.select(id);
    };
    window.addEventListener("pointermove", move);
    window.addEventListener("pointerup", up);
    window.addEventListener("pointercancel", up);
  }

  // ------------------------------------------------------------ saved views

  /** Glide between two views' text: same ids move and resize, the rest fade out, then in. */
  transition(a, b) {
    const A = a && typeof a === "object" ? normalizeText(a) : this.doc;
    const B = b && typeof b === "object" ? normalizeText(b) : A;
    if (JSON.stringify(A) === JSON.stringify(B)) return null;
    this.endEdit();
    const plan = textTransitionPlan(A, B);
    const view = this.viewRect();
    // A box that changes anchor glides in the new anchor's terms, from where it is now.
    const starts = new Map();
    for (const [x, y] of plan.keep) {
      if (x.pin !== "screen" || x.anchor === y.anchor) continue;
      const n = this.nodes.get(x.id);
      starts.set(x.id, n ? { ...x, ...rectToAnchor(this.rectOf(n), view, y.anchor) } : y);
    }
    const resolve = (p) => resolveAnnotPoint(p, (t, i) => this.viewer.objectPosition(t, i));
    const entering = new Set(plan.enter.map((y) => y.id));
    const fadeA = A.fade || 0, fadeB = B.fade || 0;
    return {
      step: (t, raw = t) => {
        this.frameFade = fadeA + (fadeB - fadeA) * t;
        const frames = [];
        for (const [x, y] of plan.keep) {
          const item = lerpTextItem(starts.get(x.id) || x, y, t);
          if (item.pin === "3d") {
            const p = resolve(x.at), q = resolve(y.at);
            if (p && q) item._pos = p.map((v, k) => v + (q[k] - v) * t);
          }
          frames.push({ key: y.id, item, opacity: x.html !== y.html ? swapOpacity(t) : 1, dy: 0 });
        }
        for (const x of plan.leave) frames.push({ key: entering.has(x.id) ? `${x.id}~out` : x.id, item: x, opacity: fadeOut(raw), dy: -8 * (1 - fadeOut(raw)) });
        for (const y of plan.enter) frames.push({ key: y.id, item: y, opacity: fadeIn(raw), dy: 10 * (1 - fadeIn(raw)) });
        this.frameView = frames;
        this.render();
      },
    };
  }

  // ------------------------------------------------------------ keys and commands

  /** Keys in text mode (before the figure's own shortcuts). Typing in a box never reaches here. */
  handleKey(e) {
    if (!this.active) return false;
    const mod = e.metaKey || e.ctrlKey;
    const k = e.key;
    if (mod && k.toLowerCase() === "z") { if (e.shiftKey) this.redo(); else this.undo(); return true; }
    if (mod && k.toLowerCase() === "d" && this.sel) { this.duplicate(this.sel); return true; }
    // ⌘A selects every box (to line them up, say).
    if (mod && k.toLowerCase() === "a" && this.doc.items.length) {
      const ids = this.doc.items.map((it) => it.id);
      this.select(ids[0]);
      for (const id of ids.slice(1)) this.also.add(id);
      this.paintSelection();
      return true;
    }
    if (mod || e.altKey) return false;
    if (k === "Escape") {
      if (this.ui.closeMenu?.({ refocus: true })) return true;
      if (this.sel) this.select(null);
      else this.setActive(false);
      return true;
    }
    if (!this.sel) return false;
    if (k === "Enter") { this.beginEdit(this.sel); return true; }
    if (k === "Delete" || k === "Backspace") { this.removeSelected(); return true; }
    if (k.startsWith("Arrow")) {
      const step = (e.shiftKey ? 10 : 1);
      const ddx = k === "ArrowLeft" ? -step : k === "ArrowRight" ? step : 0;
      const ddy = k === "ArrowUp" ? -step : k === "ArrowDown" ? step : 0;
      if (!e.repeat || !this._nudging) this.pushHistory();
      this._nudging = true;
      clearTimeout(this._nudgeTimer);
      this._nudgeTimer = setTimeout(() => { this._nudging = false; }, 600);
      for (const id of this.selectedIds()) {
        const it = this.item(id);
        if (it.pin === "3d") { it.dx += ddx; it.dy += ddy; }
        else {
          // Offsets run inward from right and bottom anchors.
          it.x += it.anchor[1] === "r" ? -ddx : ddx;
          it.y += it.anchor[0] === "b" ? -ddy : ddy;
        }
      }
      this.changed();
      return true;
    }
    return false;
  }

  /** Shift+T turns text mode on and off, anywhere. */
  onKey(e) {
    if (e.metaKey || e.ctrlKey || e.altKey) return false;
    if (e.key === "T" && e.shiftKey && this.editable) { this.setActive(!this.active); return true; }
    return false;
  }

  helpGroups() {
    if (!this.editable) return [];
    return [["Text", [
      ["Text mode", "⇧ T"], ["Add text there", "Double-click"], ["Type in a box", "Double-click / Enter"],
      ["Bold / italic / underline", `${MOD} B / I / U`], ["Move", "Drag / ← → ↑ ↓"], ["Move without snapping", "⌥ Drag"],
      ["Select several", "⇧ Click"], ["Select every box", `${MOD} A`],
      ["Duplicate", `${MOD} D`], ["Delete", "⌫"], ["Undo / redo", `${MOD} Z / ⇧${MOD} Z`],
      ["New view (without these words)", "N"], ["The view takes this camera", "⇧ N"], ["Done", "Esc"],
    ]]];
  }

  commands() {
    if (!this.editable) return [];
    const n = this.doc.items.length;
    return [
      { title: this.active ? "Stop editing text" : "Text: titles and captions", icon: "text", shortcut: "⇧T", keywords: "text title caption words write type slide talk presentation label", run: () => this.setActive(!this.active) },
      { title: "Add a title", icon: "text", keywords: "text title heading", run: () => this.add("title") },
      { title: "Add text", icon: "text", keywords: "text words paragraph bullet", run: () => this.add("body") },
      { title: "Add a caption", icon: "text", keywords: "text caption credit", run: () => this.add("caption") },
      { title: "Fade the scene behind the words…", icon: "fade", keywords: "fade dim darken focus background slide", run: () => { this.setActive(true); this.fadeMenu(this.fadeBtn); } },
      ...(n ? [{ title: "Remove all text", sub: `${n} box${n === 1 ? "" : "es"} · ${MOD}Z in text mode brings it back`, icon: "trash", run: () => this.setDoc(emptyText()) }] : []),
    ];
  }

  // ------------------------------------------------------------ public API

  api() {
    return {
      get active() { return this._p.active; },
      _p: this,
      doc: () => cloneJson(this.doc),
      setDoc: (d) => this.setDoc(normalizeText(d)),
      edit: (on = true) => this.setActive(on),
      add: (preset = "body", fields = {}) => this.add(preset, fields)?.id ?? null,
      remove: (id) => this.remove(id),
      select: (id) => this.select(id),
    };
  }
}
