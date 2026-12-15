// "Views & story": saved States as a filmstrip, presentation mode, drafts
// and self-export.

import { h, icon, iconButton, clear, kbd, MOD, isEditable } from "./dom.js";
import { slider, toggle, select } from "./controls.js";
import { captureState, importStates, exportStatesBlock, makeTransition, easing, uid, readTransition, fillUnknownLayers, draftDecision } from "../app/states.js";
import { cloneJson } from "../app/state.js";
import { buildExportHtml, saveHtml, saveToFolder, saveBase, writeHtmlTo } from "../app/export.js";
import { readDraft, writeDraft, deleteDraft } from "../app/drafts.js";
import { clamp } from "../core/math.js";
import { clonePose, makePose, poseFromEyeTarget } from "../engine/camera.js";
import { newViewContent, propagateKept } from "./text-model.js";
import { captionParts, plainCaption } from "./caption.js";
import { decodeViewHash } from "../app/viewhash.js";

// What a view puts on the figure, beside its 3D view: its words (and the
// fade behind them), drawings, plots and the room the plots take. A new view
// made on a view starts without them, and leaving a view takes them away.
const CONTENT = ["text", "annotations", "widgets", "stage"];

export class StoryPlugin {
  constructor() {
    this.name = "states";
    this.active = -1;
    this.running = null;
    this.presenting = false;
    this.dirty = false;
    // The view whose words and drawings are on the figure: edits go into it.
    this.owner = null;
    // What is drawn off any view is the figure's own (annotations).
    this.figureLevel = {};
  }

  attach(ui) {
    this.ui = ui;
    const v = (this.viewer = ui.viewer);
    this.sky = ui.plugins.find((p) => p.name === "sky") || null;
    this.homeState = null;
    this.project = importStates(v.manifest, v.state, {
      manifest: v.manifest, timeToFrame: (t) => v.timeline.timeToFrame(t), poseFromEyeTarget, makePose,
    });
    if (!this.project.projectId) this.project.projectId = figureId(v.manifest);
    this.readOnly = this.project.presentOnly;
    this.buildDrawer();
    this.buildPresenter();
    // The user grabbing the camera (drag, wheel, keys, a flight, 3D/Sky)
    // ends a running transition; the camera stays where it is.
    v.on("camera-takeover", () => this.takeover());
    // Words written or drawings made on a view are that view's.
    v.on("content-edit", (e) => this.contentEdited(e?.key));
    // ⌘S saves the figure wherever the focus is (a name being typed, a text
    // box, a slider, a button), ahead of every other key handler. It is never
    // the browser's "Save Page As", whose copy keeps a picture of the
    // interface but not the views.
    window.addEventListener("keydown", (e) => {
      const k = (e.key || "").toLowerCase();
      if (!(e.metaKey || e.ctrlKey) || e.altKey || e.shiftKey) return;
      if (k !== "s" && !(e.code === "KeyS" && !/^[a-z]$/.test(k))) return;
      e.preventDefault();
      e.stopImmediatePropagation();
      if (e.repeat) return;
      // A field being typed in finishes first, as leaving it would (a name, a text box).
      const a = document.activeElement;
      if (a && a !== document.body && isEditable(a)) a.blur();
      if (this.readOnly) this.exportHtml({ presentOnly: true });
      else this.saveDocument();
    }, true);
    // Keep drafts when the tab goes away, and warn before leaving only when
    // unsaved views are not safely in this browser.
    window.addEventListener("pagehide", () => this.flushDraft());
    window.addEventListener("beforeunload", (e) => {
      if (!this.dirty || this.readOnly || !this.project.items.length) return;
      if (this.project.autosave !== false && this.draftSaved) return;
      e.preventDefault();
      e.returnValue = "";
    });
  }

  afterBoot() {
    const v = this.viewer;
    // "Current view only" exports carry one hidden State applied at load.
    if (v.manifest.states?.apply_first_on_load && this.project.items.length) {
      const first = this.project.items[0];
      const t = makeTransition(v, this.sky, first.state);
      t.finish();
      this.afterArrive(t);
      this.project.items = [];
      // Home returns to the saved view, as the figure opened (classic).
      const home = v.state.view.mode === "sky" ? v.returnPose : v.pose;
      if (home) v.homePose = clonePose(home);
      if (v.state.view.mode !== "sky" && v.state.view.anchor) v.defaultAnchor = { ...v.state.view.anchor };
    }
    this.homeState = captureState(v, this.sky);
    this.ui.syncSlideContent?.();
    if (this.homeState.ext?.annotations) this.figureLevel.annotations = cloneJson(this.homeState.ext.annotations);
    this.render();
    this.restoreDraft().then(() => this.render());
    // Present-only exports open straight into the first view. (The legacy
    // `default_mode` flag only chose the drawer tab, so it does not.)
    // A link to one view opens that view instead: the story is a P away.
    if (this.readOnly && this.project.items.length && !decodeViewHash(location.hash)) {
      setTimeout(() => this.present(true, { startAt: 0, instant: true }), 60);
    }
    this.ui.statesBtn.hidden = this.readOnly && !this.project.items.length;
  }

  // ------------------------------------------------------------ drawer UI

  buildDrawer() {
    const ui = this.ui;
    this.el = h("section", { class: "ov-story ov-glass ov-chrome", "aria-label": "Views and story", "data-open": "false" });
    this.count = h("span", { class: "ov-story-count" });
    this.addBtn = h("button", { class: "ov-btn ov-btn--primary ov-btn--sm", type: "button", "aria-label": "New view", "data-tip": "New view from what you see  N", onclick: () => this.add() }, icon("plus"), h("span", { class: "ov-btn-label" }, "New view"));
    this.presentBtn = h("button", { class: "ov-btn ov-btn--sm", type: "button", "aria-label": "Present", onclick: () => this.present(true) }, icon("present"), h("span", { class: "ov-btn-label" }, "Present"));
    this.homeBtn = iconButton("home", "Original view (the figure as it opened)", () => this.goHome());
    this.exportBtn = h("button", { class: "ov-btn ov-btn--sm ov-btn--ghost", type: "button", "aria-label": "Export", onclick: (e) => ui.menu(e.currentTarget, [...this.linkMenuItems(), ...(this.project.items.length ? ["-"] : []), ...this.exportMenuItems()], { title: "Share & export", above: true }) }, icon("download"), h("span", { class: "ov-btn-label" }, "Export"));
    this.settingsBtn = iconButton("sliders", "Transition timing", (e) => this.timingMenu(e.currentTarget));
    const head = h("div", { class: "ov-story-head" },
      h("span", { class: "ov-story-title" }, "Story"), this.count,
      h("span", { class: "ov-grow" }),
      this.readOnly ? null : this.addBtn, this.presentBtn, this.homeBtn, this.readOnly ? null : this.exportBtn, this.readOnly ? null : this.settingsBtn,
      iconButton("close", "Close", () => this.toggle(false), { shortcut: "Y" }));
    this.strip = h("div", { class: "ov-story-strip", role: "list" });
    this.status = h("div", { class: "ov-story-status" });
    this.el.append(head, this.strip, this.status);
    ui.ui.append(this.el);
  }

  toggle(open = this.el.dataset.open !== "true") {
    // The drawer and a floating layers panel share the space above the bar.
    if (open && this.ui.layersOpen && this.ui.layersFloating) this.ui.setLayersOpen(false);
    this.el.dataset.open = String(open);
    this.ui.statesBtn.setAttribute("aria-pressed", String(open));
    this.ui.root.dataset.story = String(open);
    if (open) this.render();
  }

  render() {
    const items = this.project.items;
    this.count.textContent = items.length ? `${items.length} view${items.length === 1 ? "" : "s"}` : "";
    this.presentBtn.disabled = !items.length;
    clear(this.strip);
    if (!items.length) {
      this.strip.append(h("div", { class: "ov-story-empty" },
        h("div", { class: "ov-story-empty-title" }, "Build a story from saved views"),
        h("div", null, "Frame a view — camera, time, layers, Sky — then save it with ", kbd("N"), ". Present them in order with smooth transitions, or export a present-only file to share.")));
      this.status.textContent = "";
      this.ui.dock.setMarkers?.([]);
      return;
    }
    items.forEach((it, i) => this.strip.append(this.card(it, i)));
    if (!this.readOnly) {
      this.strip.append(h("button", { class: "ov-story-add", type: "button", onclick: () => this.add(), "data-tip": "New view from what you see  N" }, icon("plus")));
    }
    this.status.textContent = this.dirty ? "Unsaved changes · autosaved in this browser" : this.lastSave?.name ? `Saved as ${this.lastSave.name}` : "";
    this.ui.dock.setMarkers?.(items.map((it, index) => ({ time: this.viewer.timeline.frameToTime(it.state.time?.frame ?? 0), name: it.name, index })));
  }

  card(it, i) {
    const thumb = h("div", { class: "ov-card-thumb" });
    if (it.thumb) thumb.style.backgroundImage = `url("${it.thumb}")`;
    else thumb.append(h("span", { class: "ov-card-mode" }, it.state.view?.mode === "sky" ? "Sky" : "3D"));
    const name = h("div", { class: "ov-card-name", title: it.name }, it.name);
    const card = h("div", { class: "ov-card", role: "listitem", tabindex: "0", "data-active": String(i === this.active), draggable: this.readOnly ? null : "true" },
      thumb,
      h("div", { class: "ov-card-meta" }, h("span", { class: "ov-card-index" }, String(i + 1)), name),
    );
    if (it.camera === "keep") card.append(h("span", { class: "ov-card-flag", title: "Keeps the current camera" }, icon("target")));
    card.addEventListener("click", () => this.goTo(i));
    card.addEventListener("keydown", (e) => {
      // Only keys the card itself handles; the rest (P, Space, arrows…)
      // still reach the figure after a card was clicked.
      if (e.target !== card) return;
      if (e.key === "Enter") { this.goTo(i); e.preventDefault(); e.stopPropagation(); }
      else if ((e.key === "Delete" || e.key === "Backspace") && !this.readOnly) { this.remove(i); e.preventDefault(); e.stopPropagation(); }
    });
    if (!this.readOnly) {
      const more = iconButton("sliders", `Edit ${it.name}`, (e) => { e.stopPropagation(); this.cardMenu(e.currentTarget, i); }, { cls: "ov-card-more" });
      card.append(more);
      name.addEventListener("dblclick", (e) => { e.stopPropagation(); this.rename(i, name); });
      card.addEventListener("dragstart", (e) => { e.dataTransfer.setData("text/oviz-state", String(i)); card.dataset.dragging = "true"; });
      card.addEventListener("dragend", () => { card.dataset.dragging = "false"; });
      card.addEventListener("dragover", (e) => { e.preventDefault(); card.dataset.over = "true"; });
      card.addEventListener("dragleave", () => { card.dataset.over = "false"; });
      card.addEventListener("drop", (e) => {
        e.preventDefault();
        const raw = e.dataTransfer.getData("text/oviz-state");
        const from = raw === "" ? NaN : Number(raw);
        card.dataset.over = "false";
        if (Number.isInteger(from) && from >= 0 && from !== i) this.move(from, i);
      });
    }
    return card;
  }

  cardMenu(anchor, i) {
    const it = this.project.items[i];
    this.ui.menu(anchor, [
      { label: "Go to view", icon: "target", run: () => this.goTo(i) },
      { label: "Update its camera and layers", icon: "camera", shortcut: it === this.current ? "⇧N" : undefined, run: () => this.update(i) },
      { label: "Rename…", icon: "edit", run: () => this.rename(i) },
      { label: "Edit caption…", icon: "edit", run: () => this.editCaption(i) },
      { label: it.camera === "keep" ? "Camera: keep current" : "Camera: fly to saved", icon: "follow", run: () => { it.camera = it.camera === "keep" ? "follow" : "keep"; this.changed(); } },
      { label: "Transition…", icon: "play", run: () => this.editTransition(i) },
      { label: "Duplicate", icon: "copy", run: () => this.duplicate(i) },
      ...(i > 0 ? [{ label: "Move earlier", icon: "stepBack", run: () => this.move(i, i - 1) }] : []),
      ...(i < this.project.items.length - 1 ? [{ label: "Move later", icon: "stepFwd", run: () => this.move(i, i + 1) }] : []),
      "-",
      { label: "Delete", icon: "trash", run: () => this.remove(i) },
    ], { title: it.name, above: true, align: "left" });
  }

  /** How the story flies into this view: its own length and easing, or the story's. */
  editTransition(i) {
    const it = this.project.items[i];
    const def = this.project.defaultTransition;
    const own = !!it.transition;
    const cur = { duration_ms: it.transition?.duration_ms ?? def.duration_ms, easing: it.transition?.easing ?? def.easing };
    const apply = () => { it.transition = { ...cur }; this.changed(); };
    const body = h("div", { class: "ov-dialog-grid" },
      h("div", { class: "ov-note" }, own ? "This view has its own transition." : "This view uses the story's transition until you change it here."),
      slider({ label: "Length", min: 0, max: 20, step: 0.1, value: cur.duration_ms / 1000, format: (x) => `${x.toFixed(1)} s`, onChange: (x) => { cur.duration_ms = Math.round(x * 1000); apply(); } }),
      select({ label: "Easing", value: cur.easing, options: [
        { value: "easeInOutCubic", label: "Smooth (ease in and out)" }, { value: "easeInOutQuad", label: "Gentle" },
        { value: "easeOutCubic", label: "Ease out" }, { value: "linear", label: "Linear" },
      ], onChange: (x) => { cur.easing = x; apply(); } }),
      h("div", null, h("button", { class: "ov-btn ov-btn--ghost", type: "button", onclick: () => { it.transition = null; this.changed(); this.ui.closeSheet(); } }, "Use the story's transition")));
    this.ui.sheet(`Transition · ${it.name}`, body);
  }

  timingMenu(anchor) {
    const dt = this.project.defaultTransition;
    const body = h("div", { class: "ov-pop-body" },
      slider({ label: "Transition length", min: 0, max: 20, step: 0.1, value: dt.duration_ms / 1000, format: (x) => `${x.toFixed(1)} s`, onChange: (x) => { dt.duration_ms = Math.round(x * 1000); this.changed(); } }),
      toggle({ label: "Autosave drafts in this browser", checked: this.project.autosave !== false, onChange: (x) => { this.project.autosave = x; this.changed(); } }),
    );
    this.ui.menu(anchor, [{ body }], { title: "Story settings", above: true });
  }

  // ------------------------------------------------------------ editing

  /**
   * N: a new view from the 3D view you see, after the view you are on. It
   * starts without that view's words and drawings (boxes kept on new views
   * come along); the plots you have open come along, like the layers. Off any
   * view, it keeps what is on the figure. The N key saves quietly (classic);
   * the button opens the story.
   */
  async add({ open = true } = {}) {
    if (this.readOnly) return;
    const v = this.viewer;
    this.settleEdits();
    // A transition in flight would be captured half-blended: land it first.
    if (this.running) this.cancel();
    const from = this.current;
    const state = captureState(v, this.sky);
    if (from) Object.assign(state.ext, newViewContent(this.blankContent(), state.ext));
    const at = from ? this.project.items.indexOf(from) + 1 : this.project.items.length;
    const it = { id: uid(), name: this.autoName(state, at + 1), caption: "", thumb: "", camera: "follow", transition: null, state };
    this.project.items.splice(at, 0, it);
    this.active = at;
    this.setOwner(it);
    if (from) this.showContent(state.ext);
    it.thumb = await this.thumbnail();
    this.changed();
    if (open && this.el.dataset.open !== "true") this.toggle(true);
    const undo = () => {
      this.remove(this.project.items.indexOf(it), { silent: true });
      // Back on the view it was made from, with its words.
      if (from && this.project.items.includes(from) && !this.current) {
        this.active = this.project.items.indexOf(from);
        this.setOwner(from);
        this.markActive();
        this.showContent(from.state.ext, { ms: 0 });
      }
    };
    this.ui.toast(from ? `New view ${at + 1}` : `Saved view ${at + 1}`, { icon: icon("bookmark"), action: { label: "Undo", run: undo } });
  }

  autoName(state, n) {
    const t = this.viewer.timeline.frameToTime(state.time.frame);
    const when = Math.abs(t) < 1e-6 ? "today" : this.ui.formatTime(t);
    const sel = this.ui.selection && this.ui.selection.kind !== "member" ? this.viewer.describeObject(this.ui.selection.trace, this.ui.selection.index)?.name : "";
    const where = state.view.mode === "sky" ? "Sky" : sel || "Galaxy";
    return `${where}, ${when}`.replace(/^./, (c) => c.toUpperCase()) || `View ${n}`;
  }

  /**
   * A view takes the camera, time and layers you see now (and the plots, on
   * the view you are on). Another view keeps its own words, drawings and
   * plots, and becomes the view you are on.
   */
  async update(i) {
    const it = this.project.items[i];
    if (!it || this.readOnly) return;
    this.settleEdits();
    if (this.running) this.cancel();
    const mine = it === this.current;
    const state = captureState(this.viewer, this.sky);
    if (!mine) {
      const blank = this.blankContent();
      for (const k of Object.keys(blank)) state.ext[k] = cloneJson(it.state.ext?.[k] ?? blank[k]);
    }
    it.state = state;
    this.active = i;
    this.setOwner(it);
    this.markActive();
    if (!mine) this.showContent(state.ext);
    it.thumb = await this.thumbnail();
    this.changed();
    this.ui.toast(`Updated “${it.name}”`, { icon: icon("camera") });
  }

  /** Shift+N: the view you are on takes the camera, time and layers you see now. */
  updateCurrent() {
    if (this.readOnly) return Promise.resolve();
    const it = this.current;
    if (!it) {
      this.ui.toast("You are not on a view: N saves this one as a new view");
      return Promise.resolve();
    }
    return this.update(this.project.items.indexOf(it));
  }

  /**
   * Esc: off the view you are on. Its words, drawings and plots leave the
   * figure (the view keeps them); the 3D stays as it is.
   */
  leave() {
    if (this.readOnly || this.presenting) return false;
    this.settleEdits();
    if (this.running) this.cancel({ keepCamera: true });
    const it = this.current;
    if (!it) return false;
    this.active = -1;
    this.setOwner(null);
    this.markActive();
    this.renderPresenter();
    this.showContent(this.blankContent());
    this.ui.toast(`Left “${it.name}”`, { action: { label: "Back", run: () => { const i = this.project.items.indexOf(it); if (i >= 0) this.goTo(i); } } });
    return true;
  }

  // ------------------------------------------------------------ what views put on the figure

  /** The view you are on: words written and drawings made on the figure go into it. */
  get current() {
    return this.owner && this.project.items.includes(this.owner) ? this.owner : null;
  }

  setOwner(it) {
    this.owner = it || null;
    this.ui.text?.syncHint?.();
  }

  /**
   * The figure off any view: its own words (as it opened, usually none), its
   * own drawing (what was drawn off any view), the tool panels open now, and
   * no plots.
   */
  blankContent() {
    const x = this.viewer.stateExtensions;
    const home = this.homeState?.ext || {};
    const out = {};
    if (x.has("text")) out.text = cloneJson(home.text || { version: 1, items: [] });
    const drawn = this.figureLevel.annotations ?? home.annotations;
    if (x.has("annotations") && drawn) out.annotations = cloneJson(drawn);
    if (x.has("widgets")) out.widgets = this.toolPanels(x.get("widgets").capture());
    if (x.has("stage")) out.stage = null;
    return out;
  }

  /** Open tool panels stay with the figure; a talk's plots (quiet widgets) go with their view. */
  toolPanels(w) {
    const defs = this.ui.widgets?.defs;
    const open = Object.fromEntries(Object.entries(w?.open || {}).filter(([id]) => !defs?.get(id)?.quiet));
    return Object.keys(open).length ? { open } : null;
  }

  /** The figure's own drawing (what saving keeps as the figure's): on a view, the view keeps what is drawn there. */
  figureContent(key) {
    return this.current ? this.blankContent()[key] ?? null : undefined;
  }

  /** Put a view's words, drawings and plots on the figure (or take them off), leaving the 3D as it is. */
  showContent(ext, { ms = 420 } = {}) {
    const v = this.viewer;
    this.endContentFade();
    const keys = CONTENT.filter((k) => v.stateExtensions.has(k) && ext && k in ext);
    const reduce = window.matchMedia?.("(prefers-reduced-motion: reduce)").matches;
    const steps = [];
    const later = [];
    for (const k of keys) {
      const x = v.stateExtensions.get(k);
      const tr = ms > 0 && !reduce ? x.transition?.(x.capture(), ext[k] ?? null) : null;
      if (tr?.step) { steps.push(tr); later.push(k); } else x.apply(cloneJson(ext[k] ?? null));
    }
    const land = () => { for (const k of later) v.stateExtensions.get(k).apply(cloneJson(ext[k] ?? null)); };
    if (!steps.length) return;
    const start = performance.now();
    let off = null;
    const finish = () => {
      if (this._contentFade !== finish) return;
      this._contentFade = null;
      off?.();
      window.removeEventListener("pointerdown", finish, true);
      window.removeEventListener("keydown", finish, true);
      land();
      v.renderer.release("content-fade");
    };
    this._contentFade = finish;
    off = v.addAnimator((now) => {
      const raw = clamp((now - start) / ms, 0, 1);
      for (const s of steps) s.step(easeIO(raw), raw);
      if (raw >= 1) finish();
    });
    // Any press lands it first, so typing or a drag never meets words on their way out.
    window.addEventListener("pointerdown", finish, true);
    window.addEventListener("keydown", finish, true);
    v.renderer.hold("content-fade");
  }

  endContentFade() {
    this._contentFade?.();
  }

  /** Words being typed land in the view they were typed on before anything moves on. */
  settleEdits() {
    this.endContentFade();
    this.ui.text?.endEdit?.();
    this.ui.annotate?.commitEditor?.();
  }

  /**
   * Words or drawings changed on the figure: they are the view's you are on.
   * A change to a kept box carries on to the views after it that still show
   * it as it was.
   */
  contentEdited(key) {
    const x = this.readOnly || this._contentFade ? null : this.viewer.stateExtensions.get(key);
    if (!x) return;
    const it = this.current;
    // Off any view, a drawing is the figure's own: new views and leaving a view show it.
    if (!it) {
      if (key === "annotations") this.figureLevel.annotations = x.capture();
      return;
    }
    const now = x.capture();
    const before = it.state.ext?.[key] ?? null;
    if (JSON.stringify(before) === JSON.stringify(now ?? null)) return;
    it.state.ext = { ...(it.state.ext || {}), [key]: now };
    if (key === "text") {
      const later = this.project.items.slice(this.project.items.indexOf(it) + 1);
      propagateKept(before, now, later.map((y) => y.state.ext?.text ?? null)).forEach((d, j) => {
        if (d) later[j].state.ext = { ...(later[j].state.ext || {}), text: d };
      });
    }
    this.touched();
  }

  /** A view changed, the list did not: keep it and say so (no redraw of the cards). */
  touched() {
    this.dirty = true;
    this.status.textContent = "Unsaved changes · autosaved in this browser";
    this.saveDraft();
    this.presenter.dataset.quiet = String(this.project.items.some((y) => y.state?.ext?.text?.items?.length));
    this.emitDom("oviz:states-changed", { count: this.project.items.length });
  }

  rename(i, nameEl) {
    const it = this.project.items[i];
    const input = h("input", { class: "ov-input", value: it.name, "aria-label": "View name" });
    const target = nameEl || this.strip.children[i]?.querySelector(".ov-card-name");
    if (!target) return;
    target.replaceChildren(input);
    input.focus();
    input.select();
    let finished = false;
    const done = (commit) => {
      // Re-rendering removes the input, which fires blur: finish only once.
      if (finished) return;
      finished = true;
      if (commit && input.value.trim()) { it.name = input.value.trim(); this.changed(); }
      else this.render();
    };
    input.addEventListener("keydown", (e) => {
      e.stopPropagation();
      if (e.key === "Enter") done(true);
      if (e.key === "Escape") done(false);
    });
    input.addEventListener("blur", () => done(true));
  }

  editCaption(i) {
    const it = this.project.items[i];
    const ta = h("textarea", { class: "ov-input", rows: "4", style: { height: "auto", padding: "10px", lineHeight: "1.5" } }, it.caption || "");
    ta.addEventListener("keydown", (e) => e.stopPropagation());
    const save = h("button", { class: "ov-btn ov-btn--primary", type: "button", onclick: () => { it.caption = ta.value.trim(); this.changed(); this.ui.closeSheet(); } }, "Save caption");
    this.ui.sheet(`Caption · ${it.name}`, h("div", { class: "ov-dialog-grid" },
      h("div", { class: "ov-note" }, "Shown under the view title while presenting."), ta, h("div", null, save)));
    setTimeout(() => ta.focus(), 30);
  }

  /** Edit the list while the same view (if any) stays the active one. */
  keepActive(fn) {
    const cur = this.project.items[this.active];
    fn();
    this.active = cur ? this.project.items.indexOf(cur) : -1;
  }

  duplicate(i) {
    const it = cloneJson(this.project.items[i]);
    it.id = uid();
    it.name = `${it.name} (copy)`;
    this.keepActive(() => this.project.items.splice(i + 1, 0, it));
    this.changed();
  }

  move(from, to) {
    const items = this.project.items;
    this.keepActive(() => {
      const [it] = items.splice(from, 1);
      items.splice(to, 0, it);
    });
    this.changed();
  }

  remove(i, { silent = false } = {}) {
    if (i < 0 || i >= this.project.items.length) return;
    let it = null;
    this.keepActive(() => { [it] = this.project.items.splice(i, 1); });
    // Its words stay on the figure, on no view, until you go to another.
    const wasOwner = it === this.owner;
    if (wasOwner) this.setOwner(null);
    this.changed();
    if (!silent) {
      this.ui.toast(`Deleted “${it.name}”`, { action: { label: "Undo", run: () => {
        this.keepActive(() => this.project.items.splice(Math.min(i, this.project.items.length), 0, it));
        if (wasOwner && !this.current && this.active < 0) {
          this.active = this.project.items.indexOf(it);
          this.setOwner(it);
        }
        this.changed();
      } } });
    }
  }

  changed() {
    this.dirty = true;
    this.render();
    this.saveDraft();
    this.renderPresenter();
    this.emitDom("oviz:states-changed", { count: this.project.items.length });
  }

  /** DOM events for pages that embed the figure (classic Oviz fired these too). */
  emitDom(type, detail) {
    try { this.ui.root.dispatchEvent(new CustomEvent(type, { detail, bubbles: true })); } catch (_) { /* old browsers */ }
  }

  async thumbnail() {
    // Reading the frame back from the GPU stalls it: not while presenting.
    if (this.presenting) return "";
    const v = this.viewer;
    const r = v.renderer;
    try {
      const W = 320, H = 180;
      const c = document.createElement("canvas");
      c.width = W; c.height = H;
      const ctx = c.getContext("2d");
      ctx.fillStyle = "#000";
      ctx.fillRect(0, 0, W, H);
      const src = r.canvas;
      const scale = Math.max(W / src.width, H / src.height);
      const sw = W / scale, sh = H / scale;
      const sx = (src.width - sw) / 2, sy = (src.height - sh) / 2;
      if (v.state.view.mode === "sky" && this.sky?.sky.ready && v.state.sky.backgroundVisible) {
        const bg = document.createElement("canvas");
        bg.width = src.width; bg.height = src.height;
        await this.sky.sky.drawInto(bg.getContext("2d"), bg.width, bg.height);
        ctx.drawImage(bg, sx, sy, sw, sh, 0, 0, W, H);
      }
      r.render();
      ctx.drawImage(src, sx, sy, sw, sh, 0, 0, W, H);
      return c.toDataURL("image/jpeg", 0.78);
    } catch (err) {
      return "";
    }
  }

  // ------------------------------------------------------------ navigation

  /**
   * The user took the camera mid-transition: land every other property now
   * and leave the camera where it is. (A 3D↔Sky transition lands exactly,
   * camera included, so Sky registration holds; "keep" views never held
   * the camera, so they carry on.)
   */
  takeover() {
    const r = this.running;
    if (!r || r.transition.keepCamera) return;
    this.cancel({ keepCamera: !r.transition.modeChange });
  }

  cancel({ keepCamera = false } = {}) {
    if (!this.running) return;
    const r = this.running;
    this.running = null;
    r.off();
    const pose = keepCamera ? clonePose(this.viewer.renderer.camera.pose) : null;
    r.transition.finish();
    if (pose) {
      Object.assign(this.viewer.renderer.camera.pose, pose);
      this.viewer.state.view.pose = this.viewer.renderer.camera.pose;
      // Stopped mid-flight: the view's anchor holds only if the camera is on it.
      this.viewer.reconcileAnchor?.();
    }
    this.viewer.renderer.release("state-transition");
    // An interrupted transition still arrives: fire the same events so the
    // view mode, panels and Sky layers reflect the applied State.
    this.afterArrive(r.transition);
    r.resolve();
  }

  goTo(i, { instant = false } = {}) {
    const items = this.project.items;
    if (!items.length) return Promise.resolve();
    i = ((i % items.length) + items.length) % items.length;
    const it = items[i];
    const v = this.viewer;
    this.settleEdits();
    // Rapid next/previous: the new flight starts from wherever the camera
    // is now, instead of snapping to the interrupted view first.
    if (this.running) this.cancel({ keepCamera: !this.running.transition.modeChange });
    this.active = i;
    this.markActive();
    this.renderPresenter();
    v.timeline.pause();
    const keepCamera = it.camera === "keep";
    // A 3D view that leaves its heading free is reached from the side the camera is already on.
    const pose = it.state.view?.pose;
    const free = it.present?.free_heading && pose && it.state.view.mode !== "sky" && v.state.view.mode !== "sky";
    const target = free ? { ...it.state, view: { ...it.state.view, pose: { ...pose, yaw: v.pose.yaw } } } : it.state;
    const transition = makeTransition(v, this.sky, target, { keepCamera });
    const spec = it.transition || this.project.defaultTransition;
    const reduce = window.matchMedia?.("(prefers-reduced-motion: reduce)").matches;
    const dur = instant || reduce ? 0 : Math.max(0, spec.duration_ms) * (transition.modeChange ? 1.35 : 1);
    const ease = easing(spec.easing);
    if (this.presenting) this.renderProgress(dur);
    v.emit("state-transition-start", { index: i, id: it.id });
    this._target = { index: i + 1, id: it.id };
    return this.runTransition(transition, dur, ease);
  }

  /**
   * Apply any captured State (the public `applyState`): a smooth transition
   * by default, or `{ instant: true }`. No saved view becomes active.
   */
  applyState(state, { instant = false, duration_ms: ms, easing: easeName, keepCamera = false } = {}) {
    if (!state || typeof state !== "object" || !state.view) return Promise.resolve();
    const v = this.viewer;
    this.settleEdits();
    if (this.running) this.cancel({ keepCamera: !this.running.transition.modeChange });
    this.active = -1;
    this.markActive();
    v.timeline.pause();
    const transition = makeTransition(v, this.sky, state, { keepCamera });
    const spec = this.project.defaultTransition;
    const reduce = window.matchMedia?.("(prefers-reduced-motion: reduce)").matches;
    const dur = instant || reduce ? 0 : Math.max(0, Number(ms ?? spec.duration_ms) || 0) * (transition.modeChange ? 1.35 : 1);
    return this.runTransition(transition, dur, easing(easeName || spec.easing));
  }

  /** Animate a transition over `dur` ms; resolves once it has arrived exactly. */
  runTransition(transition, dur, ease) {
    const v = this.viewer;
    const which = this._target || { index: null, id: null };
    this._target = null;
    this.moveStarted();
    this.emitDom("oviz:transition-start", which);
    return new Promise((resolve0) => {
      const resolve = () => { this.moveEnded(); this.emitDom("oviz:transition-end", which); resolve0(); };
      if (dur <= 0) {
        transition.finish();
        this.afterArrive(transition);
        resolve();
        return;
      }
      const start = performance.now();
      const off = v.addAnimator((now) => {
        const raw = clamp((now - start) / dur, 0, 1);
        transition.step(ease(raw), raw);
        if (raw >= 1) {
          this.running = null;
          off();
          transition.finish();
          v.renderer.release("state-transition");
          this.afterArrive(transition);
          resolve();
        }
      });
      v.renderer.hold("state-transition");
      this.running = { off, transition, resolve };
    });
  }

  afterArrive(transition) {
    const v = this.viewer;
    // Views imported without a thumbnail get one the first time they are visited.
    const it = this.project.items[this.active];
    // What you write now goes into the view you arrived at (none for the original view).
    this.setOwner(it);
    // (Not while presenting: reading the frame back stalls it, and no thumbnails show.)
    if (it && !it.thumb && !this.presenting) {
      setTimeout(async () => {
        if (this.running || this.presenting || this.project.items[this.active] !== it) return;
        it.thumb = await this.thumbnail();
        this.render();
      }, 250);
    }
    const mode = transition.to.view.mode;
    v.emit("viewmode", { mode, from: transition.from.view.mode });
    v.emit("viewmode-settled", { mode });
    v.emit("state-applied", {});
    v.emit("time", v.timeline);
    this.ui.renderColorbars();
    this.ui.layers.render();
    this.ui.syncViewSeg();
  }

  markActive() {
    [...this.strip.querySelectorAll(".ov-card")].forEach((c, j) => { c.dataset.active = String(j === this.active); });
  }

  // A step by hand pauses a story that is playing.
  next() { this.pause(); return this.goTo(this.active + 1); }
  previous() { this.pause(); return this.goTo(this.active < 0 ? 0 : this.active - 1); }

  /** Back to the figure as it opened (classic "Original"), with the usual transition. */
  goHome({ instant = false } = {}) {
    if (!this.homeState) return Promise.resolve();
    const v = this.viewer;
    this.settleEdits();
    if (this.running) this.cancel({ keepCamera: !this.running.transition.modeChange });
    this.active = -1;
    this.markActive();
    this.renderPresenter();
    v.timeline.pause();
    const t = makeTransition(v, this.sky, this.homeState);
    const reduce = window.matchMedia?.("(prefers-reduced-motion: reduce)").matches;
    const spec = this.project.defaultTransition;
    const dur = instant || reduce ? 0 : Math.max(0, spec.duration_ms) * (t.modeChange ? 1.35 : 1);
    v.emit("state-transition-start", { index: -1, id: "original" });
    this._target = { index: 0, id: "original" };
    return this.runTransition(t, dur, easeIO);
  }

  // ------------------------------------------------------------ presentation
  //
  // One sentence at the top (the view's caption, else its name) over a soft
  // shade. At the bottom, a previous, a play or pause and a next button above
  // the progress bars. A story can play by itself: once the move into a view
  // has ended the view is held, then the story goes on to the next, and it
  // stops on the last.

  buildPresenter() {
    const ui = this.ui;
    this.playing = false;
    this.moving = false;
    this.pTitle = h("div", { class: "ov-present-title" });
    this.pCaption = h("div", { class: "ov-present-caption" });
    this.pDots = h("div", { class: "ov-present-dots" });
    this.pPrev = h("button", { class: "ov-present-btn", type: "button", "aria-label": "Previous view", title: "Previous view (←)", onclick: () => this.previous() },
      presentDrawing("m12.5 4.5-5.5 5.5 5.5 5.5"));
    this.pNext = h("button", { class: "ov-present-btn", type: "button", "aria-label": "Next view", title: "Next view (→)", onclick: () => this.next() },
      presentDrawing("m7.5 4.5 5.5 5.5-5.5 5.5"));
    this.pPlay = h("button", { class: "ov-present-btn ov-present-btn--play", type: "button", onclick: () => (this.playing ? this.pause() : this.play()) },
      presentDrawing("M7.2 4.6v10.8l8.4-5.4z", "play"), presentDrawing("M7 4.8v10.4M13 4.8v10.4", "pause"));
    this.pControls = h("div", { class: "ov-present-controls", role: "group", "aria-label": "Playback" }, this.pPrev, this.pPlay, this.pNext);
    this.pExit = h("button", { class: "ov-btn ov-btn--ghost ov-btn--sm", type: "button", onclick: () => this.present(false) }, this.readOnly ? "Explore" : "Exit", kbd("Esc"));
    // The time of the view, shown away from the present day.
    this.pTime = h("div", { class: "ov-present-time", "aria-live": "off" });
    this.pText = h("div", { class: "ov-present-text" }, this.pTitle, this.pCaption, this.pTime, this.pDots);
    // The story's references, beside the view that asks for them.
    this.pReferences = h("aside", { class: "ov-present-references" });
    const refs = this.project.present?.references || [];
    if (refs.length) {
      this.pReferences.append(h("h2", null, "References"),
        h("dl", null, refs.map(([what, who]) => h("div", null, h("dt", null, what), h("dd", null, who)))));
    }
    this.presenter = h("div", { class: "ov-present", "data-open": "false", role: "region", "aria-label": "Presentation" },
      this.pText,
      this.pControls,
      this.pReferences,
      h("div", { class: "ov-present-exit" }, this.pExit));
    // Story-style progress along the bottom; the current segment fills while
    // the camera flies to the view and, while the story plays, while it is held.
    this.pProgress = h("div", { class: "ov-present-progress", "data-open": "false", role: "group", "aria-label": "Views" });
    this.pProgress.addEventListener("click", () => this.pause(), true);
    ui.ui.append(this.presenter, this.pProgress);
    // A view's own key (a dot of each colour and its name) sits in the
    // viewer's corner, just above the scale bar, and so moves with it.
    this.pKey = h("ul", { class: "ov-present-key", hidden: true });
    ui.bottomLeft?.prepend(this.pKey);
    // A view that carries its own words (text mode) speaks for itself: the
    // buttons tuck away and return when the pointer moves.
    this.presenter.dataset.idle = "true";
    let idleTimer = 0;
    // In a talk the progress, key and scale rest with it, so only the view shows.
    const talkIdle = (idle) => {
      if (this.presenter.dataset.quiet === "true") ui.root.dataset.talkIdle = String(idle);
    };
    const wake = () => {
      if (!this.presenting) return;
      this.presenter.dataset.idle = "false";
      talkIdle(false);
      clearTimeout(idleTimer);
      idleTimer = setTimeout(() => { this.presenter.dataset.idle = "true"; talkIdle(true); }, 2600);
    };
    ui.root.addEventListener("pointermove", wake, { passive: true });
    for (const el of [this.pControls, this.pProgress]) {
      el.addEventListener("pointerenter", () => clearTimeout(idleTimer));
      el.addEventListener("pointerleave", wake);
    }
    const tl = this.viewer.timeline;
    this.pTime.hidden = true;
    tl.on(() => { if (this.presenting) this.syncPresenterTime(); });
    window.addEventListener("resize", () => { if (this.presenting) requestAnimationFrame(() => this.liftKey()); });
    // A touch on the picture pauses a story that is playing.
    this.viewer.on("user-camera", () => this.pause());
    this.showPlaying();
  }

  /** The time shows only away from the present day, and runs during a move. */
  syncPresenterTime() {
    const tl = this.viewer.timeline;
    if (tl.count <= 1) return;
    const t = tl.time;
    const away = Math.abs(t) > 1e-6;
    if (away) this.pTime.textContent = `${Math.abs(t).toFixed(Math.abs(t) >= 100 ? 0 : 1)} Myr ${t < 0 ? "ago" : "from now"}`;
    this.pTime.hidden = !away;
  }

  present(on, { startAt = null, instant = false } = {}) {
    const items = this.project.items;
    if (on && !items.length) return;
    if (!on) this.pause();
    this.presenting = on;
    // The story builds the samples its own runs through time need (warmNextRun).
    this.viewer.kdeHoldPrefetch = on;
    this.ui.root.dataset.presenting = String(on);
    this.presenter.dataset.open = String(on);
    this.pProgress.dataset.open = String(on);
    this.presenter.dataset.idle = "true";
    // A talk opens at rest: its progress and key show once the pointer moves.
    if (on && this.isTalk()) this.ui.root.dataset.talkIdle = "true";
    else delete this.ui.root.dataset.talkIdle;
    this.ui.setZen(on);
    this.ui.syncSlideContent?.();
    this.ui.updateScale?.();
    // The key shows only the layers in view while presenting.
    this.ui.legend?.render();
    if (!on) {
      cancelAnimationFrame(this._timeFrame);
      this.renderPresenter();
      this.liftKey();
    }
    if (on) {
      this.toggle(false);
      // A story that asks for it plays from the first time it is shown, unless
      // the reader has asked their system for less motion.
      const still = window.matchMedia?.("(prefers-reduced-motion: reduce)").matches;
      if (this.project.present?.autoplay && !this._begun && !still) {
        this._begun = true;
        this.setPlaying(true);
      }
      const i = startAt ?? (this.active >= 0 ? this.active : 0);
      this.goTo(i, { instant });
      this.renderPresenter();
      this.syncPresenterTime();
    }
  }

  renderPresenter() {
    const items = this.project.items;
    const it = items[this.active];
    const changed = this._shown !== it;
    this._shown = it;
    // A story whose views carry their own words is a talk: its buttons show
    // only while the pointer moves, and a view with words has no sentence.
    const quiet = this.isTalk();
    this.presenter.dataset.quiet = String(quiet);
    this.presenter.dataset.ownWords = String(!!it?.state?.ext?.text?.items?.length);
    // One sentence: the view's caption, else its name.
    const caption = String(it?.caption || "");
    this.pTitle.textContent = it ? it.name : "";
    const named = this.project.present?.names !== false;
    this.pTitle.hidden = !!caption || quiet || !named;
    // No sentence (no caption, and a story that does not show names): no shade for one.
    this.presenter.dataset.silent = String(!caption && !named);
    fillMarked(this.pCaption, caption, (name) => this.wordColour(name));
    this.pCaption.hidden = !caption;
    clear(this.pDots);
    items.forEach((x, j) => {
      const d = h("button", { class: "ov-present-dot", type: "button", "aria-label": `Go to ${x.name}`, "aria-current": j === this.active ? "step" : null, onclick: () => this.goTo(j) });
      this.pDots.append(d);
    });
    // The sentence comes in with each new view, unless that view repeats it.
    if (changed && this.presenting && !(caption && caption === this._said)) {
      this.pText.classList.remove("ov-anim");
      void this.pText.offsetWidth;
      this.pText.classList.add("ov-anim");
    }
    this._said = caption;
    // A view's own key stands in for the figure's key and colour bars.
    const rows = (this.presenting && it?.present?.key) || [];
    this.pKey.replaceChildren(...rows.map(([colour, name]) => h("li", null, h("i", { style: { color: this.wordColour(colour) } }), name)));
    this.pKey.hidden = !rows.length;
    const root = this.ui.root;
    root.dataset.presentKey = String(rows.length > 0);
    root.dataset.presentReferences = String(!!this.presenting && !!it?.present?.references && this.pReferences.childElementCount > 0);
    this.renderProgress();
    requestAnimationFrame(() => this.liftKey());
  }

  /** A story whose views carry their own words (text mode) is a talk. */
  isTalk() {
    return this.project.items.some((x) => x.state?.ext?.text?.items?.length);
  }

  /** The colour of a name used in a caption or a key: the story's own, else a CSS colour. */
  wordColour(name) {
    return this.project.present?.words?.[name] || name;
  }

  /**
   * While presenting, the key and scale bar sit a little above the line of
   * the progress bars; where the buttons or the bars would cover them
   * (phones, narrow windows), they step up just above those.
   */
  liftKey() {
    const root = this.ui.root;
    const bl = this.ui.bottomLeft;
    const cur = parseFloat(root.style.getPropertyValue("--ov-key-lift")) || 0;
    let lift = 0;
    const host = bl?.offsetParent;
    if (this.presenting && host) {
      // The scale bar always clears the line of the progress bars, which it would read as part of.
      lift = 20;
      // Layout offsets ignore the lift's own (animating) transform.
      const hr = host.getBoundingClientRect();
      const left = hr.left + bl.offsetLeft, bottom = hr.top + bl.offsetTop + bl.offsetHeight;
      for (const el of [this.pControls, this.pProgress]) {
        const a = el.getBoundingClientRect();
        if (a.width && a.left < left + bl.offsetWidth && left < a.right) lift = Math.max(lift, Math.round(bottom - a.top + 10));
      }
    }
    if (lift !== cur) root.style.setProperty("--ov-key-lift", `${lift}px`);
  }

  /**
   * Draw the progress bars. `moveMs` is the length of the move into the
   * view on screen; while the story plays its bar fills over that move and
   * the hold that follows.
   */
  renderProgress(moveMs = null) {
    const fillMs = moveMs == null ? 0 : this.playing && !this.atLast() ? moveMs + this.holdOf() : moveMs;
    const items = this.project.items;
    if (this.pProgress.childElementCount !== items.length) {
      this.pProgress.replaceChildren(...items.map((x, j) => h("button", { class: "ov-present-seg", type: "button", "aria-label": `Go to ${x.name}`, onclick: () => this.goTo(j) }, h("span", null, h("i")))));
    }
    [...this.pProgress.children].forEach((seg, j) => {
      const fill = seg.querySelector("i");
      seg.setAttribute("aria-current", j === this.active ? "step" : "false");
      if (j === this.active && fillMs > 0) {
        fill.style.transition = "none";
        fill.style.width = "0%";
        void fill.offsetWidth;
        fill.style.transition = `width ${fillMs}ms linear`;
        fill.style.width = "100%";
      } else if (j !== this.active || !fill.style.width || moveMs != null) {
        fill.style.transition = "none";
        fill.style.width = j <= this.active ? "100%" : "0%";
      }
    });
  }

  // ------------------------------------------------------------ playing

  atLast() { return this.active >= this.project.items.length - 1; }

  /**
   * How long a view is held while the story plays, once the move into it
   * has ended (ms): what the view asks for, else the time to read its
   * sentence less that move, and never less than a good look.
   */
  holdOf(it = this.project.items[this.active]) {
    if (!it) return 5000;
    if (it.present?.hold_ms > 0) return it.present.hold_ms;
    const first = this.project.items[0] === it;
    const move = first ? 0 : (it.transition || this.project.defaultTransition).duration_ms;
    const words = plainCaption(it.caption).split(/\s+/).filter(Boolean).length;
    return Math.max(4000, 3000 + 450 * words - move);
  }

  showPlaying() {
    this.pPlay.dataset.playing = String(this.playing);
    this.pPlay.setAttribute("aria-label", this.playing ? "Pause" : "Play");
    this.pPlay.title = this.playing ? "Pause (Space)" : "Play (Space)";
  }

  setPlaying(on) {
    if (this.playing === on) return;
    this.playing = on;
    clearTimeout(this._holdTimer);
    this.showPlaying();
    if (on) return;
    // The bar of the view on screen stops filling: that view is here.
    const fill = this.pProgress.children[this.active]?.querySelector("i");
    if (fill) {
      fill.style.transition = "none";
      fill.style.width = "100%";
    }
  }

  /** Stop the story playing by itself (a step by hand, a touch on the picture and leaving do). */
  pause() { this.setPlaying(false); }

  /** Play the story from the view on screen; from the last view it starts again. */
  play() {
    if (this.playing || !this.presenting) return;
    this.setPlaying(true);
    if (!this.moving) this.goTo(this.atLast() ? 0 : this.active + 1);
  }

  /** While playing, hold the view on screen, then go on. */
  holdView() {
    clearTimeout(this._holdTimer);
    if (!this.playing || !this.presenting || this.moving) return;
    if (this.atLast()) this.pause();
    else this._holdTimer = setTimeout(() => this.goOn(), this.holdOf());
  }

  goOn() {
    if (!this.playing || !this.presenting) return;
    // A hidden page draws nothing: the view is held again once the page is back.
    if (document.hidden) document.addEventListener("visibilitychange", () => this.holdView(), { once: true });
    else this.goTo(this.active + 1);
  }

  /** A move between views began: the time readout runs with it. */
  moveStarted() {
    this.moving = true;
    // An event map runs smoothly through a move that changes the time.
    this.viewer.kdeBlend = true;
    clearTimeout(this._holdTimer);
    cancelAnimationFrame(this._timeFrame);
    if (!this.presenting) return;
    const tick = () => {
      this.syncPresenterTime();
      this._timeFrame = requestAnimationFrame(tick);
    };
    tick();
  }

  moveEnded() {
    this.moving = false;
    this.viewer.kdeBlend = false;
    cancelAnimationFrame(this._timeFrame);
    if (this.presenting) {
      this.syncPresenterTime();
      this.warmNextRun();
    }
    this.holdView();
  }

  /**
   * While a view is on screen, have the viewer build what the story's next
   * run through time will need: for each event map shown at either end of
   * the next move that changes the time, the samples between its two times.
   */
  warmNextRun() {
    const v = this.viewer;
    if (!v._kde?.size) return;
    const items = this.project.items;
    const timeOf = (it) => v.timeline.frameToTime(it.state.time?.frame ?? 0);
    const runs = [];
    for (let j = Math.max(this.active, 0) + 1; j < items.length && !runs.length; j++) {
      const a = items[j - 1], b = items[j];
      const ta = timeOf(a), tb = timeOf(b);
      if (!(Math.abs(ta - tb) > 1e-9)) continue;
      for (const { spec } of v._kde.values()) {
        const step = Number(spec.procedural?.sampleMyr) || 0;
        const shown = (it) => !!it.state.volumes?.[spec.stateKey]?.visible;
        if (!(step > 0) || !(shown(a) || shown(b))) continue;
        runs.push({ key: spec.key, from: Math.floor(Math.min(ta, tb) / step + 1e-9) * step, to: Math.ceil(Math.max(ta, tb) / step - 1e-9) * step });
      }
    }
    v.warmKde(runs);
  }

  onKey(e) {
    // (⌘S is caught before every handler: see attach.)
    if (e.metaKey || e.ctrlKey) return false;
    const k = e.key;
    if (this.presenting) {
      // Presentation keys: arrows move between views; Space plays or
      // pauses the story; Esc or P leaves.
      if (k === " ") { if (!e.repeat) { if (this.playing) this.pause(); else this.play(); } return true; }
      if (k === "ArrowRight" || k === "PageDown") { if (!e.repeat) this.next(); return true; }
      if (k === "ArrowLeft" || k === "PageUp") { if (!e.repeat) this.previous(); return true; }
      if (k === "Home") { this.pause(); this.goTo(0); return true; }
      if (k === "End") { this.pause(); this.goTo(this.project.items.length - 1); return true; }
      if (k === "Escape" || k === "p" || k === "P") { this.present(false); return true; }
      return false;
    }
    if (k === "p" || k === "P") {
      if (!this.project.items.length) this.ui.toast("Save a view with N first, then press P to present");
      else this.present(true);
      return true;
    }
    // N: a new view; Shift+N: the view you are on takes this camera.
    if ((k === "n" || k === "N") && !this.readOnly) {
      if (e.shiftKey) this.updateCurrent();
      else this.add({ open: false });
      return true;
    }
    if (k === "y" || k === "Y") { this.toggle(); return true; }
    return false;
  }

  // ------------------------------------------------------------ palette & commands

  paletteItems() {
    return this.project.items.map((it, i) => ({
      title: it.name,
      sub: plainCaption(it.caption) || `View ${i + 1}`,
      icon: "bookmark",
      hint: String(i + 1),
      run: () => this.goTo(i),
    }));
  }

  commands() {
    const list = [
      { title: "Present story", icon: "present", shortcut: "P", run: () => this.present(true) },
      { title: "Open views & story", icon: "bookmark", shortcut: "Y", run: () => this.toggle(true) },
      { title: "Go to the original view", sub: "The figure as it opened: camera, time, layers and Sky", icon: "home", keywords: "reset states story start initial first", run: () => this.goHome() },
    ];
    // ("Copy link to this view" carries the views already.)
    list.push(...this.linkMenuItems().slice(1).map((x) => ({ title: x.label, icon: x.icon, keywords: "share url link presentation story views", run: x.run })));
    if (!this.readOnly) {
      list.unshift({ title: "New view", sub: "From the 3D view you see; it starts without the words of the view you are on", icon: "plus", shortcut: "N", pinned: true, keywords: "save current view slide add", run: () => this.add() });
      list.push(
        { title: "Update this view", sub: "The view you are on takes the camera, time and layers you see", icon: "camera", shortcut: "⇧N", keywords: "update view slide camera", run: () => this.updateCurrent() },
        { title: "Save into another folder…", sub: "⌘S saves dated copies into the folder you pick", icon: "download", keywords: "save folder location where", run: () => this.saveDocument({ choose: true }) },
        { title: "Leave this view", sub: "Its words and plots leave the figure; the 3D stays", icon: "close", shortcut: "Esc", keywords: "leave exit view slide clear words", run: () => this.leave() },
      );
      list.push(...this.exportMenuItems().filter((x) => x !== "-").map((x) => ({ title: x.label, icon: x.icon, run: x.run })));
    }
    return list;
  }

  /**
   * Views that came with a shared link (see app/viewhash.js encodeViewsPart):
   * they replace the story for this visit, and autosave apart from the
   * views this browser keeps for the figure.
   */
  loadShared({ items, defaultTransition }) {
    if (!Array.isArray(items) || !items.length) return;
    this.sharedSession = true;
    this.project.items = items.map((it) => ({
      id: uid(), name: it.name, caption: it.caption || "", thumb: "",
      camera: it.camera === "keep" ? "keep" : "follow",
      transition: readTransition(it.transition), state: it.state,
    }));
    if (defaultTransition) this.project.defaultTransition = readTransition(defaultTransition, this.project.defaultTransition);
    this.active = -1;
    this.setOwner(null);
    this.dirty = false;
    this.ui.statesBtn.hidden = false;
    this.render();
    this.renderPresenter();
  }

  /** Links that carry the views: to explore them, or to open presenting them. */
  linkMenuItems() {
    const n = this.project.items.length;
    if (!n) return [];
    return [
      { label: "Copy link with these views", icon: "share", run: () => this.ui.copyViewLink() },
      { label: "Copy presentation link", icon: "present", run: () => this.ui.copyPresentationLink() },
    ];
  }

  exportMenuItems() {
    if (this.readOnly) return [];
    return [
      { label: "Save figure (editable)", icon: "download", shortcut: `${MOD === "⌘" ? "⌘" : "Ctrl"}S`, run: () => this.saveDocument() },
      { label: "Export presentation (present-only)", icon: "present", run: () => this.exportHtml({ presentOnly: true }) },
      { label: "Export current view only", icon: "camera", run: () => this.exportHtml({ currentOnly: true }) },
    ];
  }

  manifestForExport({ presentOnly = false, currentOnly = false } = {}) {
    const m = cloneJson(this.viewer.manifest);
    // Saved files reopen the way they were being viewed (theme and mode).
    m.viewer = { ...(m.viewer || {}), mode: this.ui.mode };
    // Plugins keep what belongs to the figure itself (what was drawn on it).
    for (const p of this.ui.plugins) p.exportManifest?.(m, { presentOnly, currentOnly });
    if (currentOnly) {
      const cur = captureState(this.viewer, this.sky);
      m.states = exportStatesBlock({ ...this.project, projectId: uid(), items: [{ id: uid(), name: "View", caption: "", thumb: "", camera: "follow", transition: null, state: cur }] }, { defaultMode: "edit" });
      m.states.apply_first_on_load = true;
      m.states.items_hidden = true;
      return m;
    }
    m.states = exportStatesBlock(this.project, { presentOnly, defaultMode: presentOnly ? "present" : "edit" });
    return m;
  }

  async exportHtml(opts = {}) {
    const m = this.manifestForExport(opts);
    const text = buildExportHtml(m, { theme: this.ui.theme, mode: this.ui.mode });
    const base = slugName(this.viewer.manifest.title || "oviz-figure");
    const suffix = opts.presentOnly ? "-presentation" : opts.currentOnly ? "-view" : "";
    const res = await saveHtml(text, `${base}${suffix}.html`);
    if (res.ok) this.ui.toast(`Exported ${res.name}`, { icon: icon("download") });
  }

  /**
   * Save the figure as a new file, named with the date and time, in its
   * folder (asked for once, then kept in this browser): every save is a new
   * version, and nothing is overwritten. `choose` asks for the folder again.
   * `win` is the window asking (the slides' presenter view says so itself).
   */
  async saveDocument({ win = window, choose = false } = {}) {
    if (this.readOnly) return { ok: false };
    this.settleEdits();
    // Each save carries its time, so a file opened later knows whether it is the latest.
    const before = this.project.savedAt;
    this.project.savedAt = new Date().toISOString();
    const m = this.manifestForExport({});
    const text = buildExportHtml(m, { theme: this.ui.theme, mode: this.ui.mode });
    const base = saveBase(ownFileName()) || slugName(this.viewer.manifest.title || "oviz-figure");
    let res;
    try {
      res = await saveToFolder(text, base, { key: `oviz.saves.${this.project.projectId}`, win, choose });
    } catch (err) {
      this.project.savedAt = before;
      throw err;
    }
    if (res.ok) {
      this.dirty = false;
      this.lastSave = { name: res.name, at: this.project.savedAt };
      // That file keeps up with the edits until the next ⌘S, so the newest file
      // is always the latest work, in any browser (see autosaveToFile).
      this.saveTarget = res.handle ? { handle: res.handle, name: res.name } : null;
      // The browser keeps this save as the latest: an older file or tab of this talk opened later shows it.
      this.flushDraft({ clean: true });
      this.render();
      const more = this.saveTarget ? " It keeps up with your edits until your next ⌘S." : "";
      if (win === window) this.ui.toast(`Saved as a new file: ${res.name}${res.folder ? ` (in ${res.folder})` : ""}.${more}`, { icon: icon("download"), ms: 6000 });
    } else this.project.savedAt = before;
    return res;
  }

  // ------------------------------------------------------------ drafts

  draftKey() {
    // Views opened from a shared link autosave apart from this browser's own.
    return `oviz.draft.${this.project.projectId}${this.sharedSession ? ".shared" : ""}`;
  }

  /**
   * Write the edits into the file the last ⌘S made (a few seconds after they
   * settle), so the newest file holds the latest work for any browser that
   * opens it. Only while the page may still write that file (granted at ⌘S,
   * for this session); else the edits wait in the browser for the next ⌘S.
   */
  scheduleFileAutosave() {
    if (!this.saveTarget || this.readOnly) return;
    clearTimeout(this._fileTimer);
    this._fileTimer = setTimeout(() => this.autosaveToFile(), 3000);
  }

  async autosaveToFile() {
    const target = this.saveTarget;
    if (!target || this.readOnly || !this.dirty) return;
    if (this._fileWriting) { this._fileAgain = true; return; }
    this._fileWriting = true;
    const edits = this._edits || 0;
    const before = this.project.savedAt;
    try {
      this.project.savedAt = new Date().toISOString();
      const text = buildExportHtml(this.manifestForExport({}), { theme: this.ui.theme, mode: this.ui.mode });
      if (!(await writeHtmlTo(target.handle, text))) {
        this.project.savedAt = before;
        this.status.textContent = "Unsaved changes · press ⌘S to save them to a file";
        return;
      }
      this.lastSave = { name: target.name, at: this.project.savedAt };
      if ((this._edits || 0) === edits) {
        this.dirty = false;
        this.flushDraft({ clean: true });
        this.status.textContent = `Saved to ${target.name}`;
      } else this.scheduleFileAutosave();
    } catch (_) {
      this.project.savedAt = before;
      this.status.textContent = "Unsaved changes · could not write the file: press ⌘S";
    } finally {
      this._fileWriting = false;
      if (this._fileAgain) { this._fileAgain = false; this.scheduleFileAutosave(); }
    }
  }

  saveDraft() {
    this._edits = (this._edits || 0) + 1;
    this.scheduleFileAutosave();
    if (this.readOnly || this.project.autosave === false) return;
    this.draftSaved = false;
    clearTimeout(this._draftTimer);
    this._draftTimer = setTimeout(() => this.flushDraft(), 300);
  }

  /** Write the draft now (IndexedDB, else localStorage); say so once if it fails. */
  flushDraft({ clean = false } = {}) {
    clearTimeout(this._draftTimer);
    if (this.readOnly || this.project.autosave === false || (!this.dirty && !clean)) return Promise.resolve();
    // `base`: the save these views start from; `clean`: they are that save exactly.
    const payload = {
      savedAt: Date.now(), items: this.project.items, defaultTransition: this.project.defaultTransition,
      base: this.project.savedAt || "", clean: clean && !this.dirty, savedAs: this.lastSave?.name || "",
    };
    return writeDraft(this.draftKey(), JSON.stringify(payload)).then((ok) => {
      this.draftSaved = ok;
      if (!ok && !this._draftWarned) {
        this._draftWarned = true;
        this.ui.toast(`Your views could not be autosaved in this browser: save the figure (${MOD === "⌘" ? "⌘" : "Ctrl"} S) to keep them`, { icon: icon("bookmark"), ms: 6000 });
      }
    });
  }

  clearDraft() {
    deleteDraft(this.draftKey());
  }

  async restoreDraft() {
    if (this.readOnly || this.project.autosave === false || this.sharedSession) return;
    const raw = await readDraft(this.draftKey());
    // A shared link's views arrived meanwhile: they win.
    if (!raw || this.sharedSession) return;
    try {
      const d = JSON.parse(raw);
      if (!Array.isArray(d.items)) return;
      // Views drafted before the figure gained layers never show them.
      for (const it of d.items) if (it?.state) fillUnknownLayers(it.state, this.homeState);
      // Any edit counts (captions, updated views, camera, timing), not only
      // the list of names.
      const same = JSON.stringify(d.items) === JSON.stringify(this.project.items)
        && (!d.defaultTransition || JSON.stringify(d.defaultTransition) === JSON.stringify(this.project.defaultTransition));
      const decision = draftDecision(d, this.project.savedAt, same);
      if (decision === "none") return;
      const backup = { items: this.project.items, transition: this.project.defaultTransition, savedAt: this.project.savedAt };
      const take = () => {
        this.project.items = d.items;
        if (d.base) this.project.savedAt = d.base;
        if (d.defaultTransition) this.project.defaultTransition = d.defaultTransition;
        this.active = -1;
        this.setOwner(null);
        this.dirty = !d.clean;
        if (d.clean) this.lastSave = { name: d.savedAs, at: d.base };
        this.render();
        this.renderPresenter();
      };
      const back = () => {
        this.project.items = backup.items;
        this.project.defaultTransition = backup.transition;
        this.project.savedAt = backup.savedAt;
        this.active = -1;
        this.setOwner(null);
        this.dirty = false;
        this.render();
        this.renderPresenter();
      };
      if (decision === "offer") {
        // This file is newer than what those edits started from (a later save, or changes made for you): it wins.
        this.ui.toast("This file is newer than the unsaved edits kept in this browser", {
          icon: icon("bookmark"), ms: 12000, action: { label: "Use those edits", run: take },
        });
        return;
      }
      take();
      if (decision === "latest") {
        this.ui.toast(`This is an older save: showing your latest${d.savedAs ? `, saved as ${d.savedAs}` : ""}`, {
          icon: icon("bookmark"), ms: 12000, action: { label: "Show this file", run: back },
        });
      } else {
        this.ui.toast("Restored your unsaved views from this browser", {
          icon: icon("bookmark"), ms: 6000, action: { label: "Discard", run: () => { back(); this.clearDraft(); } },
        });
      }
    } catch (_) { /* corrupt draft */ }
  }

  // ------------------------------------------------------------ public API

  /** A view by 1-based index, id or name; −1 when there is none. */
  indexOf(target) {
    const items = this.project.items;
    if (typeof target === "number") return target >= 1 && target <= items.length ? target - 1 : -1;
    return items.findIndex((x) => x.id === target || x.name === target);
  }

  api() {
    return {
      list: () => this.project.items.map((it, i) => ({ index: i + 1, id: it.id, name: it.name })),
      goTo: (target) => {
        if (target === "original") return this.goHome();
        const i = typeof target === "number" ? target - 1 : this.project.items.findIndex((x) => x.id === target || x.name === target);
        return i >= 0 && i < this.project.items.length ? this.goTo(i) : Promise.resolve();
      },
      original: (opts) => this.goHome(opts),
      next: () => this.next(),
      previous: () => this.previous(),
      add: () => this.add({ open: false }),
      // The view you are on (1-based; 0 off any view), leaving it, and updating its camera.
      current: () => (this.current ? this.project.items.indexOf(this.current) + 1 : 0),
      leave: () => this.leave(),
      updateCurrent: () => this.updateCurrent(),
      // Editing by 1-based index, id or name (classic Oviz.get(id).states).
      update: (target) => { const i = this.indexOf(target); return i >= 0 ? this.update(i) : Promise.resolve(); },
      rename: (target, name) => { const i = this.indexOf(target); if (i >= 0 && String(name || "").trim()) { this.project.items[i].name = String(name).trim(); this.changed(); } },
      duplicate: (target) => { const i = this.indexOf(target); if (i >= 0) this.duplicate(i); },
      move: (target, to) => { const i = this.indexOf(target); const j = Number(to) - 1; if (i >= 0 && Number.isInteger(j) && j >= 0 && j < this.project.items.length) this.move(i, j); },
      remove: (target) => { const i = this.indexOf(target); if (i >= 0) this.remove(i, { silent: true }); },
      setCameraBehavior: (target, behavior) => { const i = this.indexOf(target); if (i >= 0) { this.project.items[i].camera = behavior === "keep" ? "keep" : "follow"; this.changed(); } },
      save: () => this.saveDocument(),
      activeIndex: () => (this.active >= 0 ? this.active + 1 : 0),
      capture: () => captureState(this.viewer, this.sky),
      present: (on = true) => this.present(on),
      exportHtml: (opts = {}) => (opts.download === false ? buildExportHtml(this.manifestForExport(opts), { theme: this.ui.theme }) : this.exportHtml(opts)),
    };
  }
}

/** A 20 × 20 line drawing for a presenter button. */
function presentDrawing(d, name = "") {
  const NS = "http://www.w3.org/2000/svg";
  const svg = document.createElementNS(NS, "svg");
  const path = document.createElementNS(NS, "path");
  svg.setAttribute("viewBox", "0 0 20 20");
  svg.setAttribute("aria-hidden", "true");
  if (name) svg.setAttribute("class", `ov-present-icon--${name}`);
  path.setAttribute("d", d);
  svg.append(path);
  return svg;
}

/** Fill `el` with a caption, its marks drawn; `colourOf(name)` gives a named word's colour. */
function fillMarked(el, text, colourOf) {
  el.replaceChildren(...captionParts(text).map((part) => (part.word ? h("span", { class: "ov-word", style: { color: colourOf(part.word) } }, part.text)
    : part.italic ? h("em", null, part.text) : document.createTextNode(part.text))));
}

function easeIO(t) {
  return t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2;
}

function slugName(s) {
  return String(s).trim().toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/^-|-$/g, "") || "oviz-figure";
}

/** The name of the file this figure was opened from (saving suggests it), or "". */
function ownFileName() {
  try {
    const name = decodeURIComponent(location.pathname.split("/").pop() || "");
    return /\.html?$/i.test(name) ? name : "";
  } catch (_) {
    return "";
  }
}

/** Stable id for a figure (title + blob fingerprint), for per-figure storage. */
export function figureId(m) {
  let hash = 2166136261;
  const text = `${m.title}|${(m.blobs || []).map((b) => `${b.id}:${b.bytes}`).join(",")}`;
  for (let i = 0; i < text.length; i++) {
    hash ^= text.charCodeAt(i);
    hash = Math.imul(hash, 16777619);
  }
  return (hash >>> 0).toString(36);
}
