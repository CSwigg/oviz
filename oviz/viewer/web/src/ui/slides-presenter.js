// The presenter view: a second window for the speaker's screen while the
// audience sees the figure. It shows the current slide's notes (large, and
// editable), the next slide, the slide and build counter, a timer and
// previous / next.
//
// The figure builds the window itself. An empty pop-up shares the figure's
// origin, also when the figure is opened from file://, so both windows run
// one deck: a key, click or clicker in either moves both, and notes typed
// here are edits to the deck like the notes editor's (one undo step,
// autosaved in the browser, written by ⌘S). When the figure reloads, the
// window says so; H then replaces it (a file:// page reloads as a new
// origin, which can no longer reach the old window).

import { h, icon, clear } from "./dom.js";
import { clamp } from "../core/math.js";
import {
  slideLabel, slideNavAction, presenterInfo, formatElapsed,
  stopwatch, stopwatchElapsed, stopwatchToggle, stopwatchReset,
} from "./slides-model.js";

const WINDOW_FEATURES = "popup=yes,width=1180,height=760";
const NOTE_SIZES = [16, 18, 20, 22, 25, 28, 32, 36, 42, 48, 56, 64];
const NOTE_SIZE_KEY = "oviz.presenter.notesSize";
const NOTE_SAVE_MS = 350;

export class SlidesPresenter {
  /** `slides` is the SlidesPlugin: the deck, the position and the moves. */
  constructor(slides) {
    this.slides = slides;
    this.win = null;
    this.el = null;
    this.listeners = [];
    this.sig = {};
    // The timer keeps running while the window is closed and opened again.
    this.watch = null;
    this.tick = 0;
    // Notes being typed: { slide, pushed (undo taken), dirty (not yet handed to the deck) }.
    this.notesEdit = null;
    this.saveTimer = 0;
    this.noteSize = readNoteSize();
  }

  get open() {
    return !!this.win && !this.win.closed;
  }

  /** Open the window, or bring it forward. False when the browser blocks the pop-up. */
  show() {
    if (this.open) {
      try { this.win.focus(); } catch (_) { /* focus is only a request */ }
      return true;
    }
    const name = `oviz-presenter-${this.slides.figureKey}`;
    let win = window.open("", name, WINDOW_FEATURES);
    if (!win) return false;
    if (!reachable(win)) {
      // Left open by an earlier load of the figure: replace it.
      try { win.close(); } catch (_) { /* already gone */ }
      win = window.open("", `${name}-${Date.now().toString(36)}`, WINDOW_FEATURES);
      if (!win || !reachable(win)) return false;
    }
    this.mount(win);
    try { win.focus(); } catch (_) { /* focus is only a request */ }
    return true;
  }

  close() {
    const win = this.win;
    this.gone();
    try { win?.close(); } catch (_) { /* already gone */ }
  }

  mount(win) {
    const p = this.slides;
    const doc = win.document;
    doc.open();
    doc.write('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Presenter view</title></head><body></body></html>');
    doc.close();
    doc.title = `Presenter · ${p.deck?.title || p.viewer.manifest.title || "Slides"}`;
    const theme = document.documentElement.getAttribute("data-oviz-theme");
    if (theme) doc.documentElement.setAttribute("data-oviz-theme", theme);
    const style = doc.createElement("style");
    style.textContent = document.getElementById("oviz-style")?.textContent
      || [...document.querySelectorAll("style")].map((s) => s.textContent).join("\n");
    doc.head.append(style);

    // Buttons that keep the focus where it is (typing notes, say).
    const keepFocus = { onmousedown: (e) => e.preventDefault() };
    const iconBtn = (name, label, run, extra = {}) => h("button", { class: "ov-ibtn", type: "button", "aria-label": label, title: label, onclick: run, ...extra }, icon(name));
    const E = (this.el = {});
    E.num = h("span", { class: "ov-pv-num" });
    E.title = h("span", { class: "ov-pv-title" });
    E.status = h("span", { class: "ov-pv-status", "aria-live": "polite" });
    E.clock = h("span", { class: "ov-pv-clock", title: "Time of day" });
    E.elapsed = h("span", { class: "ov-pv-elapsed", title: "Time since the presenter view opened" });
    E.pause = iconBtn("pause", "Pause the timer", () => this.toggleTimer());
    E.reset = iconBtn("undo", "Reset the timer", () => this.resetTimer());
    E.smaller = iconBtn("minus", "Smaller notes", () => this.setNoteSize(-1), keepFocus);
    E.larger = iconBtn("plus", "Larger notes", () => this.setNoteSize(1), keepFocus);
    E.editLabel = h("span", null, "Edit");
    E.edit = h("button", { class: "ov-btn ov-btn--sm ov-btn--ghost ov-pv-edit", type: "button", onclick: () => (this.notesEdit ? this.endNotesEdit() : this.beginNotesEdit()), ...keepFocus }, icon("edit"), E.editLabel);
    E.notesBody = h("div", { class: "ov-pv-notes-body" });
    E.notesBody.addEventListener("dblclick", () => { if (!this.notesEdit) this.beginNotesEdit(); });
    E.nextLabel = h("span", null, "Next");
    E.nextHint = h("div", { class: "ov-pv-next-hint", hidden: true });
    E.nextCard = h("div", { class: "ov-pv-next-card" });
    E.nextTitle = h("div", { class: "ov-pv-next-title" });
    E.prev = h("button", { class: "ov-pv-step", type: "button", onclick: () => this.move("previous") }, icon("stepBack"), h("span", null, "Previous"));
    E.nextText = h("span", null, "Next");
    E.next = h("button", { class: "ov-pv-step ov-pv-step--next", type: "button", onclick: () => this.move("next") }, E.nextText, icon("stepFwd"));
    E.count = h("div", { class: "ov-pv-count", "aria-live": "polite" });
    E.bar = h("i");
    this.root = h("div", { class: "ov-root ov-pv", "data-connected": "true" },
      h("header", { class: "ov-pv-head" },
        E.num, E.title, h("span", { class: "ov-grow" }), E.status, E.clock,
        h("div", { class: "ov-pv-timer" }, E.elapsed, E.pause, E.reset)),
      h("main", { class: "ov-pv-main" },
        h("section", { class: "ov-pv-notes", "aria-label": "Notes" },
          h("div", { class: "ov-pv-label" }, h("span", null, "Notes"), h("span", { class: "ov-grow" }), E.smaller, E.larger, E.edit),
          E.notesBody),
        h("aside", { class: "ov-pv-next", "aria-label": "Next slide" },
          h("div", { class: "ov-pv-label" }, E.nextLabel), E.nextHint, E.nextCard, E.nextTitle)),
      h("footer", { class: "ov-pv-foot" }, E.prev, E.count, E.next),
      h("div", { class: "ov-pv-progress" }, E.bar));
    doc.body.append(this.root);
    this.applyNoteSize();

    this.listeners = [
      [win, "keydown", (e) => this.onKey(e)],
      [win, "resize", () => this.fitCards()],
      [win, "pagehide", () => this.gone()],
      // A clicked button lets go of the focus, so Space and Enter move the slides.
      [doc, "click", (e) => { const b = e.target.closest?.("button"); if (b && e.detail > 0) b.blur(); }],
    ];
    for (const [target, type, fn] of this.listeners) target.addEventListener(type, fn);
    this.win = win;
    this.sig = {};
    if (!this.watch) this.watch = stopwatch(Date.now());
    clearInterval(this.tick);
    this.tick = setInterval(() => this.onTick(), 500);
    this.syncTimer();
    this.render();
  }

  /** Show where the talk is (the figure calls this after every move or edit). */
  render() {
    if (!this.open || !this.el) return;
    const p = this.slides;
    const deck = p.deck;
    if (!deck) return;
    const E = this.el;
    const live = p.presenting && !!deck.slides[p.index];
    const index = live ? p.index : -1;
    const slide = live ? deck.slides[index] : null;
    const info = presenterInfo(deck, index, live ? p.step : 0, { editing: p.editing });
    // Notes being typed stay with their slide: they are kept when the talk moves on.
    if (this.notesEdit && !deck.slides.includes(this.notesEdit.slide)) this.dropNotesEdit();
    else if (this.notesEdit && this.notesEdit.slide !== slide) this.endNotesEdit();

    this.root.dataset.live = String(live);
    setText(E.num, slide ? String(index + 1) : "");
    setText(E.title, slide ? slideLabel(slide, index) : "The slides are not showing");

    const notesSig = this.notesEdit ? `edit|${slide.id}` : `read|${slide ? `${slide.id}|${slide.notes}` : `off|${deck.slides.length}`}`;
    if (this.sig.notes !== notesSig) {
      this.sig.notes = notesSig;
      this.renderNotes(slide, index);
    }
    E.edit.disabled = !slide;
    setText(E.editLabel, this.notesEdit ? "Done" : "Edit");
    E.edit.classList.toggle("ov-btn--primary", !!this.notesEdit);
    E.edit.classList.toggle("ov-btn--ghost", !this.notesEdit);

    // Next: what the next slide is (or, before the slides show, where they start).
    const nextIndex = live ? info.nextIndex : clamp(Math.max(0, p.index), 0, deck.slides.length - 1);
    const nextSlide = deck.slides[nextIndex] || null;
    const nextSig = `${p.deckRev}|${nextIndex}|${nextSlide?.id || ""}|${nextSlide && p.thumbs.has(nextSlide.id) ? 1 : 0}`;
    if (this.sig.next !== nextSig) {
      this.sig.next = nextSig;
      clear(E.nextCard);
      if (nextSlide) {
        E.nextCard.append(p.miniPage(nextSlide));
        E.nextTitle.replaceChildren(h("b", null, String(nextIndex + 1)), h("span", null, slideLabel(nextSlide, nextIndex)));
        this.fitCards();
      } else {
        E.nextCard.append(h("div", { class: "ov-pv-end" }, "End of the slides"));
        E.nextTitle.replaceChildren();
      }
    }
    setText(E.nextLabel, live ? "Next" : p.index > 0 ? "Resumes at" : "Starts with");
    E.nextHint.hidden = !info.buildsLeft;
    setText(E.nextHint, info.buildsLeft ? `First ${info.buildsLeft} more build${info.buildsLeft === 1 ? "" : "s"} on this slide` : "");

    const countSig = live ? `${info.slide}|${info.slides}|${info.step}|${info.steps}` : "off";
    if (this.sig.count !== countSig) {
      this.sig.count = countSig;
      if (live) {
        E.count.replaceChildren(h("b", null, `Slide ${info.slide}`), ` of ${info.slides}`);
        if (info.steps > 1) E.count.append(h("span", { class: "ov-pv-build" }, `Build ${info.step} of ${info.steps}`));
      } else E.count.replaceChildren("Not presenting");
    }
    E.prev.disabled = !live || !info.canPrevious;
    E.next.disabled = live && !info.canNext;
    setText(E.nextText, live ? "Next" : "Start");
    E.bar.style.width = `${(info.progress * 100).toFixed(2)}%`;
  }

  renderNotes(slide, index) {
    const body = this.el.notesBody;
    clear(body);
    if (this.notesEdit) {
      const ta = h("textarea", { class: "ov-pv-notes-input", "aria-label": `Notes for slide ${index + 1}`, spellcheck: "true", placeholder: "What to say on this slide" });
      ta.value = slide.notes || "";
      ta.addEventListener("input", () => this.typed(ta.value));
      // Leaving the field (a click elsewhere, the other window) ends the edit, so a clicker works again.
      ta.addEventListener("blur", () => { if (this.notesEdit && this.el?.notesInput === ta) this.endNotesEdit(); });
      this.el.notesInput = ta;
      body.append(ta);
      return;
    }
    this.el.notesInput = null;
    if (!slide) body.append(h("div", { class: "ov-pv-notes-empty" }, "Press → or Start to show the slides."));
    else if (slide.notes) body.append(h("div", { class: "ov-pv-notes-text" }, slide.notes));
    else body.append(h("div", { class: "ov-pv-notes-empty" }, "No notes for this slide. Double-click here or press Edit to write some."));
    body.scrollTop = 0;
  }

  /** A short message in this window's header (the figure's own toasts are for the audience). */
  flash(text, { ms = 3500, tone = "ok" } = {}) {
    if (!this.el) return;
    const el = this.el.status;
    el.textContent = text;
    el.dataset.tone = tone;
    clearTimeout(this._flashTimer);
    this._flashTimer = setTimeout(() => { el.textContent = ""; }, ms);
  }

  fitCards() {
    if (!this.open || !this.el) return;
    const W = this.slides.deck?.size?.[0] || 1920;
    for (const box of this.el.nextCard.querySelectorAll(".ov-sl-mini")) {
      const inner = box.querySelector(".ov-sl-mini-page");
      const w = box.clientWidth;
      if (inner && w) inner.style.transform = `scale(${w / W})`;
    }
  }

  // ------------------------------------------------------------ moving

  move(dir) {
    const p = this.slides;
    if (!p.deck) return;
    if (!p.presenting) {
      if (dir === "next") p.start(Math.max(0, p.index));
      return;
    }
    if (dir === "next") p.next();
    else p.previous();
  }

  onKey(e) {
    const p = this.slides;
    const t = e.target;
    const mod = e.metaKey || e.ctrlKey;
    const typing = !!(t && t.nodeType === 1 && (t.isContentEditable || /^(TEXTAREA|INPUT|SELECT)$/.test(t.tagName)));
    if (mod && !e.altKey && (e.key === "s" || e.key === "S")) {
      // Save the figure, as ⌘S does there; the file dialog opens on this screen.
      e.preventDefault();
      this.commitNotes();
      p.story?.saveDocument({ win: this.win }).then((res) => {
        if (res?.ok) this.flash(res.downloaded ? `Downloaded ${res.name}` : `Saved ${res.name}`);
      });
      return;
    }
    if (typing) {
      if (e.key === "Escape" || (mod && e.key === "Enter")) {
        e.preventDefault();
        this.endNotesEdit();
      } else if (e.key === "PageDown" || e.key === "PageUp") {
        // A clicker's keys still move the slides.
        e.preventDefault();
        this.endNotesEdit();
        this.move(e.key === "PageDown" ? "next" : "previous");
      }
      return;
    }
    if (mod || e.altKey || !p.deck) return;
    // A focused button takes Space and Enter itself.
    if (t && t.nodeType === 1 && t.tagName === "BUTTON" && (e.key === " " || e.key === "Enter")) return;
    if (!p.presenting) {
      if (slideNavAction(e.key) === "next") {
        e.preventDefault();
        if (!e.repeat) this.move("next");
      }
      return;
    }
    if (p.navKey(e)) e.preventDefault();
  }

  // ------------------------------------------------------------ notes

  beginNotesEdit() {
    const p = this.slides;
    const slide = p.presenting ? p.deck?.slides[p.index] : null;
    if (!slide || !this.open || this.notesEdit) return;
    this.notesEdit = { slide, pushed: false, dirty: false };
    this.render();
    const ta = this.el.notesInput;
    if (!ta) return;
    ta.focus();
    ta.setSelectionRange(ta.value.length, ta.value.length);
  }

  typed(value) {
    const edit = this.notesEdit;
    if (!edit) return;
    const p = this.slides;
    if (!p.deck?.slides.includes(edit.slide)) { this.dropNotesEdit(); return; }
    // One undo step per edit, as with the notes editor.
    if (!edit.pushed) { p.pushUndo(); edit.pushed = true; }
    edit.slide.notes = value;
    edit.dirty = true;
    p.renderNotes();
    clearTimeout(this.saveTimer);
    this.saveTimer = setTimeout(() => this.commitNotes(), NOTE_SAVE_MS);
  }

  /** Hand notes typed so far to the deck now (autosave, the rail, the figure's notes). */
  commitNotes() {
    clearTimeout(this.saveTimer);
    const edit = this.notesEdit;
    if (!edit?.dirty) return;
    edit.dirty = false;
    if (this.slides.deck?.slides.includes(edit.slide)) this.slides.changed({ keepStates: true });
  }

  endNotesEdit() {
    const edit = this.notesEdit;
    if (!edit) return;
    this.notesEdit = null;
    clearTimeout(this.saveTimer);
    // Handing the notes to the deck redraws this window too.
    if (edit.dirty && this.slides.deck?.slides.includes(edit.slide)) this.slides.changed({ keepStates: true });
    else this.render();
  }

  /** The deck changed under the edit (undo, a restored draft): let it go unsaved. */
  dropNotesEdit() {
    clearTimeout(this.saveTimer);
    this.notesEdit = null;
    this.sig.notes = null;
  }

  setNoteSize(dir) {
    const i = NOTE_SIZES.findIndex((s) => s >= this.noteSize);
    const at = i < 0 ? NOTE_SIZES.length - 1 : i;
    this.noteSize = NOTE_SIZES[clamp(at + dir, 0, NOTE_SIZES.length - 1)];
    try { localStorage.setItem(NOTE_SIZE_KEY, String(this.noteSize)); } catch (_) { /* a preference only */ }
    this.applyNoteSize();
  }

  applyNoteSize() {
    if (!this.el) return;
    this.root.style.setProperty("--ov-pv-notes-size", `${this.noteSize}px`);
    this.el.smaller.disabled = this.noteSize <= NOTE_SIZES[0];
    this.el.larger.disabled = this.noteSize >= NOTE_SIZES[NOTE_SIZES.length - 1];
  }

  // ------------------------------------------------------------ timer

  toggleTimer() {
    this.watch = stopwatchToggle(this.watch, Date.now());
    this.syncTimer();
  }

  resetTimer() {
    this.watch = stopwatchReset(this.watch, Date.now());
    this.syncTimer();
  }

  syncTimer() {
    if (!this.el) return;
    const paused = this.watch.start == null;
    this.root.dataset.paused = String(paused);
    const label = paused ? "Resume the timer" : "Pause the timer";
    this.el.pause.replaceChildren(icon(paused ? "play" : "pause"));
    this.el.pause.setAttribute("aria-label", label);
    this.el.pause.title = label;
    this.onTick();
  }

  onTick() {
    if (!this.open) { this.gone(); return; }
    const now = Date.now();
    setText(this.el.elapsed, formatElapsed(stopwatchElapsed(this.watch, now)));
    setText(this.el.clock, new Date(now).toLocaleTimeString([], { hour: "numeric", minute: "2-digit" }));
  }

  // ------------------------------------------------------------ closing

  /** The window closed (or was closed): stop driving it, keeping any typed notes. */
  gone() {
    clearInterval(this.tick);
    this.tick = 0;
    if (!this.win && !this.el) return;
    const edit = this.notesEdit;
    this.notesEdit = null;
    this.win = null;
    this.el = null;
    this.listeners = [];
    clearTimeout(this.saveTimer);
    if (edit?.dirty && this.slides.deck?.slides.includes(edit.slide)) this.slides.changed({ keepStates: true });
  }

  /** The figure is going away (reload, close): say so in the window, which stays open. */
  disconnect() {
    clearInterval(this.tick);
    this.tick = 0;
    clearTimeout(this.saveTimer);
    const win = this.win;
    const root = this.root;
    this.win = null;
    this.el = null;
    if (!win || win.closed || !root) return;
    try {
      for (const [target, type, fn] of this.listeners) target.removeEventListener(type, fn);
      root.dataset.connected = "false";
      root.replaceChildren(h("div", { class: "ov-pv-gone" },
        h("b", null, "The figure was closed or reloaded"),
        h("span", null, "Press H in the figure to open the presenter view again.")));
    } catch (_) { /* the window closed first */ }
    this.listeners = [];
  }
}

/** Whether this page can reach into a window (a pop-up it opened, not one left by an earlier load). */
function reachable(win) {
  try { return !!win.document; } catch (_) { return false; }
}

function setText(el, text) {
  if (el.textContent !== text) el.textContent = text;
}

function readNoteSize() {
  try {
    const v = Number(localStorage.getItem(NOTE_SIZE_KEY));
    if (Number.isFinite(v) && v >= NOTE_SIZES[0] && v <= NOTE_SIZES[NOTE_SIZES.length - 1]) return v;
  } catch (_) { /* no storage */ }
  return 28;
}
