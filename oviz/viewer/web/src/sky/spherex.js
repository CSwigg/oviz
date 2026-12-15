// SPHEREx's dust-and-gas sky (NASA's SPHEREx DR1, as the Oviz data folder
// builds it: make/spherex_sky.py) and its balance slider, Dust | Dust and
// gas | Hydrogen, as in the Mac app. The Mac app lights the dust (red) or
// hydrogen (blue) channel of the one picture in its sky shader; Aladin
// cannot, so the slider's two end images are baked as HiPS of their own
// (make/spherex_web.py) and crossfaded with the dust-and-gas sky.
//
// A figure offers SPHEREx when its manifest says where the three HiPS are:
// sky.spherex = {base: "nov17_spherex_sky"}, a URL (relative to the page or
// absolute; or a list of them, tried in order) holding dustgas/, dust/ and
// hydrogen/. The layer keeps a stable
// ID, so saved views do not depend on where the page is served from; its
// `balance` runs from −1 (Dust) through 0 (Dust and gas) to 1 (Hydrogen).

import { h } from "../ui/dom.js";
import { addCuratedSurvey, normSurveyId } from "./catalog.js";
import { addSurveySource } from "./mirrors.js";

export const SPHEREX_ID = "Oviz/P/SPHEREx/DR1/dust-gas";
const VARIANTS = {
  dust: { id: "Oviz/P/SPHEREx/DR1/dust", label: "SPHEREx dust", dir: "dust" },
  hydrogen: { id: "Oviz/P/SPHEREx/DR1/hydrogen", label: "SPHEREx hydrogen", dir: "hydrogen" },
};

/** The slider's stops, left to right. */
export const BALANCE_STOPS = [
  { value: -1, name: "Dust", line: "PAH 3.3 µm" },
  { value: 0, name: "Dust and gas", line: "" },
  { value: 1, name: "Hydrogen", line: "Brackett α 4.05 µm" },
];
// Letting go this near a stop settles on it.
const SNAP = 0.04;

let registered = false;

/**
 * Offer SPHEREx when the figure says where its tiles are (`cfg.base`: one
 * place, or several in order of preference, so a talk opened from disk can
 * name a server after the folder beside it); returns whether it is offered.
 */
export function registerSpherex(cfg, baseURI = globalThis.document?.baseURI || globalThis.location?.href) {
  const roots = [];
  for (const b of Array.isArray(cfg?.base) ? cfg.base : [cfg?.base]) {
    const base = typeof b === "string" ? b.trim() : "";
    if (!base) continue;
    try { roots.push(new URL(base.replace(/\/*$/, "/"), baseURI).href); } catch (_) { /* not a place */ }
  }
  if (!roots.length) return false;
  const src = (dir) => ({ primary: roots[0] + dir, direct: roots[0] + dir, mirrors: roots.slice(1).map((r) => r + dir) });
  addSurveySource(SPHEREX_ID, src("dustgas"));
  for (const v of Object.values(VARIANTS)) addSurveySource(v.id, src(v.dir));
  if (!registered) {
    addCuratedSurvey({
      id: SPHEREX_ID, label: "SPHEREx", band: "Near-IR, 3–4 µm", lambda: 3.6e-6,
      note: "SPHEREx DR1 (NASA/JPL-Caltech/IPAC): dust (3.3 µm PAH) in orange, hydrogen (Brackett α 4.05 µm) in cyan",
    });
  }
  registered = true;
  return true;
}

export function spherexOffered() {
  return registered;
}

/** Whether a Sky layer is SPHEREx's dust-and-gas sky. */
export function isSpherex(l) {
  return !!l && normSurveyId(l.survey || l.key) === normSurveyId(SPHEREX_ID);
}

/** A layer's balance, −1 … 1 (0 when unset). */
export function balanceOf(l) {
  const b = Number(l?.balance);
  return Number.isFinite(b) ? Math.min(1, Math.max(-1, b)) : 0;
}

/** A balance settled on the nearest stop when within SNAP of it. */
export function snapBalance(b) {
  const x = Math.min(1, Math.max(-1, Number(b) || 0));
  for (const s of BALANCE_STOPS) if (Math.abs(x - s.value) < SNAP) return s.value;
  return Math.round(x * 1000) / 1000;
}

/** What the slider says at a balance: the stop, or the two it is between. */
export function describeBalance(b) {
  const x = balanceOf({ balance: b });
  const at = BALANCE_STOPS.find((s) => Math.abs(x - s.value) < 1e-3);
  if (at) return at.line ? `${at.name} · ${at.line}` : at.name;
  return x < 0 ? "Dust – Dust and gas" : "Dust and gas – Hydrogen";
}

/**
 * The stack Aladin is given: each SPHEREx layer becomes its two end images
 * above it (hydrogen on top, then dust, then the dust-and-gas sky), always in
 * that order so moving the slider only changes opacities. At balance f
 * towards an image the result is (1 − f)·sky + f·image, at the layer's own
 * opacity o over whatever is below: the image at o·f over the sky at
 * o(1 − f)/(1 − o·f).
 */
export function expandSpherex(layers) {
  if (!registered || !layers.some(isSpherex)) return layers;
  const out = [];
  for (const l of layers) {
    if (!isSpherex(l)) { out.push(l); continue; }
    const shown = l.visible !== false;
    const o = Math.min(1, Math.max(0, l.opacity ?? 1));
    const b = balanceOf(l);
    const f = Math.abs(b);
    const side = b < 0 ? "dust" : "hydrogen";
    const top = o * f;
    const under = f >= 0.9995 ? 0 : (o * (1 - f)) / Math.max(1e-6, 1 - top);
    for (const name of ["hydrogen", "dust"]) {
      const v = VARIANTS[name];
      const on = shown && name === side && top > 0.001;
      out.push({ key: `${l.key}~${name}`, survey: v.id, label: v.label, opacity: on ? top : 0, visible: on });
    }
    out.push({ ...l, opacity: under, visible: shown && under > 0.001 });
  }
  return out;
}

/**
 * The balance slider: a heading with what it shows, the track, and the
 * three stops' names under it. `onInput(b)` while dragging, `onChange(b)` on
 * letting go (already snapped).
 */
export function balanceSlider({ value = 0, onInput, onChange } = {}) {
  const read = h("span", { class: "ov-field-value" });
  const input = h("input", { class: "ov-range ov-spherex-range", type: "range", min: "-100", max: "100", step: "1", "aria-label": "SPHEREx: dust or hydrogen" });
  const paint = (b) => {
    input.style.setProperty("--p", `${((b + 1) / 2) * 100}%`);
    read.textContent = describeBalance(b);
  };
  const set = (b) => {
    const x = balanceOf({ balance: b });
    if (document.activeElement !== input) input.value = String(Math.round(x * 100));
    paint(x);
  };
  input.addEventListener("input", () => {
    const b = Number(input.value) / 100;
    paint(b);
    onInput?.(b);
  });
  input.addEventListener("change", () => {
    const b = snapBalance(Number(input.value) / 100);
    input.value = String(Math.round(b * 100));
    paint(b);
    onChange?.(b);
  });
  input.addEventListener("keydown", (e) => e.stopPropagation());
  const el = h("div", { class: "ov-skypick-lambda ov-spherex-balance" },
    h("div", { class: "ov-field-head" }, h("span", { class: "ov-field-label" }, "SPHEREx"), read),
    input,
    h("div", { class: "ov-lambda-ends" }, ...BALANCE_STOPS.map((s) => h("span", null, s.name))));
  set(value);
  return { el, input, set };
}
