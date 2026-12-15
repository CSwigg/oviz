// Text on the figure, free of the DOM (tests/viewer_js/text.test.mjs).
//
// Titles, captions and notes that a talk puts over the 3D view. Each saved
// view (N) carries its own text, so presenting the views (P) moves through
// the talk; text that keeps its id between views glides, the rest fades.
//
// A document is { version: 1, items: [item], fade? }. An item is a rich-text box
// pinned to the screen (the default) or to a place in the scene:
//   { id, html, style, w, pin: "screen", anchor, x, y, keep? }
//   { id, html, style, w, pin: "3d", at: {pos: [x, y, z]} | {trace, index}, dx, dy, keep? }
// style = { preset, size, weight, italic, color, align, font, panel }.
// `fade` (0…0.9) dims the scene behind the view's words. A box with `keep`
// carries into the new views made from its view (N), with its id, so it
// stays put between them; a change to it carries on to the views after it
// that still show it as it was.
//
// Lengths are pixels of a 1920 × 1080 reference page scaled to the view
// (s = min(W / 1920, H / 1080)), so text looks the same on a laptop and on a
// projector. A screen box is measured from the corner or edge nearest to it
// (anchor: vertical t/m/b then horizontal l/c/r), so it keeps its place in
// any window shape. A 3D box hangs off its point: its bottom-left corner sits
// (dx, dy) from where the point projects.

export const TEXT_VERSION = 1;
export const TEXT_REF = [1920, 1080];
export const TEXT_ANCHORS = ["tl", "tc", "tr", "ml", "mc", "mr", "bl", "bc", "br"];
// Font scale never drops below this, so text stays readable on phones (the box reflows instead).
export const TEXT_MIN_FONT_SCALE = 0.42;

// Three styles keep it simple; sizes in between come from the size buttons.
export const TEXT_PRESETS = {
  title: { label: "Title", size: 64, weight: 700, place: { anchor: "tl", x: 96, y: 72, w: 1200 } },
  body: { label: "Text", size: 32, weight: 450, place: { anchor: "mc", x: 0, y: 0, w: 900 } },
  caption: { label: "Caption", size: 24, weight: 450, color: "rgba(236, 240, 246, 0.8)", align: "center", place: { anchor: "bc", x: 0, y: 150, w: 1100 } },
};

export const TEXT_COLORS = ["#f5f7fa", "rgba(236, 240, 246, 0.72)", "#ffd27a", "#9cc8ff", "#6fdc9b", "#ff8a6e", "#c7a6ff", "#0b0d12"];
// How far a view's words can fade the scene behind them.
export const TEXT_FADE_MAX = 0.9;

const num = (v, fb) => (Number.isFinite(Number(v)) ? Number(v) : fb);

let textUidCounter = 0;
export function textUid() {
  textUidCounter = (textUidCounter + 1) % 1e6;
  return `tx-${Math.random().toString(36).slice(2, 7)}${textUidCounter.toString(36)}`;
}

export function emptyText() {
  return { version: TEXT_VERSION, items: [] };
}

/** A copy with defaults filled in, unknown fields kept, broken items dropped and ids made unique. */
export function normalizeText(raw) {
  const d = raw && typeof raw === "object" ? JSON.parse(JSON.stringify(raw)) : {};
  const doc = emptyText();
  const fade = Number(d.fade);
  if (fade > 0) doc.fade = Math.min(TEXT_FADE_MAX, fade);
  const seen = new Set();
  for (const it of Array.isArray(d.items) ? d.items : []) {
    const item = normalizeTextItem(it);
    if (!item) continue;
    while (seen.has(item.id)) item.id = textUid();
    seen.add(item.id);
    doc.items.push(item);
  }
  return doc;
}

export function normalizeTextItem(raw) {
  if (!raw || typeof raw !== "object") return null;
  const preset = TEXT_PRESETS[raw.style?.preset] ? raw.style.preset : "body";
  const p = TEXT_PRESETS[preset];
  const s = raw.style && typeof raw.style === "object" ? raw.style : {};
  const item = {
    ...raw,
    id: String(raw.id || textUid()),
    html: String(raw.html ?? ""),
    w: Math.max(40, num(raw.w, p.place.w)),
    style: {
      ...s,
      preset,
      size: Math.max(6, num(s.size, p.size)),
      weight: num(s.weight, p.weight),
      italic: !!s.italic,
      color: s.color || p.color || "#f5f7fa",
      align: ["left", "center", "right"].includes(s.align) ? s.align : p.align || "left",
      font: ["sans", "serif", "mono"].includes(s.font) ? s.font : "sans",
      panel: !!s.panel,
    },
  };
  if (raw.keep) item.keep = true;
  else delete item.keep;
  if (raw.pin === "3d" && raw.at && (Array.isArray(raw.at.pos) || raw.at.trace != null)) {
    item.pin = "3d";
    item.dx = num(raw.dx, 14);
    item.dy = num(raw.dy, -10);
    delete item.anchor; delete item.x; delete item.y;
  } else {
    item.pin = "screen";
    item.anchor = TEXT_ANCHORS.includes(raw.anchor) ? raw.anchor : p.place.anchor;
    item.x = num(raw.x, 0);
    item.y = num(raw.y, 0);
    delete item.at; delete item.dx; delete item.dy;
  }
  return item;
}

/** A new box in a preset's style and place. */
export function newTextItem(preset = "body", fields = {}) {
  const p = TEXT_PRESETS[preset] || TEXT_PRESETS.body;
  return normalizeTextItem({ id: textUid(), html: "", ...p.place, style: { preset }, ...fields });
}

/** Re-style an item to a preset: its size, weight and colour (where it had the old preset's) follow. */
export function applyPreset(item, preset) {
  const from = TEXT_PRESETS[item.style.preset] || TEXT_PRESETS.body;
  const to = TEXT_PRESETS[preset];
  if (!to) return item;
  const style = { ...item.style, preset, size: to.size, weight: to.weight };
  if (!item.style.color || item.style.color === (from.color || "#f5f7fa")) style.color = to.color || "#f5f7fa";
  return { ...item, style };
}

/** The view's layout scales: s for places, f for type (never below TEXT_MIN_FONT_SCALE). */
export function textScale(view) {
  const s = Math.max(1e-6, Math.min(view.w / TEXT_REF[0], view.h / TEXT_REF[1]));
  return { s, f: Math.max(s, TEXT_MIN_FONT_SCALE) };
}

/**
 * Where a screen box goes in a view {x, y, w, h} (CSS px): its left / top
 * point, the width, and the translate (in % of the box) that makes that
 * point its anchor. Bottom-anchored boxes keep at least `clear` px above the
 * view's bottom (the time bar, or the presenting card).
 */
export function screenBox(item, view, { clear = 0 } = {}) {
  const { s, f } = textScale(view);
  const margin = 12;
  const width = Math.min(item.w * f, Math.max(40, view.w - 2 * margin));
  const v = item.anchor[0], hz = item.anchor[1];
  let left, tx;
  if (hz === "l") { left = view.x + item.x * s; tx = 0; }
  else if (hz === "r") { left = view.x + view.w - item.x * s; tx = -100; }
  else { left = view.x + view.w / 2 + item.x * s; tx = -50; }
  // Keep the whole width in the view (narrow windows reflow rather than clip).
  const boxLeft = left + (tx / 100) * width;
  left += Math.min(0, view.x + view.w - (boxLeft + width)) + Math.max(0, view.x - boxLeft);
  let top, ty;
  if (v === "t") { top = view.y + item.y * s; ty = 0; }
  else if (v === "b") { top = view.y + view.h - Math.max(item.y * s, clear); ty = -100; }
  else { top = view.y + view.h / 2 + item.y * s; ty = -50; }
  return { left, top, width, tx, ty, font: f };
}

/** A 3D box's place from where its point projects (CSS px), or null when the point is behind the camera. */
export function pinnedBox(item, projected, view) {
  if (!projected) return null;
  const { f } = textScale(view);
  return { left: projected[0] + item.dx * f, top: projected[1] + item.dy * f, width: Math.min(item.w * f, view.w), tx: 0, ty: -100, font: f };
}

/**
 * The anchor and offsets (reference px) that put a screen box exactly where
 * `rect` {left, top, width, height} (CSS px) is: the anchor is the corner,
 * edge or centre of the view nearest the box, by thirds.
 */
export function anchorFromRect(rect, view) {
  return rectToAnchor(rect, view, null);
}

/** Offsets that put a screen box at `rect`, measured from `anchor` (or the nearest one when null). */
export function rectToAnchor(rect, view, anchor = null) {
  const { s } = textScale(view);
  const cx = rect.left + rect.width / 2 - view.x, cy = rect.top + rect.height / 2 - view.y;
  const hz = anchor ? anchor[1] : cx < view.w / 3 ? "l" : cx > (2 * view.w) / 3 ? "r" : "c";
  const v = anchor ? anchor[0] : cy < view.h / 3 ? "t" : cy > (2 * view.h) / 3 ? "b" : "m";
  const x = hz === "l" ? rect.left - view.x : hz === "r" ? view.x + view.w - (rect.left + rect.width) : cx - view.w / 2;
  const y = v === "t" ? rect.top - view.y : v === "b" ? view.y + view.h - (rect.top + rect.height) : cy - view.h / 2;
  return { anchor: `${v}${hz}`, x: round2(x / s), y: round2(y / s) };
}

const round2 = (v) => Math.round(v * 100) / 100;

/**
 * Snap a dragged box (CSS px), whichever line is nearest: its centre to the
 * view's centre lines, its edges to the margins, and its edges and centre to
 * those of the `others` boxes (rects). Returns the rect and the lines to draw.
 */
export function snapRect(rect, view, { tolerance = 7, margin = 96, others = [] } = {}) {
  const { s } = textScale(view);
  const m = margin * s;
  const out = { ...rect };
  const guides = [];
  const L = rect.left, R = rect.left + rect.width, CX = L + rect.width / 2;
  const T = rect.top, B = rect.top + rect.height, CY = T + rect.height / 2;
  const xs = [{ from: CX, at: view.x + view.w / 2 }, { from: L, at: view.x + m }, { from: R, at: view.x + view.w - m }];
  const ys = [{ from: CY, at: view.y + view.h / 2 }, { from: T, at: view.y + m }, { from: B, at: view.y + view.h - m }];
  for (const o of others) {
    xs.push({ from: L, at: o.left }, { from: CX, at: o.left + o.width / 2 }, { from: R, at: o.left + o.width });
    ys.push({ from: T, at: o.top }, { from: CY, at: o.top + o.height / 2 }, { from: B, at: o.top + o.height });
  }
  // The view's own lines come first, so they win a tie.
  const nearest = (lines) => lines.reduce((best, c) => {
    const d = c.at - c.from;
    return Math.abs(d) <= tolerance && (!best || Math.abs(d) < Math.abs(best.d) - 1e-9) ? { d, at: c.at } : best;
  }, null);
  const bx = nearest(xs), by = nearest(ys);
  if (bx) { out.left += bx.d; guides.push({ axis: "x", at: bx.at }); }
  if (by) { out.top += by.d; guides.push({ axis: "y", at: by.at }); }
  return { rect: out, guides };
}

/**
 * Line screen boxes up on one side: `edge` is l, c or r (across) or t, m or
 * b (down). One box lines up with the view (its margins or centre line),
 * several with each other (their outermost edge, or the middle of them all).
 * `boxes` are [{item, rect}], rects in CSS px. Returns each box's anchor and
 * offsets, now measured from that side, so they stay lined up in any window.
 */
export function alignBoxes(boxes, edge, view, { margin = 96 } = {}) {
  const { s } = textScale(view);
  const across = "lcr".includes(edge);
  const start = across ? view.x : view.y, size = across ? view.w : view.h;
  const lo = Math.min(...boxes.map(({ rect }) => (across ? rect.left : rect.top)));
  const hi = Math.max(...boxes.map(({ rect }) => (across ? rect.left + rect.width : rect.top + rect.height)));
  const one = boxes.length === 1, m = margin * s;
  const near = edge === "l" || edge === "t", far = edge === "r" || edge === "b";
  const at = near ? (one ? start + m : lo) : far ? (one ? start + size - m : hi) : one ? start + size / 2 : (lo + hi) / 2;
  const off = round2((near ? at - start : far ? start + size - at : at - (start + size / 2)) / s);
  return boxes.map(({ item }) => (across
    ? { anchor: `${item.anchor[0]}${edge}`, x: off, y: item.y }
    : { anchor: `${edge}${item.anchor[1]}`, x: item.x, y: off }));
}

/** Space three or more screen boxes evenly across (`axis` "x") or down ("y"); the outermost two stay put. */
export function distributeBoxes(boxes, axis, view) {
  const [pos, len] = axis === "x" ? ["left", "width"] : ["top", "height"];
  const order = [...boxes].sort((a, b) => a.rect[pos] - b.rect[pos]);
  const same = ({ item }) => ({ anchor: item.anchor, x: item.x, y: item.y });
  if (order.length < 3) return boxes.map(same);
  const first = order[0].rect, last = order[order.length - 1].rect;
  const gap = (last[pos] + last[len] - first[pos] - order.reduce((t, b) => t + b.rect[len], 0)) / (order.length - 1);
  const placed = new Map();
  let p = first[pos];
  order.forEach((b, i) => {
    if (i === 0 || i === order.length - 1) placed.set(b, same(b));
    else {
      const a = rectToAnchor({ ...b.rect, [pos]: p }, view, b.item.anchor);
      placed.set(b, axis === "x" ? { anchor: b.item.anchor, x: a.x, y: b.item.y } : { anchor: b.item.anchor, x: b.item.x, y: a.y });
    }
    p += b.rect[len] + gap;
  });
  return boxes.map((b) => placed.get(b));
}

/**
 * The words a new view starts with, made from a view showing `from`: the
 * figure's own (`base`, usually none) and the boxes kept on new views.
 * Kept boxes keep their ids, so presenting shows them staying put.
 */
export function carryText(base, from) {
  const doc = normalizeText(base);
  const ids = new Set(doc.items.map((it) => it.id));
  for (const it of normalizeText(from).items) if (it.keep && !ids.has(it.id)) doc.items.push(it);
  return doc;
}

/**
 * What a new view (N, made on a view) starts with: the figure's own words
 * plus the boxes kept on new views, the figure's own drawings and stage
 * (from `blank`), and the plots open now (`captured`, what you see), which
 * come along like the layers do.
 */
export function newViewContent(blank, captured) {
  const out = { ...blank };
  if (out.text) out.text = carryText(out.text, captured?.text);
  if ("widgets" in out) out.widgets = captured?.widgets ?? null;
  return out;
}

/**
 * A view's words went from `before` to `after`: each kept box that changed
 * changes on the views after it (`later`, their documents in order) that
 * still show it as it was, up to the first that shows it otherwise or not
 * at all. Removing a box removes it from that view only. Returns each later
 * view's new document, or null where nothing changed.
 */
export function propagateKept(before, after, later) {
  const out = later.map(() => null);
  const was = new Map((before?.items || []).filter(Boolean).map((x) => [x.id, normalizeTextItem(x)]));
  for (const raw of after?.items || []) {
    const now = normalizeTextItem(raw);
    const old = now && was.get(now.id);
    if (!old || !(old.keep || now.keep)) continue;
    const a = canon(old);
    if (a === canon(now)) continue;
    for (let j = 0; j < later.length; j++) {
      const doc = out[j] || later[j];
      const items = Array.isArray(doc?.items) ? doc.items : [];
      const k = items.findIndex((x) => x && x.id === now.id);
      if (k < 0 || canon(normalizeTextItem(items[k])) !== a) break;
      const copy = { ...doc, items: items.slice() };
      copy.items[k] = JSON.parse(JSON.stringify(now));
      out[j] = copy;
    }
  }
  return out;
}

/** JSON with sorted keys, so items compare whatever order their fields came in. */
function canon(x) {
  return JSON.stringify(x, (_, v) => (v && typeof v === "object" && !Array.isArray(v)
    ? Object.fromEntries(Object.keys(v).sort().map((k) => [k, v[k]])) : v));
}

/**
 * Pair two documents' items by id for a change of view: `keep` glide from
 * one to the other (a change of pin is a fade instead), `leave` fade out,
 * `enter` fade in.
 */
export function textTransitionPlan(from, to) {
  const a = new Map((from?.items || []).map((it) => [it.id, it]));
  const keep = [], enter = [];
  const kept = new Set();
  for (const b of to?.items || []) {
    const it = a.get(b.id);
    if (it && it.pin === b.pin) { keep.push([it, b]); kept.add(it.id); } else enter.push(b);
  }
  const leave = (from?.items || []).filter((it) => !kept.has(it.id));
  return { keep, leave, enter };
}

/** An item part way (t, eased) from `a` to `b`: places and sizes glide, the rest switches halfway. */
export function lerpTextItem(a, b, t) {
  const L = (p, q) => p + (q - p) * t;
  const out = JSON.parse(JSON.stringify(t < 0.5 ? a : b));
  out.w = L(a.w, b.w);
  out.style.size = L(a.style.size, b.style.size);
  if (a.pin === "screen" && b.pin === "screen" && a.anchor === b.anchor) {
    out.anchor = b.anchor;
    out.x = L(a.x, b.x);
    out.y = L(a.y, b.y);
  } else if (a.pin === "3d" && b.pin === "3d") {
    out.dx = L(a.dx, b.dx);
    out.dy = L(a.dy, b.dy);
  }
  return out;
}

/** Opacity of a kept item whose words change: it dips to nothing halfway, where the words switch. */
export function swapOpacity(t) {
  const u = Math.abs(1 - 2 * t);
  return u * u * (3 - 2 * u);
}

/** Enter / leave opacities over the transition's raw progress (leave first, enter after). */
export function fadeIn(raw) {
  return smooth(0.4, 1, raw);
}

export function fadeOut(raw) {
  return 1 - smooth(0, 0.45, raw);
}

function smooth(e0, e1, x) {
  const t = Math.min(1, Math.max(0, (x - e0) / (e1 - e0)));
  return t * t * (3 - 2 * t);
}

/** Plain words of an item (for lists, the key and labels). */
export function textPlain(html) {
  return String(html || "").replace(/<br\s*\/?>/gi, " ").replace(/<\/(p|div|li)>/gi, " ").replace(/<[^>]+>/g, "")
    .replace(/&nbsp;/g, " ").replace(/&amp;/g, "&").replace(/&lt;/g, "<").replace(/&gt;/g, ">").replace(/\s+/g, " ").trim();
}
