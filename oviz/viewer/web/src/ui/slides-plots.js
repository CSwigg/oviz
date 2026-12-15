// Plots that live on slides and stay linked to the 3D scene.
//
// Each plot is an SVG drawn in page units (the element's own w × h), so it
// scales with the slide. Plots follow the viewer's time (a cursor on time
// series, stars that are gone from a colour–magnitude diagram, massive
// stars that have exploded in a mass function) and talk to the 3D view:
// hovering a star highlights it in the scene, clicking selects it, and
// dragging across a time axis scrubs time.
//
//   series   a quantity against time: median line, band, shaded ranges
//   cmd      a cluster's colour–magnitude diagram with its isochrone
//   imf      a cluster's mass function, its massive stars and their fates
//   minimap  where the scene sits in the Galaxy at the current time
//
// Plot widgets draw them "quiet" (ctx.quiet): one small type scale, hairline
// axes, axis titles above the plot, a fixed readout instead of a label that
// rides the cursor, a flat veil instead of hatching, and hints as tooltips.

import { clamp } from "../core/math.js";

const NS = "http://www.w3.org/2000/svg";

function svg(tag, attrs = {}, ...children) {
  const el = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v == null || v === false) continue;
    el.setAttribute(k, String(v));
  }
  for (const c of children.flat()) {
    if (c == null || c === false) continue;
    el.append(c.nodeType ? c : document.createTextNode(String(c)));
  }
  return el;
}

const fmtNum = (x, digits = 0) => {
  if (!Number.isFinite(x)) return "";
  const s = Math.abs(x) >= 1000 && digits === 0 ? Math.round(x).toLocaleString("en-US") : x.toFixed(digits);
  return s.replace("-", "−");
};

/**
 * Fill an SVG text element with `str`, typesetting `_x` and `^x` (a run up
 * to the next space or punctuation, or `{braced}`) as sub- and superscripts:
 * "A_V = 0.5", "m^−α", "d_rand / d_data".
 */
export function richText(el, str) {
  const s = String(str ?? "");
  const re = /([_^])(?:\{([^}]*)\}|([^\s_^,;:)]+))/g;
  let last = 0, m;
  el.textContent = "";
  while ((m = re.exec(s))) {
    if (m.index > last) el.append(document.createTextNode(s.slice(last, m.index)));
    el.append(svg("tspan", { "baseline-shift": m[1] === "_" ? "sub" : "super", "font-size": "72%" }, m[2] ?? m[3]));
    last = re.lastIndex;
  }
  if (last < s.length) el.append(document.createTextNode(s.slice(last)));
  return el;
}

const label = (attrs, str) => richText(svg("text", attrs), str);

/** "Nice" tick values covering [a, b] (either order), about `n` of them. */
export function niceTicks(a, b, n = 5) {
  const lo = Math.min(a, b), hi = Math.max(a, b);
  const span = hi - lo || Math.abs(hi) || 1;
  const raw = span / Math.max(1, n);
  const mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const norm = raw / mag;
  const step = (norm < 1.5 ? 1 : norm < 3 ? 2 : norm < 7 ? 5 : 10) * mag;
  const out = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return out;
}

/** The value of a piecewise-linear curve at x (xs ascending or descending). */
export function curveAt(xs, ys, x) {
  const n = Math.min(xs?.length || 0, ys?.length || 0);
  if (!n) return NaN;
  const asc = xs[n - 1] >= xs[0];
  for (let i = 0; i < n - 1; i++) {
    const a = xs[i], b = xs[i + 1];
    if ((asc && x >= a && x <= b) || (!asc && x <= a && x >= b)) {
      const t = b === a ? 0 : (x - a) / (b - a);
      return ys[i] + (ys[i + 1] - ys[i]) * t;
    }
  }
  return NaN;
}

/** Make the plot for a slide element; returns {node, update, setOptions, destroy}. */
export function createSlidePlot(el, ctx) {
  const kind = String(el.plot || "series");
  const make = { series: SeriesPlot, cmd: CmdPlot, imf: ImfPlot, minimap: MiniMap }[kind] || SeriesPlot;
  return new make(el, ctx);
}

class BasePlot {
  constructor(el, ctx) {
    this.el = el;
    this.ctx = ctx;
    this.viewer = ctx.viewer;
    this.data = ctx.resolveData(el.data) || {};
    this.options = { ...(el.options || {}) };
    this.w = el.w;
    this.h = el.h;
    this.quiet = !!ctx.quiet;
    this.node = svg("svg", { class: `ovp ovp--${el.plot || "series"}${this.quiet ? " ovp--quiet" : ""}`, viewBox: `0 0 ${el.w} ${el.h}`, preserveAspectRatio: "none", role: "img", "aria-label": this.options.title || el.title || "Plot" });
    this.offs = [];
    this._seenTime = this.viewer.timeline.time;
    const follow = () => {
      const t = this.viewer.timeline.time;
      if (t === this._seenTime) return;
      this._seenTime = t;
      this.onTime();
    };
    this.offs.push(this.viewer.on("time", follow));
    // A view's transition moves time without "time" events: follow it frame by frame.
    const hooks = this.viewer.renderer?.beforeRender;
    if (Array.isArray(hooks)) {
      hooks.push(follow);
      this.offs.push(() => { const i = hooks.indexOf(follow); if (i >= 0) hooks.splice(i, 1); });
    }
    this.offs.push(this.viewer.on("hover", (hit) => this.onSceneHover(hit)));
  }

  /** New box or options (the same element on the next slide). */
  setElement(el) {
    const resized = el.w !== this.w || el.h !== this.h;
    const changed = JSON.stringify(el.options || {}) !== JSON.stringify(this.options) || el.data !== this.el.data;
    this.el = el;
    if (el.data !== undefined) this.data = this.ctx.resolveData(el.data) || this.data;
    this.options = { ...(el.options || {}) };
    if (resized) { this.w = el.w; this.h = el.h; this.node.setAttribute("viewBox", `0 0 ${el.w} ${el.h}`); }
    if (resized || changed) this.render();
  }

  get time() {
    return this.viewer.timeline.time;
  }

  onTime() {
    this.update();
  }

  onSceneHover() {}

  render() {}

  update() {}

  destroy() {
    for (const off of this.offs) off?.();
    this.node.remove();
  }

  fontSize(k = 1) {
    // Quiet plots use smaller type that grows with the panel up to a limit.
    // (A widget's context sets one size for all its plots, scaled with the window like the talk's text.)
    const auto = this.quiet ? (this.ctx.typeSize?.() ?? Math.max(14, Math.min(22, this.h / 34))) : Math.max(13, Math.min(30, this.h / 22));
    return (this.options.fontSize || auto) * k;
  }

  /** Map a pointer event to plot units. */
  pointer(e) {
    const r = this.node.getBoundingClientRect();
    return [((e.clientX - r.left) / Math.max(r.width, 1)) * this.w, ((e.clientY - r.top) / Math.max(r.height, 1)) * this.h];
  }

  title(text, x, y) {
    // A quiet plot's title is its panel's.
    if (!text || this.quiet) return null;
    return label({ class: "ovp-title", x, y, "font-size": this.fontSize(1.15), "text-anchor": "middle" }, text);
  }

  /** A quiet plot's axis titles: the y title above the plot (left), the x title below it. */
  quietAxisTitles(g, L, xLabel, yLabel) {
    const { m, pw, fs } = L;
    if (yLabel) g.push(label({ class: "ovp-label", x: fs * 0.2, y: m.top - fs * 1.05, "font-size": fs * 0.8 }, yLabel));
    if (xLabel) g.push(label({ class: "ovp-label", x: m.left + pw / 2, y: this.h - fs * 0.35, "font-size": fs * 0.8, "text-anchor": "middle" }, xLabel));
  }

  /** Set the viewer time from a plot, pausing playback. */
  scrubTo(t) {
    const tl = this.viewer.timeline;
    tl.pause();
    tl.setTime(clamp(t, tl.min, tl.max));
  }
}

// ---------------------------------------------------------------- series

class SeriesPlot extends BasePlot {
  constructor(el, ctx) {
    super(el, ctx);
    this.render();
    this.bindScrub();
  }

  series() {
    const d = this.data;
    if (Array.isArray(d.series)) return d.series;
    return [{ t: d.t || d.x || [], y: d.median || d.y || [], lo: d.lo, hi: d.hi, color: this.options.color, label: d.label }];
  }

  layout() {
    const o = this.options;
    const fs = this.fontSize();
    const m = this.quiet
      ? { left: fs * 3.0, right: fs * 0.9, top: fs * 2.4, bottom: fs * 2.7 }
      : { left: fs * 4.2, right: fs * 1.2, top: fs * (o.title ? 2.6 : 1.2), bottom: fs * 3.4 };
    const ss = this.series();
    let x0 = Array.isArray(o.xRange) ? o.xRange[0] : 0, x1 = Array.isArray(o.xRange) ? o.xRange[1] : NaN;
    if (!Number.isFinite(x1)) {
      let lo = Infinity;
      for (const s of ss) for (const t of s.t) lo = Math.min(lo, t);
      x1 = Number.isFinite(lo) ? lo : -1;
    }
    let y0, y1;
    if (Array.isArray(o.yRange)) [y0, y1] = o.yRange;
    else {
      let lo = Infinity, hi = -Infinity;
      for (const s of ss) {
        for (const arr of [s.y, s.lo, s.hi]) if (Array.isArray(arr)) for (const v of arr) if (Number.isFinite(v)) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
      }
      if (!Number.isFinite(lo)) { lo = 0; hi = 1; }
      y0 = Math.min(0, lo);
      y1 = hi + (hi - y0) * 0.08;
    }
    if (Number.isFinite(Number(o.yMax)) && Number(o.yMax) > y0) y1 = Number(o.yMax);
    const pw = Math.max(10, this.w - m.left - m.right), ph = Math.max(10, this.h - m.top - m.bottom);
    return {
      m, pw, ph, x0, x1, y0, y1, fs,
      x: (t) => m.left + ((t - x0) / (x1 - x0 || 1)) * pw,
      t: (px) => x0 + ((px - m.left) / pw) * (x1 - x0),
      y: (v) => m.top + ph - ((v - y0) / (y1 - y0 || 1)) * ph,
    };
  }

  render() {
    const o = this.options;
    const q = this.quiet;
    const L = this.layout();
    const { m, pw, ph, fs } = L;
    const g = [];
    const uid = `ovp${Math.random().toString(36).slice(2, 8)}`;
    const defs = svg("defs", {},
      svg("pattern", { id: `${uid}-hatch`, width: fs * 0.6, height: fs * 0.6, patternUnits: "userSpaceOnUse", patternTransform: "rotate(45)" },
        svg("line", { x1: 0, y1: 0, x2: 0, y2: fs * 0.6, class: "ovp-hatch-line", "stroke-width": Math.max(1, fs * 0.06) })),
      svg("clipPath", { id: `${uid}-clip` }, svg("rect", { x: m.left, y: m.top, width: pw, height: ph })));
    g.push(defs);
    const lo = Math.min(L.x0, L.x1), hi = Math.max(L.x0, L.x1);
    const note = (x, y, text, anchor = "middle") =>
      label({ class: q ? "ovp-note ovp-halo" : "ovp-note", x, y, "font-size": fs * (q ? 0.72 : 0.85), "text-anchor": anchor }, text);
    // Shaded time ranges ("20–40 Myr") and the less-constrained past.
    for (const s of o.shades || []) {
      const a = L.x(clamp(s.from, lo, hi)), b = L.x(clamp(s.to, lo, hi));
      g.push(svg("rect", { class: "ovp-shade", x: Math.min(a, b), y: m.top, width: Math.abs(b - a), height: ph }));
      if (s.label) g.push(note((a + b) / 2, m.top + fs * (q ? 1.1 : 1.3), s.label));
    }
    if (Number.isFinite(o.hatchBefore) && o.hatch !== false) {
      const a = L.x(o.hatchBefore), b = L.x(L.x1);
      if (q) {
        // A flat veil, with a hairline where the data become less certain.
        g.push(svg("rect", { class: "ovp-veil", x: Math.min(a, b), y: m.top, width: Math.abs(b - a), height: ph }));
        g.push(svg("line", { class: "ovp-veil-edge", x1: a, x2: a, y1: m.top, y2: m.top + ph }));
        if (o.hatchLabel) g.push(note(Math.min(a, b) + fs * 0.45, m.top + ph - fs * 0.55, o.hatchLabel, "start"));
      } else {
        g.push(svg("rect", { x: Math.min(a, b), y: m.top, width: Math.abs(b - a), height: ph, fill: `url(#${uid}-hatch)`, class: "ovp-hatch" }));
        if (o.hatchLabel) g.push(note((a + b) / 2, m.top + fs * 1.3, o.hatchLabel));
      }
    }
    // Axes, ticks and labels.
    const xt = Array.isArray(o.xTicks) ? o.xTicks : niceTicks(L.x0, L.x1, Math.max(3, Math.round(pw / (fs * (q ? 7 : 6)))));
    const yt = Array.isArray(o.yTicks) ? o.yTicks : niceTicks(L.y0, L.y1, Math.max(3, Math.round(ph / (fs * (q ? 3.6 : 3.2)))));
    const tickSize = fs * (q ? 0.78 : 0.82);
    for (const v of yt) {
      if (v < Math.min(L.y0, L.y1) - 1e-9 || v > Math.max(L.y0, L.y1) + 1e-9) continue;
      const py = L.y(v);
      g.push(svg("line", { class: "ovp-grid", x1: m.left, x2: m.left + pw, y1: py, y2: py }));
      g.push(svg("text", { class: "ovp-tick", x: m.left - fs * 0.5, y: py, "font-size": tickSize, "text-anchor": "end", "dominant-baseline": "middle" }, fmtNum(v, o.yDigits ?? (Math.abs(L.y1 - L.y0) < 10 ? 1 : 0))));
    }
    for (const v of xt) {
      if (v < lo - 1e-9 || v > hi + 1e-9) continue;
      const px = L.x(v);
      if (!q) g.push(svg("line", { class: "ovp-tickmark", x1: px, x2: px, y1: m.top + ph, y2: m.top + ph + fs * 0.35 }));
      g.push(svg("text", { class: "ovp-tick", x: px, y: m.top + ph + fs * (q ? 1.25 : 1.3), "font-size": tickSize, "text-anchor": "middle" }, fmtNum(v)));
    }
    if (q) {
      g.push(svg("line", { class: "ovp-axis", x1: m.left, x2: m.left + pw, y1: m.top + ph, y2: m.top + ph }));
      this.quietAxisTitles(g, L, o.xLabel, o.yLabel);
    } else {
      g.push(svg("path", { class: "ovp-axis", d: `M${m.left},${m.top} V${m.top + ph} H${m.left + pw}` }));
      if (o.xLabel) g.push(label({ class: "ovp-label", x: m.left + pw / 2, y: this.h - fs * 0.5, "font-size": fs * 0.95, "text-anchor": "middle" }, o.xLabel));
      if (o.yLabel) g.push(label({ class: "ovp-label", x: fs * 0.9, y: m.top + ph / 2, "font-size": fs * 0.95, "text-anchor": "middle", transform: `rotate(-90 ${fs * 0.9} ${m.top + ph / 2})` }, o.yLabel));
      if (o.title) g.push(this.title(o.title, m.left + pw / 2, fs * 1.4));
      if (o.panelLabel) g.push(label({ class: "ovp-label", x: m.left + fs * 0.4, y: m.top + fs * 1.2, "font-size": fs * 0.9 }, o.panelLabel));
    }
    // Reference line.
    if (o.reference && Number.isFinite(o.reference.y)) {
      const py = L.y(o.reference.y);
      g.push(svg("line", { class: "ovp-ref", x1: m.left, x2: m.left + pw, y1: py, y2: py }));
      if (o.reference.label) g.push(note(m.left + fs * 0.4, py - fs * 0.45, o.reference.label, "start"));
    }
    // Bands and lines, clipped to the plot.
    const plot = svg("g", { "clip-path": `url(#${uid}-clip)` });
    this.lines = [];
    for (const s of this.series()) {
      const color = s.color || o.color || null;
      if (Array.isArray(s.lo) && Array.isArray(s.hi) && o.band !== false) {
        const top = s.t.map((t, i) => `${L.x(t).toFixed(1)},${L.y(s.hi[i]).toFixed(1)}`);
        const bot = s.t.map((t, i) => `${L.x(t).toFixed(1)},${L.y(s.lo[i]).toFixed(1)}`).reverse();
        plot.append(svg("polygon", { class: "ovp-band", points: [...top, ...bot].join(" "), style: color ? `fill: ${color}` : null }));
      }
      const d = s.t.map((t, i) => `${i ? "L" : "M"}${L.x(t).toFixed(1)},${L.y(s.y[i]).toFixed(1)}`).join(" ");
      plot.append(svg("path", { class: "ovp-line", d, style: color ? `stroke: ${color}` : null, "stroke-width": q ? Math.max(1.5, fs * 0.09) : Math.max(1.5, fs * 0.16) }));
      this.lines.push(s);
    }
    g.push(plot);
    // The time cursor (follows the 3D scene's time). A quiet plot reads it
    // out at the top right instead of beside the cursor.
    this.cursor = svg("g", { class: "ovp-cursor" },
      svg("line", { class: "ovp-cursor-line", y1: m.top, y2: m.top + ph, x1: 0, x2: 0 }),
      svg("circle", { class: "ovp-cursor-dot", r: fs * (q ? 0.24 : 0.32), cx: 0, cy: 0 }),
      svg("text", q
        ? { class: "ovp-cursor-text", x: m.left + pw, y: m.top - fs * 1.05, "font-size": fs * 0.8, "text-anchor": "end" }
        : { class: "ovp-cursor-text", x: 0, y: m.top - fs * 0.35, "font-size": fs * 0.82, "text-anchor": "middle" }));
    if (o.cursor !== false) g.push(this.cursor);
    // A selected time range (a widget's link acts on it).
    this.brush = svg("rect", { class: "ovp-brush", x: 0, y: m.top, width: 0, height: ph });
    g.push(this.brush);
    const hint = this.ctx.onRange
      ? (o.dragMode === "brush" ? "Drag to select a time range · double-click to clear" : "Drag to move in time · Shift-drag to select a range")
      : "Drag to move in time";
    if (this.ctx.onRange && o.hint !== false && !q) {
      g.push(note(m.left + pw - fs * 0.3, m.top + ph - fs * 0.5, o.dragMode === "brush" ? "drag to select · double-click to clear" : "drag to scrub · ⇧ drag to select", "end"));
    }
    this.hit = svg("rect", { class: "ovp-hit", x: m.left, y: m.top, width: pw, height: ph });
    // Quiet plots keep the how-to in a tooltip.
    if (q) this.hit.append(svg("title", {}, hint));
    if (o.scrub !== false) g.push(this.hit);
    this.L = L;
    this.node.replaceChildren(...g);
    this.drawBrush();
    this.update();
  }

  /** Show the selected range (options.range: [t0, t1] in Myr), or nothing. */
  drawBrush(range = this.options.range) {
    if (!this.brush || !this.L) return;
    if (!Array.isArray(range) || range.length !== 2) { this.brush.setAttribute("width", 0); return; }
    const L = this.L;
    const lo = Math.max(Math.min(L.x0, L.x1), Math.min(range[0], range[1]));
    const hi = Math.min(Math.max(L.x0, L.x1), Math.max(range[0], range[1]));
    const a = L.x(lo), b = L.x(hi);
    this.brush.setAttribute("x", Math.min(a, b));
    this.brush.setAttribute("width", Math.abs(b - a));
  }

  update() {
    if (!this.L || this.options.cursor === false) return;
    const L = this.L;
    const t = this.time;
    const inRange = t <= Math.max(L.x0, L.x1) + 1e-9 && t >= Math.min(L.x0, L.x1) - 1e-9;
    this.cursor.style.display = inRange ? "" : "none";
    if (!inRange) return;
    const px = L.x(t);
    const [line, dot, text] = this.cursor.children;
    line.setAttribute("x1", px); line.setAttribute("x2", px);
    const s = this.lines[0];
    const y = s ? curveAt(s.t, s.y, t) : NaN;
    if (Number.isFinite(y)) {
      dot.style.display = "";
      dot.setAttribute("cx", px); dot.setAttribute("cy", L.y(y));
    } else dot.style.display = "none";
    const unit = this.options.cursorUnit ?? "";
    const when = Math.abs(t) < 0.05 ? (this.quiet ? "Today" : "today") : `${fmtNum(-t)} Myr ago`;
    if (!this.quiet) text.setAttribute("x", clamp(px, L.m.left + L.fs * 2, L.m.left + L.pw - L.fs * 2));
    text.textContent = Number.isFinite(y) && this.options.cursorValue !== false
      ? `${when} · ${fmtNum(y, this.options.cursorDigits ?? (Math.abs(y) < 10 ? 1 : 0))}${unit}`
      : when;
  }

  bindScrub() {
    let mode = null, start = 0;
    const at = (e) => {
      const [px] = this.pointer(e);
      if (!this.L) return 0;
      const t = this.L.t(px);
      return clamp(t, Math.min(this.L.x0, this.L.x1), Math.max(this.L.x0, this.L.x1));
    };
    this.node.addEventListener("pointerdown", (e) => {
      if (e.target !== this.hit || e.button !== 0 || this.ctx.editing?.()) return;
      // Plain drag scrubs time; ⇧ drag (or the "select" drag mode) picks a range for the link.
      mode = this.ctx.onRange && (e.shiftKey || this.options.dragMode === "brush") ? "brush" : "scrub";
      try { this.node.setPointerCapture(e.pointerId); } catch (_) { /* synthetic */ }
      start = at(e);
      if (mode === "scrub") this.scrubTo(start);
      else this.drawBrush([start, start]);
      e.preventDefault();
      e.stopPropagation();
    });
    this.node.addEventListener("pointermove", (e) => {
      if (mode === "scrub") this.scrubTo(at(e));
      else if (mode === "brush") this.drawBrush([start, at(e)]);
    });
    const end = (e) => {
      if (mode === "brush") {
        const t = at(e);
        const span = Math.abs(t - start);
        const range = span > Math.abs(this.L.x1 - this.L.x0) / 200 ? [Math.max(start, t), Math.min(start, t)] : null;
        this.options.range = range;
        this.drawBrush(range);
        this.ctx.onRange(range);
      }
      mode = null;
    };
    this.node.addEventListener("pointerup", end);
    this.node.addEventListener("pointercancel", () => { mode = null; this.drawBrush(); });
    this.node.addEventListener("dblclick", () => {
      if (!this.ctx.onRange || !this.options.range) return;
      this.options.range = null;
      this.drawBrush(null);
      this.ctx.onRange(null);
    });
  }
}

// ---------------------------------------------------------------- CMD

/** Points of a five-armed star (a slide's "star" glyph), radius r. */
function starPath(cx, cy, r) {
  const pts = [];
  for (let i = 0; i < 10; i++) {
    const a = -Math.PI / 2 + (i * Math.PI) / 5;
    const rr = i % 2 ? r * 0.45 : r;
    pts.push(`${(cx + rr * Math.cos(a)).toFixed(2)},${(cy + rr * Math.sin(a)).toFixed(2)}`);
  }
  return `M${pts.join("L")}Z`;
}

class CmdPlot extends BasePlot {
  constructor(el, ctx) {
    super(el, ctx);
    this.hoverIndex = -1;
    this.render();
    this.bindPointer();
  }

  layout() {
    const o = this.options;
    const fs = this.fontSize();
    const m = this.quiet
      ? { left: fs * 1.0, right: fs * 0.9, top: fs * 2.4, bottom: fs * 2.2 }
      : { left: fs * 3.2, right: fs * 1.0, top: fs * (o.title ? 3.0 : 1.4), bottom: fs * 3.0 };
    const stars = this.data.stars || [];
    const xs = stars.map((s) => s.x), ys = stars.map((s) => s.y);
    // Quiet plots frame the stars (isochrones run on, clipped); others the isochrones too.
    if (!this.quiet) for (const iso of this.data.isochrones || []) { xs.push(...iso.x); ys.push(...iso.y); }
    const padX = this.quiet ? (Math.max(...xs) - Math.min(...xs)) * 0.08 : 0.15;
    const [x0, x1] = Array.isArray(o.xRange) ? o.xRange : [Math.min(...xs) - padX, Math.max(...xs) + padX];
    const [yb, yt] = Array.isArray(o.yRange) ? o.yRange : this.quiet
      ? [Math.max(...ys) + (Math.max(...ys) - Math.min(...ys)) * 0.06, Math.min(...ys) - (Math.max(...ys) - Math.min(...ys)) * 0.1]
      : [Math.max(...ys) + 0.6, Math.min(...ys) - 0.8];
    const pw = Math.max(10, this.w - m.left - m.right), ph = Math.max(10, this.h - m.top - m.bottom);
    return {
      m, pw, ph, fs,
      x: (v) => m.left + ((v - x0) / (x1 - x0 || 1)) * pw,
      // Magnitudes: bright at the top.
      y: (v) => m.top + ((v - yt) / (yb - yt || 1)) * ph,
    };
  }

  /** The cluster's age at the current time (Myr), or null before it formed. */
  ageAt(t) {
    const now = Number(this.data.ageNow ?? 0);
    const a = now + t;
    return a >= -1e-6 ? a : null;
  }

  isochroneAt(age) {
    const list = (this.data.isochrones || []).filter((i) => Array.isArray(i.x) && i.x.length);
    if (!list.length || age == null) return null;
    let best = list[0];
    for (const iso of list) if (Math.abs(iso.age - age) < Math.abs(best.age - age)) best = iso;
    return best;
  }

  render() {
    const o = this.options;
    const L = this.layout();
    const { m, pw, ph, fs } = L;
    const q = this.quiet;
    const g = [];
    g.push(svg("path", { class: "ovp-axis ovp-axis--plain", d: `M${m.left},${m.top} V${m.top + ph} H${m.left + pw}` }));
    if (q) this.quietAxisTitles(g, L, o.xLabel || "Color", o.yLabel || "Absolute Magnitude");
    else {
      g.push(label({ class: "ovp-label", x: m.left + pw / 2, y: this.h - fs * 0.6, "font-size": fs * 0.95, "text-anchor": "middle" }, o.xLabel || "Color"));
      g.push(label({ class: "ovp-label", x: fs * 1.1, y: m.top + ph / 2, "font-size": fs * 0.95, "text-anchor": "middle", transform: `rotate(-90 ${fs * 1.1} ${m.top + ph / 2})` }, o.yLabel || "Absolute Magnitude"));
      if (o.title) g.push(this.title(o.title, m.left + pw / 2, fs * 1.6));
    }
    // Curves stay inside the axes (an isochrone's evolved branch runs off the top).
    const clipId = `ovp${Math.random().toString(36).slice(2, 8)}-clip`;
    g.push(svg("defs", {}, svg("clipPath", { id: clipId }, svg("rect", { x: m.left, y: m.top - fs, width: pw + fs, height: ph + fs }))));
    this.iso = svg("path", { class: "ovp-iso", "stroke-width": q ? Math.max(1, fs * 0.06) : Math.max(1.2, fs * 0.09), "clip-path": `url(#${clipId})` });
    if (o.isochrone !== false) g.push(this.iso);
    // The age (and extinction) the isochrone stands for: quiet plots set it in the title row.
    this.ageText = svg("text", q
      ? { class: "ovp-age", x: m.left + pw, y: m.top - fs * 1.05, "font-size": fs * 0.8, "text-anchor": "end" }
      : { class: "ovp-age", x: m.left + pw, y: m.top - fs * 0.2, "font-size": fs * 0.95, "text-anchor": "end" });
    this.ageSub = svg("text", q
      ? { class: "ovp-tick", x: m.left + pw, y: m.top - fs * 0.05, "font-size": fs * 0.72, "text-anchor": "end" }
      : { class: "ovp-tick", x: m.left + pw, y: m.top + fs * 1.0, "font-size": fs * 0.85, "text-anchor": "end" });
    if (o.age !== false) g.push(this.ageText, this.ageSub);
    this.marks = [];
    const starsG = svg("g", { class: "ovp-stars" });
    const stars = this.data.stars || [];
    const order = stars.map((_, i) => i).sort((a, b) => (stars[a].mass || 0) - (stars[b].mass || 0));
    for (const i of order) {
      const s = stars[i];
      const cx = L.x(s.x), cy = L.y(s.y);
      const r = (s.size || 6) * (this.h / 700) * (o.starScale || 1);
      // Quiet plots draw every star as a dot unless star symbols are asked for.
      const symbols = q ? o.symbols === true : o.symbols !== false;
      const glyph = (s.mass || 0) >= (o.starAbove ?? 1.5) && symbols
        ? svg("path", { d: starPath(cx, cy, r), class: "ovp-star", fill: s.color || "#fff" })
        : svg("circle", { cx, cy, r: r * (q ? 0.48 : 0.55), class: "ovp-star", fill: s.color || "#fff" });
      glyph.dataset.i = String(i);
      starsG.append(glyph);
      this.marks[i] = { el: glyph, cx, cy, r };
    }
    g.push(starsG);
    this.turnoff = svg("g", { class: "ovp-turnoff" },
      svg("circle", { class: "ovp-ring", r: fs * (q ? 0.6 : 0.7), cx: -100, cy: -100 }),
      svg("text", { class: "ovp-tick", x: -100, y: -100, "font-size": fs * (q ? 0.72 : 0.85) }, "turn-off"));
    if (o.turnoff) g.push(this.turnoff);
    this.ring = svg("circle", { class: "ovp-ring", r: fs * (q ? 0.7 : 0.9), cx: -100, cy: -100 });
    this.tip = svg("text", { class: "ovp-tip", x: 0, y: 0, "font-size": fs * (q ? 0.72 : 0.8) });
    g.push(this.ring, this.tip);
    this.L = L;
    this.node.replaceChildren(...g);
    this.update();
  }

  /** Whether a star is drawn at all (the lightest wait for "faint" slides). */
  shown(s) {
    const cut = Number(this.options.faintAbove);
    return !(Number.isFinite(cut) && (s.mass || 0) < cut);
  }

  update() {
    if (!this.L) return;
    const t = this.time;
    const age = this.ageAt(t);
    const stars = this.data.stars || [];
    // "Highlight the brightest": the most massive star still shining.
    let top = -1;
    if (this.options.highlight === "brightest") {
      for (let i = 0; i < stars.length; i++) {
        const s = stars[i];
        if (age == null || (Number.isFinite(s.death) && t >= s.death - 1e-6)) continue;
        if (top < 0 || s.mass > stars[top].mass) top = i;
      }
    }
    for (let i = 0; i < stars.length; i++) {
      const mk = this.marks[i];
      if (!mk) continue;
      const s = stars[i];
      const gone = age == null || (Number.isFinite(s.death) && t >= s.death - 1e-6) || !this.shown(s);
      mk.el.style.opacity = gone ? "0" : top >= 0 && i !== top ? "0.28" : "";
      mk.el.style.transform = gone ? "scale(0.2)" : "";
      mk.el.style.transformOrigin = `${mk.cx}px ${mk.cy}px`;
    }
    const iso = this.isochroneAt(age);
    if (this.options.turnoff && iso) {
      // The end of the main sequence: the last point before the evolved branch.
      const k = Math.max(0, iso.x.length - 15);
      const [ring, lab] = this.turnoff.children;
      const cx = this.L.x(iso.x[k]), cy = this.L.y(iso.y[k]);
      ring.setAttribute("cx", cx); ring.setAttribute("cy", cy);
      lab.setAttribute("x", cx + this.L.fs * 1.1); lab.setAttribute("y", cy + this.L.fs * 0.3);
    }
    if (iso) {
      const L = this.L;
      this.iso.setAttribute("d", iso.x.map((x, i) => `${i ? "L" : "M"}${L.x(x).toFixed(1)},${L.y(iso.y[i]).toFixed(1)}`).join(" "));
      this.iso.style.opacity = "";
    } else this.iso.style.opacity = "0";
    const label = this.data.label || "";
    if (this.options.ageMode === "live" && age != null && Math.abs(t) > 0.05) this.ageText.textContent = `Age ≈ ${fmtNum(age)} Myr`;
    else this.ageText.textContent = age == null ? "" : label;
    richText(this.ageSub, age == null ? "" : this.data.sublabel || "");
  }

  nearest(px, py) {
    let best = -1, bd = Infinity;
    const t = this.time;
    const age = this.ageAt(t);
    (this.data.stars || []).forEach((s, i) => {
      const mk = this.marks[i];
      if (!mk || age == null || (Number.isFinite(s.death) && t >= s.death) || !this.shown(s)) return;
      const d = Math.hypot(mk.cx - px, mk.cy - py);
      if (d < bd) { bd = d; best = i; }
    });
    return bd < this.L.fs * 1.6 ? best : -1;
  }

  showHover(i, { fromScene = false } = {}) {
    this.hoverIndex = i;
    const s = (this.data.stars || [])[i];
    const mk = this.marks[i];
    if (!s || !mk) {
      this.ring.setAttribute("cx", -100);
      this.tip.textContent = "";
      if (!fromScene) this.ctx.hoverObject(null);
      return;
    }
    this.ring.setAttribute("cx", mk.cx);
    this.ring.setAttribute("cy", mk.cy);
    const fate = Number.isFinite(s.death) ? ` · explodes ${fmtNum(-s.death)} Myr ago` : "";
    this.tip.textContent = `${fmtNum(s.mass, s.mass < 10 ? 1 : 0)} M☉${fate}`;
    const right = mk.cx > this.w * 0.6;
    this.tip.setAttribute("x", right ? mk.cx - this.L.fs * 1.2 : mk.cx + this.L.fs * 1.2);
    this.tip.setAttribute("y", mk.cy + this.L.fs * 0.3);
    this.tip.setAttribute("text-anchor", right ? "end" : "start");
    if (!fromScene && s.trace) this.ctx.hoverObject({ trace: s.trace, index: s.index });
  }

  onSceneHover(hit) {
    const stars = this.data.stars || [];
    if (!hit) { if (this.hoverIndex >= 0) this.showHover(-1, { fromScene: true }); return; }
    const i = stars.findIndex((s) => s.trace === hit.trace && s.index === hit.index);
    if (i >= 0) this.showHover(i, { fromScene: true });
  }

  bindPointer() {
    this.node.addEventListener("pointermove", (e) => {
      if (this.ctx.editing?.()) return;
      const [px, py] = this.pointer(e);
      const i = this.nearest(px, py);
      if (i !== this.hoverIndex) this.showHover(i);
    });
    this.node.addEventListener("pointerleave", () => this.showHover(-1));
    this.node.addEventListener("click", (e) => {
      if (this.ctx.editing?.()) return;
      const [px, py] = this.pointer(e);
      const i = this.nearest(px, py);
      const s = (this.data.stars || [])[i];
      if (s?.trace) { this.ctx.selectObject({ trace: s.trace, index: s.index }); e.stopPropagation(); }
    });
  }
}

// ---------------------------------------------------------------- IMF

class ImfPlot extends BasePlot {
  constructor(el, ctx) {
    super(el, ctx);
    this.render();
    this.bindPointer();
  }

  layout() {
    const o = this.options;
    const fs = this.fontSize();
    const m = this.quiet
      ? { left: fs * 1.0, right: fs * 0.9, top: fs * 2.4, bottom: fs * 2.2 }
      : { left: fs * 3.0, right: fs * 1.0, top: fs * (o.title ? 3.0 : 1.6), bottom: fs * 2.8 };
    const bins = this.data.bins || [];
    const massive = o.massive === false ? [] : this.data.massive || [];
    const nmax = Math.max(1, ...bins.map((b) => b.n || 0));
    const pw = Math.max(10, this.w - m.left - m.right), ph = Math.max(10, this.h - m.top - m.bottom);
    // Bars on the left; the massive stars get their own column on the right.
    const colW = massive.length && o.massiveColumn !== false ? Math.min(pw * (this.quiet ? 0.32 : 0.36), fs * (this.quiet ? 8 : 9)) : 0;
    const barsW = pw - colW;
    return {
      m, pw, ph, fs, nmax, colW, barsW,
      barX: (i) => m.left + (i / Math.max(1, bins.length)) * barsW,
      barW: barsW / Math.max(1, bins.length),
      y: (n) => m.top + ph - (n / (nmax * 1.25)) * ph,
    };
  }

  render() {
    const o = this.options;
    const q = this.quiet;
    const L = this.layout();
    const { m, pw, ph, fs } = L;
    const g = [];
    const bins = this.data.bins || [];
    g.push(svg("path", { class: "ovp-axis ovp-axis--plain", d: `M${m.left},${m.top} V${m.top + ph} H${m.left + pw}` }));
    if (q) this.quietAxisTitles(g, L, o.xLabel || "Mass", o.yLabel || "Number");
    else {
      g.push(label({ class: "ovp-label", x: m.left + pw / 2, y: this.h - fs * 0.6, "font-size": fs * 0.95, "text-anchor": "middle" }, o.xLabel || "Mass"));
      g.push(label({ class: "ovp-label", x: fs * 1.1, y: m.top + ph / 2, "font-size": fs * 0.95, "text-anchor": "middle", transform: `rotate(-90 ${fs * 1.1} ${m.top + ph / 2})` }, o.yLabel || "Number"));
      if (o.title) g.push(this.title(o.title, m.left + pw / 2, fs * 1.6));
    }
    // Bars: outlined, or filled once the stars are counted.
    const fill = o.bars === "fill";
    const gap = q ? Math.max(2, fs * 0.18) : 1;
    bins.forEach((b, i) => {
      const x = L.barX(i), y = L.y(b.n || 0);
      g.push(svg("rect", { class: fill ? "ovp-bar ovp-bar--fill" : "ovp-bar", x: x + gap, y, width: Math.max(1, L.barW - 2 * gap), height: m.top + ph - y }));
      // The stars counted into the bin, as dots.
      if (o.dots && Array.isArray(b.dots)) {
        b.dots.forEach((dot, k) => {
          const cy = m.top + ph - ((k + 0.5) / Math.max(1, b.dots.length)) * (m.top + ph - y);
          g.push(svg("circle", { class: "ovp-dot", cx: x + L.barW / 2, cy, r: fs * (q ? 0.17 : 0.22), fill: dot.color || "#fff" }));
        });
      }
    });
    // The power law ξ(m) ∝ m^−α across the bars and beyond.
    if (o.line && Array.isArray(this.data.line)) {
      const pts = this.data.line.map(([fx, n]) => `${(m.left + fx * pw).toFixed(1)},${L.y(n).toFixed(1)}`);
      g.push(svg("polyline", { class: "ovp-powerlaw", points: pts.join(" "), "stroke-width": q ? Math.max(1, fs * 0.07) : Math.max(1.2, fs * 0.11) }));
      if (this.data.lineLabel) g.push(label({ class: q ? "ovp-label ovp-halo" : "ovp-label", x: m.left + pw * 0.22, y: m.top + fs * (q ? 0.6 : 0.4), "font-size": fs * (q ? 0.82 : 0.95) }, this.data.lineLabel));
    }
    // Massive stars: one mark each, labelled with its lifetime. Quiet plots
    // draw small coloured dots with the lifetime beneath; others, bubbles.
    this.circles = [];
    const massive = o.massive === false ? [] : this.data.massive || [];
    if (massive.length) {
      const x0 = m.left + L.barsW + fs * 0.6;
      const pitch = q ? fs * 3.0 : 0;
      const cols = q ? Math.max(1, Math.floor((L.colW - fs * 0.6) / pitch)) : Math.max(1, Math.floor((L.colW - fs * 0.6) / (fs * 2.6)));
      const r = q ? fs * 0.42 : Math.min(fs * 1.15, (L.colW - fs) / (cols * 2.2));
      const rows = Math.ceil(massive.length / cols);
      const base = m.top + ph - fs * 3.4; // the lowest row, clear of the power law's tail
      const topY = q ? base - (rows - 1) * fs * 2.7 - r - fs * 1.1 : m.top + ph - rows * r * 2.3 - fs * 0.9;
      g.push(label({ class: "ovp-label", x: x0 + (L.colW - fs * 0.6) / 2, y: topY, "font-size": fs * (q ? 0.75 : 0.85), "text-anchor": "middle" }, this.data.massiveLabel || "≥ 8 M☉"));
      massive.forEach((s, k) => {
        const col = k % cols, row = Math.floor(k / cols);
        const cx = q ? x0 + pitch * (col + 0.5) : x0 + r * 1.1 + col * r * 2.3;
        const cy = q ? base - row * fs * 2.7 : m.top + ph - r * 1.15 - row * r * 2.3;
        const c = svg("circle", { class: "ovp-massive", cx, cy, r });
        const burst = q ? svg("circle", { class: "ovp-burst", cx, cy, r }) : svg("path", { class: "ovp-burst", d: starPath(cx, cy, r * 1.25) });
        const lab = q
          ? svg("text", { class: "ovp-life ovp-halo", x: cx, y: cy + r + fs * 0.85, "font-size": fs * 0.72, "text-anchor": "middle" }, o.lifetimes ? `${fmtNum(s.life)} Myr` : "")
          : svg("text", { class: "ovp-life", x: cx, y: cy, "font-size": Math.min(fs * 0.62, r * 0.62), "text-anchor": "middle", "dominant-baseline": "middle" }, o.lifetimes ? `${fmtNum(s.life)} Myr` : "");
        const grp = svg("g", { class: "ovp-massive-g" }, burst, c, lab);
        grp.dataset.k = String(k);
        g.push(grp);
        this.circles[k] = { grp, c, lab, burst, s, cx, cy, r };
      });
      if (o.threshold !== false) {
        const tx = m.left + L.barsW;
        g.push(svg("line", { class: "ovp-ref", x1: tx, x2: tx, y1: m.top + ph * 0.25, y2: m.top + ph }));
      }
    }
    this.tip = svg("text", { class: "ovp-tip", x: 0, y: 0, "font-size": fs * (q ? 0.72 : 0.8) });
    g.push(this.tip);
    this.L = L;
    this.node.replaceChildren(...g);
    this.update();
  }

  update() {
    const t = this.time;
    for (const c of this.circles || []) {
      const d = c.s.death;
      const exploded = Number.isFinite(d) && t >= d - 1e-6;
      // The burst flashes for the first few Myr after the explosion.
      const since = exploded ? t - d : -1;
      const flash = exploded ? Math.max(0, 1 - since / (this.options.flashMyr || 3)) : 0;
      c.grp.dataset.state = exploded ? "exploded" : "alive";
      if (this.quiet) {
        // A soft flash that grows and fades.
        c.burst.setAttribute("r", c.r * (1 + 2.2 * (1 - flash)));
        c.burst.style.opacity = exploded ? String(0.7 * flash) : "0";
      } else {
        c.burst.style.opacity = exploded ? String(0.35 + 0.65 * flash) : "0";
        c.burst.style.transform = `scale(${1 + flash * 0.6})`;
        c.burst.style.transformOrigin = `${c.cx}px ${c.cy}px`;
      }
      if (this.options.lifetimes) c.lab.textContent = exploded ? "SN" : `${fmtNum(c.s.life)} Myr`;
    }
  }

  bindPointer() {
    this.node.addEventListener("pointermove", (e) => {
      if (this.ctx.editing?.()) return;
      const k = Number(e.target.closest?.(".ovp-massive-g")?.dataset.k ?? NaN);
      const c = Number.isInteger(k) ? this.circles[k] : null;
      if (c === this._hover) return;
      this._hover = c;
      if (!c) { this.tip.textContent = ""; this.ctx.hoverObject(null); return; }
      const t = this.time;
      const exploded = Number.isFinite(c.s.death) && t >= c.s.death;
      this.tip.textContent = `${fmtNum(c.s.mass, 1)} M☉ · lives ${fmtNum(c.s.life)} Myr${exploded ? " · exploded" : ""}`;
      this.tip.setAttribute("x", c.cx);
      this.tip.setAttribute("y", c.cy - c.r * 1.5);
      this.tip.setAttribute("text-anchor", "middle");
      const hit = exploded && c.s.site ? c.s.site : c.s.star;
      this.ctx.hoverObject(hit || null);
    });
    this.node.addEventListener("pointerleave", () => { this._hover = null; this.tip.textContent = ""; this.ctx.hoverObject(null); });
    this.node.addEventListener("click", (e) => {
      if (this.ctx.editing?.()) return;
      const k = Number(e.target.closest?.(".ovp-massive-g")?.dataset.k ?? NaN);
      const c = Number.isInteger(k) ? this.circles[k] : null;
      if (!c) return;
      // Jump to the moment it explodes.
      if (Number.isFinite(c.s.death)) this.scrubTo(c.s.death);
      e.stopPropagation();
    });
  }
}

// ---------------------------------------------------------------- minimap

/**
 * Where the scene's (co-rotating) frame sits in the Galaxy: a face-on map
 * with the solar circle and the frame's box carried around the Galactic
 * centre by the rotation between the current time and today.
 */
class MiniMap extends BasePlot {
  constructor(el, ctx) {
    super(el, ctx);
    this.render();
  }

  render() {
    const o = this.options;
    const d = this.data;
    const fs = this.fontSize();
    // Map extent in kpc around the Galactic centre: [xmin, xmax, ymin, ymax].
    const ext = Array.isArray(d.extentKpc) ? d.extentKpc : [-12, 12, -12, 12];
    const sx = this.w / (ext[1] - ext[0]), sy = this.h / (ext[3] - ext[2]);
    const s = Math.min(sx, sy);
    const ox = (this.w - (ext[1] - ext[0]) * s) / 2, oy = (this.h - (ext[3] - ext[2]) * s) / 2;
    this.X = (x) => ox + (x - ext[0]) * s;
    this.Y = (y) => oy + (ext[3] - y) * s;
    this.s = s;
    const g = [];
    const src = this.ctx.assetUrl(d.image);
    if (!src && d.image && this.ctx.loadAsset && !this._loading) {
      this._loading = true;
      this.ctx.loadAsset(d.image).then((u) => { if (u && this.node.isConnected !== false) this.render(); });
    }
    if (src) {
      const ie = Array.isArray(d.imageExtentKpc) ? d.imageExtentKpc : ext;
      const img = svg("image", { href: src, x: this.X(ie[0]), y: this.Y(ie[3]), width: (ie[1] - ie[0]) * s, height: (ie[3] - ie[2]) * s, preserveAspectRatio: "none", class: "ovp-mw" });
      if (this.quiet) {
        // Quiet maps fade into the dark at their edges instead of ending in a square.
        const id = `ovp${Math.random().toString(36).slice(2, 8)}-fade`;
        g.push(svg("defs", {},
          svg("radialGradient", { id: `${id}-g`, cx: "50%", cy: "50%", r: "50%" },
            svg("stop", { offset: "0.72", "stop-color": "#fff", "stop-opacity": 1 }),
            svg("stop", { offset: "1", "stop-color": "#fff", "stop-opacity": 0 })),
          svg("mask", { id, maskContentUnits: "userSpaceOnUse" },
            svg("rect", { x: 0, y: 0, width: this.w, height: this.h, fill: `url(#${id}-g)` }))));
        img.setAttribute("mask", `url(#${id})`);
      }
      g.push(img);
    }
    const R0 = Number(d.solarRadiusKpc ?? 8.122);
    if (o.circle !== false) g.push(svg("circle", { class: "ovp-orbit", cx: this.X(0), cy: this.Y(0), r: R0 * s }));
    this.box = svg("rect", { class: "ovp-frame-box" });
    this.dot = svg("circle", { class: "ovp-sun", r: Math.max(2, fs * (this.quiet ? 0.2 : 0.25)) });
    this.boxLabel = svg("text", { class: this.quiet ? "ovp-tick ovp-halo" : "ovp-tick", "font-size": fs * (this.quiet ? 0.72 : 0.8), "text-anchor": "middle" }, o.boxLabel || "");
    g.push(this.box, this.dot, this.boxLabel);
    if (o.title && !this.quiet) g.push(svg("text", { class: "ovp-title", x: this.w / 2, y: fs * 1.4, "font-size": fs * 1.05, "text-anchor": "middle" }, o.title));
    this.node.replaceChildren(...g);
    this.update();
  }

  update() {
    const d = this.data;
    const t = this.time;
    const R0 = Number(d.solarRadiusKpc ?? 8.122);
    // Angle of the frame's centre around the Galactic centre: today's,
    // turned back by the circular rotation (rad/Myr) over −t.
    const phi0 = Number(d.phi0Rad ?? Math.PI);
    const omega = Number(d.omegaRadPerMyr ?? 0.0297);
    const sense = Number(d.sense ?? -1);
    const phi = phi0 + sense * omega * t;
    const cx = R0 * Math.cos(phi), cy = R0 * Math.sin(phi);
    const half = Number(d.boxKpc ?? 3) / 2;
    const deg = (-(phi - phi0) * 180) / Math.PI;
    const X = this.X(cx), Y = this.Y(cy);
    this.box.setAttribute("x", X - half * this.s);
    this.box.setAttribute("y", Y - half * this.s);
    this.box.setAttribute("width", 2 * half * this.s);
    this.box.setAttribute("height", 2 * half * this.s);
    this.box.setAttribute("transform", `rotate(${deg.toFixed(2)} ${X.toFixed(1)} ${Y.toFixed(1)})`);
    this.dot.setAttribute("cx", X);
    this.dot.setAttribute("cy", Y);
    this.boxLabel.setAttribute("x", X);
    this.boxLabel.setAttribute("y", Y + half * this.s + this.fontSize(1.1));
  }
}
