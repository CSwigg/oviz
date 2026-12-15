// Plot widgets: figures that do not live in 3D space but talk to it.
//
// A figure lists them in manifest.plots (written by oviz.slides.PlotWidgets):
//   { version: 1, items: [{ id, kind, title, description, data, options, link, size }],
//     data: { key: plot data }, assets: { id: { blob | src, mime } } }
// Each becomes a floating panel in the Widgets menu, drawn by the slide plots
// (slides-plots.js): `series` (a quantity against time), `cmd` and `imf` (a
// cluster's colour–magnitude diagram and mass function) and `minimap` (where
// the frame sits in the Galaxy), plus `image` for a picture.
//
// Every plot follows the scene: a time cursor that scrubs, stars that die and
// explode with time, hovering that finds the object in 3D. A `link` says what
// selecting a time range (⇧ drag) does to the scene:
//   { range: "age-filter" }   dim the objects not born in that range (the
//                             clusters behind a burst of star formation)
//   { range: "kde-window", volume }   show that volume's event density over
//                             exactly that range (its time and window)
// and a picture of something in the scene (a cluster's photograph) says what
// it shows, { object: { trace, index } }: hovering either highlights the
// other, clicking selects it and ◎ flies there.
// The ⚙ menu customises each plot; its settings and selection go into saved
// views with the panel's place, so a talk can open each plot as it needs.

import { h, iconButton } from "./dom.js";
import { createSlidePlot } from "./slides-plots.js";

const fmtMyr = (x) => (Math.abs(x) < 1e-9 ? "0" : String(Math.round(x * 10) / 10));

const COLORS = [["#eef2f8", "White"], ["#9cc8ff", "Blue"], ["#ffd27a", "Gold"], ["#6fdc9b", "Green"], ["#ff8a6e", "Coral"]];

/** The toggles each kind of plot offers in its ⚙ menu: [option, label, default]. */
const TOGGLES = {
  series: [["band", "Uncertainty band", true], ["hatch", "Less-constrained shading", true], ["cursor", "Time cursor", true]],
  cmd: [["isochrone", "Isochrone", true], ["symbols", "Star symbols", true], ["age", "Age label", true]],
  imf: [["dots", "Stars as dots", false], ["line", "Power law", false], ["massive", "Massive stars", true], ["lifetimes", "Lifetimes", false]],
  minimap: [["circle", "Solar circle", true]],
  image: [["round", "Round crop", false], ["caption", "Caption", true]],
};

export class PlotWidgetsPlugin {
  constructor() {
    this.name = "plot-widgets";
    this.urls = new Map();
    this.loads = new Map();
  }

  attach(ui) {
    this.ui = ui;
    const v = (this.viewer = ui.viewer);
    const P = v.manifest.plots;
    this.spec = P && Array.isArray(P.items) ? P : null;
    if (!this.spec) return;
    // A plot's ⚙ menu describes the view it was opened in: moving to another view closes it.
    v.on("state-transition-start", () => {
      const m = ui._menu;
      if (m && m.anchor.closest?.(".ov-widget[data-quiet='true']")) ui.closeMenu();
    });
    for (const item of this.spec.items) {
      if (!item?.id) continue;
      ui.widgets.register({
        id: `plot-${item.id}`,
        title: item.title || item.id,
        icon: item.kind === "image" ? "camera" : "chart",
        description: item.description || "",
        keywords: `plot chart ${item.kind || ""} ${item.keywords || ""}`,
        size: item.size || { w: 560, h: 380 },
        minSize: { w: 200, h: 160 },
        quiet: true,
        kind: item.kind || "series",
        available: () => true,
        mount: (panel) => this.mount(panel, item),
      });
    }
  }

  // ------------------------------------------------------------ data & assets

  data(ref) {
    if (ref && typeof ref === "object") return ref;
    return (typeof ref === "string" && this.spec.data?.[ref]) || null;
  }

  assetUrl(id) {
    if (!id) return null;
    if (typeof id === "string" && /^(data:|https?:|blob:)/.test(id)) return id;
    const a = this.spec.assets?.[id];
    if (!a) return null;
    return a.src || this.urls.get(id) || null;
  }

  loadAsset(id) {
    const direct = this.assetUrl(id);
    if (direct) return Promise.resolve(direct);
    const a = this.spec.assets?.[id];
    if (!a?.blob) return Promise.resolve(null);
    if (!this.loads.has(id)) {
      this.loads.set(id, this.viewer.store.get(a.blob).then((blob) => {
        const b = blob instanceof Blob ? blob : new Blob([blob], { type: a.mime || "image/png" });
        const url = URL.createObjectURL(b);
        this.urls.set(id, url);
        return url;
      }).catch(() => null));
    }
    return this.loads.get(id);
  }

  // ------------------------------------------------------------ panels

  mount(panel, item) {
    const host = h("div", { class: "ov-plotw", "data-kind": item.kind || "series" });
    panel.body.append(host);
    const defaults = { ...(item.options || {}) };
    let options = { ...defaults };
    let plot = null;
    const ctx = {
      viewer: this.viewer,
      ui: this.ui,
      resolveData: (ref) => this.data(ref),
      assetUrl: (id) => this.assetUrl(id),
      loadAsset: (id) => this.loadAsset(id),
      editing: () => false,
      // Widgets draw their plots quietly (see slides-plots.js), all at one type size that
      // scales with the window like text mode's 1920 x 1080 page.
      quiet: true,
      typeSize: () => {
        const r = this.ui.root.getBoundingClientRect();
        return Math.max(12, 21 * Math.min(r.width / 1920, r.height / 1080));
      },
      hoverObject: (hit) => this.viewer.setHover(hit && this.viewer.traceByKey.has(hit.trace) ? hit : null),
      selectObject: (hit) => { if (hit && this.viewer.traceByKey.has(hit.trace)) this.ui.select(hit); },
      onRange: item.link?.range ? (range) => { options.range = range; this.link(item, range); } : null,
    };
    const element = () => ({ id: item.id, plot: item.kind || "series", w: host.clientWidth, h: host.clientHeight, data: item.data, options });
    const render = () => {
      if (!panel.el.isConnected || host.clientWidth < 20 || host.clientHeight < 20) return;
      if (item.kind === "image") { this.renderImage(host, item, options); return; }
      if (!plot) {
        try {
          plot = createSlidePlot(element(), ctx);
          host.replaceChildren(plot.node);
        } catch (err) {
          console.warn("Oviz plot widget failed", item.id, err);
          host.replaceChildren(h("div", { class: "ov-plotw-error" }, "This plot could not be drawn."));
        }
      } else plot.setElement(element());
    };
    const target = this.linkedObject(item);
    let offHover = null;
    if (target) {
      panel.addHeadButton(iconButton("target", "Find in the scene", () => this.viewer.flyToObject(target.trace, target.index)));
      offHover = this.viewer.on("hover", (hit) => {
        host.dataset.hot = String(!!hit && hit.trace === target.trace && hit.index === target.index);
      });
    }
    panel.addHeadButton(iconButton("sliders", "Customize", (e) => this.menu(e.currentTarget, item, options, defaults, (next) => {
      options = next;
      plot?.destroy?.();
      plot = null;
      render();
    })));
    return {
      onOpen: () => requestAnimationFrame(render),
      onResize: () => render(),
      capture: () => ({ options: JSON.parse(JSON.stringify(options)) }),
      apply: (s) => {
        options = { ...defaults, ...(s && typeof s === "object" && s.options ? s.options : {}) };
        plot?.destroy?.();
        plot = null;
        // (A view that selected a range carries its result itself: the filter or the volume's window.)
        requestAnimationFrame(render);
      },
      destroy: () => { plot?.destroy?.(); offHover?.(); },
    };
  }

  /** The object a picture shows, when it is in this figure. */
  linkedObject(item) {
    const o = item.link?.object;
    const index = Number(o?.index);
    return o && this.viewer.traceByKey.has(o.trace) && Number.isInteger(index) && index >= 0 ? { trace: o.trace, index } : null;
  }

  renderImage(host, item, options) {
    const img = h("img", { class: "ov-plotw-img", alt: item.title || "", draggable: "false" });
    img.style.objectFit = options.fit === "cover" || options.round ? "cover" : "contain";
    if (options.round) {
      // A round crop stays round: a centred circle as large as the panel allows.
      img.dataset.round = "true";
    }
    const url = this.assetUrl(item.asset || item.data?.image);
    if (url) img.src = url;
    else this.loadAsset(item.asset || item.data?.image).then((u) => { if (u) img.src = u; });
    const parts = [img];
    // A picture is captioned with its name (its panel has no title bar), or the caption given.
    const caption = item.caption || item.title;
    if (options.caption !== false && caption) {
      const cap = h("div", { class: "ov-plotw-caption" }, caption);
      // Captions at the plots' type size, which scales with the window.
      const r = this.ui.root.getBoundingClientRect();
      cap.style.fontSize = `${Math.max(12, 21 * Math.min(r.width / 1920, r.height / 1080)).toFixed(1)}px`;
      parts.push(cap);
    }
    host.replaceChildren(...parts);
    const target = this.linkedObject(item);
    if (target && !host.dataset.linked) {
      host.dataset.linked = "true";
      img.title = "Hover to find it in the scene; click to select it";
      host.addEventListener("pointerenter", () => this.viewer.setHover(target));
      host.addEventListener("pointerleave", () => this.viewer.setHover(null));
      host.addEventListener("click", () => this.ui.select(target));
    }
  }

  /** The ⚙ menu: the plot's own toggles, its colour, how dragging works, and a reset. */
  menu(anchor, item, options, defaults, done) {
    const kind = item.kind || "series";
    const items = [];
    for (const [key, label, def] of TOGGLES[kind] || []) {
      const on = options[key] === undefined ? def : options[key] !== false;
      items.push({ label, checked: on, run: () => done({ ...options, [key]: !on }) });
    }
    if (kind === "cmd") {
      const all = !Number.isFinite(Number(options.faintAbove));
      items.push({ label: "Every member star", checked: all, run: () => {
        const next = { ...options };
        if (all) next.faintAbove = defaults.faintAbove ?? 1.25; else delete next.faintAbove;
        done(next);
      } });
      items.push({ label: options.ageMode === "live" ? "Age: follows time" : "Age: today's", icon: "orbit", run: () => done({ ...options, ageMode: options.ageMode === "live" ? "static" : "live" }) });
    }
    if (kind === "imf") {
      items.push({ label: options.bars === "fill" ? "Bars: filled" : "Bars: outlined", icon: "box", run: () => done({ ...options, bars: options.bars === "fill" ? "outline" : "fill" }) });
    }
    if (kind === "minimap") {
      const big = Number(options.boxKpc ?? item.data?.boxKpc ?? 3) > 3;
      items.push({ label: big ? "Frame: 6 kpc" : "Frame: 3 kpc", icon: "box", run: () => done({ ...options, boxKpc: big ? 3 : 6 }) });
    }
    if (kind === "image") {
      items.push({ label: options.fit === "cover" ? "Fill the panel" : "Fit the picture", icon: "expand", run: () => done({ ...options, fit: options.fit === "cover" ? "contain" : "cover" }) });
    }
    if (kind === "series") {
      const cur = options.color || COLORS[0][0];
      const i = Math.max(0, COLORS.findIndex(([c]) => c === cur));
      const [nextColor, nextName] = COLORS[(i + 1) % COLORS.length];
      items.push({ label: `Line colour: ${COLORS[i][1]} → ${nextName}`, icon: "sun", run: () => done({ ...options, color: nextColor }) });
      if (item.link?.range) {
        const brush = options.dragMode === "brush";
        items.push({ label: brush ? "Drag selects a range" : "Drag scrubs time (⇧ selects)", icon: "pointer", run: () => done({ ...options, dragMode: brush ? "scrub" : "brush" }) });
        if (Array.isArray(options.range)) items.push({ label: "Clear the selection", icon: "close", run: () => { this.link(item, null); done({ ...options, range: null }); } });
      }
    }
    items.push("-", { label: "Reset", icon: "undo", run: () => { if (item.link?.range) this.link(item, null, { quiet: true }); done({ ...defaults }); } });
    this.ui.menu(anchor, items, { title: item.title || "Plot", align: "right" });
  }

  // ------------------------------------------------------------ links to the scene

  /** Apply a selected range [later, earlier] (Myr; null clears) to the scene. */
  link(item, range, { quiet = false } = {}) {
    const v = this.viewer;
    const kind = item.link?.range;
    if (kind === "age-filter") {
      const f = this.ui.filter;
      if (!f) return;
      if (!range) { if (f.param?.key === "ageNow") f.setRange(null); return; }
      // Lookback t is −age: objects born in [t_early, t_late] have ages [−t_late, −t_early].
      const ages = [Math.max(0, -Math.max(range[0], range[1])), Math.max(0, -Math.min(range[0], range[1]))];
      f.applyState({ param: "ageNow", range: ages, mode: item.link.mode || "dim" });
      if (!quiet) this.ui.toast(`Clusters born ${ages[0].toFixed(0)}–${ages[1].toFixed(0)} Myr ago`, { ms: 1800 });
    } else if (kind === "kde-window") {
      const key = item.link.volume;
      if (!key || !v.state.volumes[key]) return;
      if (!range) {
        v.setVolumeState(key, { kdeTimeWindowMyr: item.link.window ?? 10 });
        return;
      }
      // The density is built on its time grid: snap the range to it, so the
      // map shows exactly the supernovae the label names.
      const sample = Number(v.volumeSpecs?.find((sp) => sp.key === key)?.procedural?.sampleMyr) || 1;
      const tl = v.timeline;
      const late = Math.max(tl.min, Math.min(tl.max, Math.round(Math.max(range[0], range[1]) / sample) * sample));
      const early = Math.min(late - sample, Math.round(Math.min(range[0], range[1]) / sample) * sample);
      tl.pause();
      tl.setTime(late);
      v.setVolumeState(key, { visible: true, kdeTimeWindowMyr: late - early });
      if (!quiet) this.ui.toast(`ccSNe from ${fmtMyr(-early)} to ${fmtMyr(-late)} Myr ago`, { ms: 1800 });
    }
    v.renderer.invalidate();
  }
}
