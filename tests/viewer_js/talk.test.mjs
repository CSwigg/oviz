// Talks built from saved views: a view's stage (where the scene centres when
// its plots cover part of the window), views written as scene patches with
// their own text and widgets, and plots that steer the scene.
import test from "node:test";
import assert from "node:assert/strict";

import { Camera, makePose, poseFromEyeTarget, normalizeStage, stageState, lerpStage } from "../../oviz/viewer/web/src/engine/camera.js";
import { importStates } from "../../oviz/viewer/web/src/app/states.js";
import { PlotWidgetsPlugin } from "../../oviz/viewer/web/src/ui/plot-widgets.js";
import { richText } from "../../oviz/viewer/web/src/ui/slides-plots.js";

function camera({ padding = {}, stage = null } = {}) {
  const cam = new Camera();
  cam.setViewport(1600, 900);
  cam.pose = makePose({ target: [50, -20, 10], distance: 1200, yaw: 0.6, pitch: -0.4, fov: 40 });
  cam.setPadding(padding);
  if (stage) cam.setStage(stage);
  cam.update(1e4);
  return cam;
}

test("a stage centres the scene in the part of the view its plots leave", () => {
  const cam = camera({ stage: { left: 0.5 } });
  assert.deepEqual(cam.center, [1200, 450]);
  const s = cam.project(cam.pose.target);
  assert.ok(Math.abs(s[0] - 1200) < 1e-3 && Math.abs(s[1] - 450) < 1e-3);
  // Fractions are of the view a host page leaves (padding), and compose with it.
  const both = camera({ padding: { right: 400 }, stage: { left: 0.5, top: 0.2 } });
  assert.deepEqual(both.center, [900, 540]);
  // The pose (so every link and saved view) is the same with and without it.
  assert.deepEqual(camera({ stage: { right: 0.4 } }).pose, camera().pose);
});

test("stages keep a fifth of each axis and read back as null when empty", () => {
  assert.deepEqual(normalizeStage(null), { top: 0, right: 0, bottom: 0, left: 0 });
  const n = normalizeStage({ left: 0.7, right: 0.7, top: -1, bottom: "x" });
  assert.ok(Math.abs(n.left + n.right - 0.8) < 1e-12 && n.top === 0 && n.bottom === 0);
  assert.equal(stageState({ left: 0, top: 0 }), null);
  assert.deepEqual(stageState({ left: 0.333333 }), { top: 0, right: 0, bottom: 0, left: 0.3333 });
  assert.deepEqual(lerpStage(null, { left: 0.6 }, 0.5), { top: 0, right: 0, bottom: 0, left: 0.3 });
});

const manifest = {
  traces: [{ key: "trace-3", name: "Clusters (< 60 Myr)" }, { key: "cartoon-stars", name: "Cartoon cluster" }],
  volumes: [{ key: "supernova-density", stateKey: "supernova-density", name: "Reconstructed ccSNe" }],
  images: [],
};
const base = {
  version: 2,
  group: "all",
  time: { frame: 60, speed: 1 },
  view: { mode: "3d", pose: makePose({ target: [0, 0, 0], distance: 4000 }), anchor: { kind: "lsr" } },
  traces: { "trace-3": { visible: true, inGroup: true }, "cartoon-stars": { visible: false, inGroup: false } },
  volumes: { "supernova-density": { visible: true, opacity: 1, kdeTimeWindowMyr: 10 } },
  images: {},
  global: { coRotate: 0 },
  ext: { ui: { selection: { trace: "trace-3", index: 4 } }, text: null, widgets: null, stage: null },
};
const env = { manifest, timeToFrame: (t) => 60 + t, poseFromEyeTarget, makePose };

test("a talk's views are scene patches carrying their text, plots and stage", () => {
  const block = {
    items: [{
      id: "v49", name: "Star formation bursts", camera: "follow",
      scene: {
        only: ["Clusters (< 60 Myr)"], time: -30, camera: { target: [0, 0, 0], distance: 2600, yaw: 90, pitch: -62 },
        ext: {
          text: { version: 1, items: [{ id: "t", html: "Star formation", pin: "screen", anchor: "tc", x: 0, y: 30, w: 900 }] },
          widgets: { open: { "plot-sfr": { rect: { fx: 0.015, fy: 0.11, fw: 0.6, fh: 0.85 }, state: { options: { band: false } } } } },
          filter: null, stage: { left: 0.62 }, ui: { selection: null },
        },
      },
    }],
  };
  const { items } = importStates({ ...manifest, states: block }, base, env);
  assert.equal(items.length, 1);
  const st = items[0].state;
  assert.equal(st.time.frame, 30);
  assert.equal(st.traces["cartoon-stars"].visible, false);
  assert.equal(st.volumes["supernova-density"].visible, false);
  assert.equal(st.ext.text.items[0].html, "Star formation");
  assert.deepEqual(st.ext.widgets.open["plot-sfr"].rect, { fx: 0.015, fy: 0.11, fw: 0.6, fh: 0.85 });
  assert.deepEqual(st.ext.stage, { left: 0.62 });
  // A view says what is selected (here nothing), so a selection never leaks into the next view.
  assert.equal(st.ext.ui.selection, null);
  // Without the scene's environment (no viewer yet), scene items are skipped.
  assert.equal(importStates({ ...manifest, states: block }, base).items.length, 0);
});

function fakeUi({ sample = 2 } = {}) {
  const calls = { filter: [], volume: [], toast: [], time: [] };
  const timeline = { min: -60, max: 0, pause() {}, setTime(t) { calls.time.push(t); } };
  const viewer = {
    timeline, state: { volumes: { "supernova-density": { kdeTimeWindowMyr: 10 } } },
    volumeSpecs: [{ key: "supernova-density", procedural: { kind: "event-kde", sampleMyr: sample } }],
    setVolumeState(key, patch) { calls.volume.push([key, patch]); },
    renderer: { invalidate() {} },
  };
  const ui = {
    filter: { param: { key: "ageAt" }, applyState(f) { calls.filter.push(f); }, setRange(r) { calls.filter.push(["range", r]); } },
    toast(text) { calls.toast.push(text); },
  };
  const plugin = new PlotWidgetsPlugin();
  plugin.ui = ui;
  plugin.viewer = viewer;
  return { plugin, calls };
}

test("selecting a burst of star formation dims the clusters not born in it", () => {
  const { plugin, calls } = fakeUi();
  plugin.link({ link: { range: "age-filter" } }, [-28.2, -37.9]);
  assert.deepEqual(calls.filter[0].param, "ageNow");
  assert.equal(calls.filter[0].mode, "dim");
  assert.ok(Math.abs(calls.filter[0].range[0] - 28.2) < 1e-9 && Math.abs(calls.filter[0].range[1] - 37.9) < 1e-9);
  assert.match(calls.toast[0], /born 28–38 Myr ago/);
});

test("selecting a stretch of the supernova rate shows exactly those supernovae", () => {
  const { plugin, calls } = fakeUi({ sample: 2 });
  const item = { link: { range: "kde-window", volume: "supernova-density", window: 10 } };
  plugin.link(item, [-10.08, -19.6]);
  // Snapped to the density's 2 Myr time grid: (−20, −10].
  assert.deepEqual(calls.time, [-10]);
  assert.deepEqual(calls.volume[0], ["supernova-density", { visible: true, kdeTimeWindowMyr: 10 }]);
  assert.match(calls.toast[0], /from 20 to 10 Myr ago/);
  // A selection never collapses to nothing, and clearing it restores the window.
  plugin.link(item, [-31, -31.4]);
  assert.deepEqual(calls.volume[1], ["supernova-density", { visible: true, kdeTimeWindowMyr: 2 }]);
  plugin.link(item, null);
  assert.deepEqual(calls.volume[2], ["supernova-density", { kdeTimeWindowMyr: 10 }]);
});

// A few DOM calls are all rich text needs.
function fakeDocument() {
  const node = (tag) => ({
    tag, attrs: {}, children: [],
    setAttribute(k, v) { this.attrs[k] = v; },
    append(...c) { this.children.push(...c); },
    set textContent(v) { this.children = v ? [{ text: String(v) }] : []; },
  });
  return { createElementNS: (_, tag) => node(tag), createTextNode: (text) => ({ text }) };
}

test("plot labels typeset sub- and superscripts", () => {
  const saved = globalThis.document;
  globalThis.document = fakeDocument();
  try {
    const read = (el) => el.children.map((c) => (c.tag ? `${c.attrs["baseline-shift"]}(${c.children.map((x) => x.text).join("")})` : c.text)).join("");
    const el = () => document.createElementNS("svg", "text");
    assert.equal(read(richText(el(), "A_V = .5")), "Asub(V) = .5");
    assert.equal(read(richText(el(), "ξ(m) ∝ m^−α")), "ξ(m) ∝ msuper(−α)");
    assert.equal(read(richText(el(), "Clustering ratio, d_rand / d_data")), "Clustering ratio, dsub(rand) / dsub(data)");
    assert.equal(read(richText(el(), "SFR (M☉ Myr^{-1})")), "SFR (M☉ Myrsuper(-1))");
    assert.equal(read(richText(el(), "Time Relative to Present (Myr)")), "Time Relative to Present (Myr)");
  } finally {
    globalThis.document = saved;
  }
});

test("a view saved before the figure gained a layer never shows it", () => {
  const base2 = {
    ...base,
    traces: { ...base.traces, "new-trace": { visible: true, inGroup: true, opacity: 0.7 } },
    volumes: { ...base.volumes, "ivs-shell": { visible: false, opacity: 0.6, colormap: "copper" } },
  };
  const saved = cloneState(base);
  saved.traces["trace-3"] = { visible: false, inGroup: false };
  const { items } = importStates({ ...manifest, states: { items: [{ id: "old", name: "Old view", state: saved }] } }, base2, env);
  const st = items[0].state;
  // Layers it knew keep exactly what it saved.
  assert.deepEqual(st.traces["trace-3"], { visible: false, inGroup: false });
  assert.deepEqual(st.volumes["supernova-density"], base.volumes["supernova-density"]);
  // Layers added since: the opening view's settings, hidden.
  assert.deepEqual(st.traces["new-trace"], { visible: false, inGroup: false, opacity: 0.7 });
  assert.deepEqual(st.volumes["ivs-shell"], { visible: false, opacity: 0.6, colormap: "copper" });
});

function cloneState(s) {
  return JSON.parse(JSON.stringify(s));
}

test("saves are named after the opened file with the date and time", async () => {
  const { saveStamp, saveBase } = await import("../../oviz/viewer/web/src/app/export.js");
  assert.equal(saveStamp(new Date(2026, 9, 19, 16, 2, 7)), "2026-10-19_16-02-07");
  assert.equal(saveBase("eso_presentation.html"), "eso_presentation");
  assert.equal(saveBase("eso_presentation_2026-10-19_16-02-07.html"), "eso_presentation", "a dated copy saves under the same name");
  assert.equal(saveBase("eso_presentation_2026-10-19_16-02-07-2.html"), "eso_presentation");
});

test("a file opened later shows the latest work, never an older save over a newer file", async () => {
  const { draftDecision } = await import("../../oviz/viewer/web/src/app/states.js");
  const saved = { base: "2026-10-19T21:05:09.000Z", clean: true, savedAs: "talk_2026-10-19_17-05-09.html" };
  // An older save (or one from before saves were dated) opened again: the latest save shows.
  assert.equal(draftDecision(saved, "2026-10-19T20:55:39.000Z", false), "latest");
  assert.equal(draftDecision(saved, "", false), "latest");
  // That save itself, or a newer file (a later save, or changes made for you): the file as it is.
  assert.equal(draftDecision(saved, "2026-10-19T21:05:09.000Z", false), "none");
  assert.equal(draftDecision(saved, "2026-10-19T21:30:00.000Z", false), "none");
  // Unsaved edits: restored over their own save or an older one; only offered over a newer file.
  const edits = { base: "2026-10-19T21:05:09.000Z", clean: false };
  assert.equal(draftDecision(edits, "2026-10-19T21:05:09.000Z", false), "unsaved");
  assert.equal(draftDecision(edits, "", false), "unsaved");
  assert.equal(draftDecision(edits, "2026-10-19T21:30:00.000Z", false), "offer");
  assert.equal(draftDecision({ items: [] }, "2026-10-19T21:30:00.000Z", false), "unsaved", "a draft from before dates: as before");
  assert.equal(draftDecision(edits, "", true), "none");
});

test("a view's layer list leaves the galactic grid to G", async () => {
  const { resolveSceneState } = await import("../../oviz/viewer/web/src/ui/slides-model.js");
  const m = { ...manifest, traces: [...manifest.traces, { key: "trace-15", name: "GC Ring", showInLegend: false }] };
  const st = resolveSceneState({ ...base, traces: { ...base.traces, "trace-15": { visible: true } } }, { only: ["Cartoon cluster"] }, { ...env, manifest: m });
  assert.equal(st.traces["cartoon-stars"].visible, true);
  assert.equal(st.traces["trace-3"].visible, false);
  assert.equal(st.traces["trace-15"].visible, true, "the grid's ring is G's to show or hide");
});

test("a new view keeps the plots you have open, but not the last view's words", async () => {
  const { newViewContent } = await import("../../oviz/viewer/web/src/ui/text-model.js");
  const blank = { text: { version: 1, items: [] }, annotations: { groups: [], items: [] }, widgets: null, stage: null };
  const seen = {
    text: { version: 1, items: [
      { id: "a", html: "Last view's title", pin: "screen", anchor: "tc", x: 0, y: 70, w: 900 },
      { id: "b", html: "Kept caption", pin: "screen", anchor: "tc", x: 0, y: 120, w: 900, keep: true },
    ] },
    widgets: { open: { "plot-sfr": { rect: { fx: 0.1, fy: 0.5, fw: 0.3, fh: 0.4 }, state: null }, "plot-rate": { rect: null, state: null } } },
    stage: { padding: 0.3 },
  };
  const out = newViewContent(blank, seen);
  assert.deepEqual(out.text.items.map((b) => b.id), ["b"]);
  assert.deepEqual(Object.keys(out.widgets.open), ["plot-sfr", "plot-rate"]);
  assert.equal(out.stage, null);
  assert.deepEqual(out.annotations, blank.annotations);
  // Nothing open: no plots.
  assert.equal(newViewContent(blank, { text: blank.text, widgets: null }).widgets, null);
});
