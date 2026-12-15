// Slides: the deck model (normalising, builds, morphing, page fit, padding),
// resolving a slide's scene patch over the figure's opening State, and the
// presenter view's reading of the talk (next / previous, counters, timer).
import test from "node:test";
import assert from "node:assert/strict";

import {
  isSlideDeck, normalizeDeck, slideStepCount, elementVisibleAt, morphPlan, fitStage, windowPadding,
  resolveSceneState, scenePose, slideLabel, layerIndex,
  nextSlideIndex, nextPosition, previousPosition, slideNavAction, presenterInfo,
  stopwatch, stopwatchElapsed, stopwatchToggle, stopwatchReset, formatElapsed,
} from "../../oviz/viewer/web/src/ui/slides-model.js";
import { niceTicks, curveAt } from "../../oviz/viewer/web/src/ui/slides-plots.js";
import { makePose, poseFromEyeTarget } from "../../oviz/viewer/web/src/engine/camera.js";

const manifest = {
  traces: [
    { key: "trace-1", name: "Clusters" },
    { key: "cartoon-stars", name: "Cartoon cluster" },
  ],
  volumes: [{ key: "dust", stateKey: "dust", name: "Edenhofer+2024 Dust" }],
  images: [{ key: "mw" }],
};

const base = {
  version: 2,
  group: "all",
  time: { frame: 60, speed: 1 },
  view: { mode: "3d", pose: makePose({ target: [0, 0, 0], distance: 4000 }), anchor: { kind: "lsr" } },
  traces: { "trace-1": { visible: true, inGroup: true }, "cartoon-stars": { visible: false, inGroup: false } },
  volumes: { dust: { visible: true, opacity: 1, vmax: 1 } },
  images: { mw: { visible: true, opacity: 1 } },
  global: { pointSize: 1, grid: true },
  ext: { annotations: { items: [] } },
};

const env = { manifest, timeToFrame: (t) => 60 + t, poseFromEyeTarget, makePose };

test("only decks in the slides format are presented", () => {
  assert.equal(isSlideDeck({ schema_version: 2, available: false, slides: [] }), false);
  assert.equal(isSlideDeck({ format: "oviz-slides", slides: [] }), true);
});

test("normalising fills defaults and keeps ids unique", () => {
  const d = normalizeDeck({ format: "oviz-slides", slides: [
    { id: "a", elements: [{ kind: "text", text: "Hi <b>there</b>\nyou" }, { kind: "bogus" }, { id: "x", kind: "image" }, { id: "x", kind: "shape" }] },
    { id: "a" },
  ] });
  assert.deepEqual(d.size, [1920, 1080]);
  assert.equal(d.slides.length, 2);
  assert.notEqual(d.slides[0].id, d.slides[1].id);
  const els = d.slides[0].elements;
  assert.equal(els.length, 3, "unknown kinds are dropped");
  assert.equal(els[0].html, "Hi &lt;b&gt;there&lt;/b&gt;<br>you", "plain text is escaped, newlines kept");
  assert.notEqual(els[1].id, els[2].id);
  assert.equal(d.defaultTransition.duration_ms, 1400);
});

test("builds: steps come from element builds and step scenes", () => {
  const slide = { elements: [{ build: 0 }, { build: 2 }, { build: 1, until: 2 }], steps: {} };
  assert.equal(slideStepCount(slide), 3);
  assert.equal(slideStepCount({ elements: [], steps: { 3: { scene: {} } } }), 4);
  assert.equal(elementVisibleAt({ build: 1, until: 2 }, 0), false);
  assert.equal(elementVisibleAt({ build: 1, until: 2 }, 1), true);
  assert.equal(elementVisibleAt({ build: 1, until: 2 }, 2), false);
});

test("elements that keep their id move; the rest fade", () => {
  const plan = morphPlan(
    [{ id: "title", kind: "text" }, { id: "imf", kind: "plot" }, { id: "old", kind: "text" }],
    [{ id: "imf", kind: "plot" }, { id: "title", kind: "image" }, { id: "new", kind: "text" }],
  );
  assert.deepEqual(plan.keep.map(([a, b]) => [a.id, b.id]), [["imf", "imf"]]);
  assert.deepEqual(plan.enter.map((b) => b.id), ["title", "new"], "a changed kind re-enters");
  assert.deepEqual(plan.leave.map((a) => a.id).sort(), ["old", "title"]);
});

test("the page fits the window and its padding reaches the window edges", () => {
  const fit = fitStage([1920, 1080], 1440, 1000);
  assert.ok(Math.abs(fit.scale - 0.75) < 1e-12);
  assert.equal(fit.left, 0);
  assert.equal(fit.top, (1000 - 810) / 2);
  const pad = windowPadding({ left: 600 }, fit, 1440, 1000);
  assert.equal(pad.left, 450);
  assert.equal(pad.right, 0);
  const wide = fitStage([1920, 1080], 2400, 1080);
  assert.equal(wide.left, 240);
  assert.equal(windowPadding({ right: 480 }, wide, 2400, 1080).right, 240 + 480);
});

test("a scene patch resolves over the opening State", () => {
  const st = resolveSceneState(base, {
    time: -30,
    only: ["Cartoon cluster", "mw"],
    traces: { "cartoon-stars": { sizeScale: 2 } },
    volumes: { "Edenhofer+2024 Dust": { opacity: 0.5 } },
    camera: { target: [100, 0, 0], distance: 800, yaw: 90, pitch: 30, fov: 40 },
    global: { grid: false },
  }, env);
  assert.equal(st.time.frame, 30);
  assert.equal(st.traces["trace-1"].visible, false);
  assert.equal(st.traces["cartoon-stars"].visible, true);
  assert.equal(st.traces["cartoon-stars"].inGroup, true);
  assert.equal(st.traces["cartoon-stars"].sizeScale, 2);
  assert.equal(st.volumes.dust.visible, false, "only lists what shows");
  assert.equal(st.volumes.dust.opacity, 0.5);
  assert.equal(st.images.mw.visible, true);
  assert.equal(st.global.grid, false);
  assert.deepEqual(st.view.pose.target, [100, 0, 0]);
  assert.ok(Math.abs(st.view.pose.yaw - Math.PI / 2) < 1e-12);
  assert.equal(st.view.anchor, undefined, "a new camera lets the viewer infer its anchor");
  assert.equal(base.traces["trace-1"].visible, true, "the opening State is untouched");
  const shown = resolveSceneState(base, { show: ["cartoon-stars"], hide: ["Clusters"], anchor: "free" }, env);
  assert.equal(shown.traces["cartoon-stars"].visible, true);
  assert.equal(shown.traces["trace-1"].visible, false);
  assert.deepEqual(shown.view.anchor, { kind: "free" });
});

test("Sky gazes and eye/target cameras become poses", () => {
  const sky = scenePose({ l: 90, b: 10, fov: 70 }, "sky", env);
  assert.equal(sky.distance, 0);
  assert.ok(Math.abs(sky.yaw - Math.PI / 2) < 1e-12 && Math.abs(sky.pitch - 10 * Math.PI / 180) < 1e-12);
  const p = scenePose({ eye: [0, -1000, 500], target: [0, 0, 0], fov: 50 }, "3d", env);
  assert.ok(Math.abs(p.distance - Math.hypot(1000, 500)) < 1e-9);
  const st = resolveSceneState(base, { mode: "sky", camera: { l: 0, b: 0 } }, env);
  assert.equal(st.view.mode, "sky");
  assert.ok(st.view.returnPose, "Sky slides remember a 3D view to return to");
});

test("a scene switches Sky backgrounds by key, survey or label", () => {
  const withSky = { ...base, sky: { backgroundVisible: true, layers: [
    { key: "http://host/roman", label: "Roman Carina (WFI)", survey: "http://host/roman", opacity: 1, visible: true },
    { key: "IPAC/P/GLIMPSE360", label: "GLIMPSE360 Spitzer IR", survey: "IPAC/P/GLIMPSE360", opacity: 1, visible: false },
    { key: "P/DSS2/color", label: "DSS2 Color", survey: "P/DSS2/color", opacity: 1, visible: true },
  ] } };
  const st = resolveSceneState(withSky, { skyLayers: { "glimpse360 spitzer ir": { visible: true, opacity: 0.8 } } }, env);
  assert.deepEqual(st.sky.layers.map((l) => [l.visible, l.opacity]), [[true, 1], [true, 0.8], [true, 1]]);
  const only = resolveSceneState(withSky, { skyOnly: ["Roman Carina (WFI)"], skyLayers: { "P/DSS2/color": { opacity: 0.3 } } }, env);
  assert.deepEqual(only.sky.layers.map((l) => [l.visible, l.opacity]), [[true, 1], [false, 1], [false, 0.3]]);
  assert.equal(withSky.sky.layers[1].visible, false, "the opening State is untouched");
  assert.equal(resolveSceneState(base, { skyOnly: ["x"] }, env).sky?.layers, base.sky?.layers, "a figure without Sky backgrounds is left alone");
});

test("layers are found by key or name, case-insensitively", () => {
  const idx = layerIndex(manifest);
  assert.deepEqual(idx.find("clusters").map((x) => x.key), ["trace-1"]);
  assert.deepEqual(idx.find("EDENHOFER+2024 DUST").map((x) => x.type), ["volume"]);
  assert.deepEqual(idx.find("nothing"), []);
});

test("slide labels prefer the title, then the first text", () => {
  assert.equal(slideLabel({ title: "Intro", elements: [] }, 0), "Intro");
  assert.equal(slideLabel({ title: "", elements: [{ kind: "text", html: "<b>Mapping</b> feedback&amp;more" }] }, 0), "Mapping feedback&more");
  assert.equal(slideLabel({ title: "", elements: [] }, 4), "Slide 5");
});

// A talk: slide 2 has two builds, slide 3 is skipped, slide 4 ends it.
const talk = {
  slides: [
    { id: "a", elements: [] },
    { id: "b", elements: [{ build: 0 }, { build: 1 }, { build: 2 }] },
    { id: "c", elements: [], hidden: true },
    { id: "d", elements: [], steps: { 1: { scene: {} } } },
  ],
};

test("next and previous walk builds, then shown slides", () => {
  const s = talk.slides;
  assert.deepEqual(nextPosition(s, 0, 0), { index: 1, step: 0 });
  assert.deepEqual(nextPosition(s, 1, 1), { index: 1, step: 2 }, "the next build first");
  assert.deepEqual(nextPosition(s, 1, 2), { index: 3, step: 0 }, "skipped slides are passed over");
  assert.deepEqual(nextPosition(s, 1, 2, { editing: true }), { index: 2, step: 0 }, "but not while editing");
  assert.deepEqual(nextPosition(s, 3, 0), { index: 3, step: 1 });
  assert.equal(nextPosition(s, 3, 1), null, "the end");
  assert.deepEqual(nextPosition(s, -1, 0), { index: 0, step: 0 }, "before the first slide");
  assert.deepEqual(previousPosition(s, 3, 0), { index: 1, step: 2 }, "back to the last build shown");
  assert.deepEqual(previousPosition(s, 1, 1), { index: 1, step: 0 });
  assert.equal(previousPosition(s, 0, 0), null);
  assert.equal(nextSlideIndex(s, 1), 3);
  assert.equal(nextSlideIndex(s, 3), -1);
});

test("both windows read the same keys", () => {
  for (const k of ["ArrowRight", "PageDown", " ", "Enter"]) assert.equal(slideNavAction(k), "next", k);
  for (const k of ["ArrowLeft", "PageUp", "Backspace"]) assert.equal(slideNavAction(k), "previous", k);
  assert.equal(slideNavAction("Home"), "first");
  assert.equal(slideNavAction("End"), "last");
  for (const k of ["h", "n", "g", "Escape", "ArrowUp", "s"]) assert.equal(slideNavAction(k), null, k);
});

test("the presenter view's counters, next slide and ends", () => {
  const mid = presenterInfo(talk, 1, 1);
  assert.equal(mid.slide, 2);
  assert.equal(mid.slides, 4);
  assert.equal(mid.step, 2);
  assert.equal(mid.steps, 3);
  assert.equal(mid.buildsLeft, 1);
  assert.equal(mid.nextIndex, 3, "the next slide shown, past the skipped one");
  assert.ok(mid.canNext && mid.canPrevious);
  assert.ok(Math.abs(mid.progress - (1 + 2 / 3) / 4) < 1e-12);
  const first = presenterInfo(talk, 0, 0);
  assert.equal(first.canPrevious, false);
  assert.equal(first.buildsLeft, 0);
  const last = presenterInfo(talk, 3, 1);
  assert.equal(last.nextIndex, -1);
  assert.equal(last.canNext, false);
  assert.equal(last.progress, 1);
  const off = presenterInfo(talk, -1, 0);
  assert.equal(off.slide, 0, "no slide before the talk starts");
  assert.equal(off.nextIndex, 0);
  assert.equal(off.canPrevious, false);
  assert.equal(presenterInfo(talk, 1, 2, { editing: true }).nextIndex, 2);
});

test("the presenter's timer pauses, resumes and resets", () => {
  let w = stopwatch(1000);
  assert.equal(stopwatchElapsed(w, 61000), 60000);
  w = stopwatchToggle(w, 61000);
  assert.equal(w.start, null, "paused");
  assert.equal(stopwatchElapsed(w, 500000), 60000, "time stands still while paused");
  w = stopwatchToggle(w, 500000);
  assert.equal(stopwatchElapsed(w, 510000), 70000, "and carries on from there");
  const zero = stopwatchReset(w, 510000);
  assert.equal(stopwatchElapsed(zero, 512000), 2000, "a reset timer keeps running");
  const pausedZero = stopwatchReset(stopwatchToggle(w, 510000), 520000);
  assert.equal(pausedZero.start, null);
  assert.equal(stopwatchElapsed(pausedZero, 900000), 0, "a paused one stays at zero");
  assert.equal(formatElapsed(0), "0:00");
  assert.equal(formatElapsed(59999), "0:59");
  assert.equal(formatElapsed(754000), "12:34");
  assert.equal(formatElapsed(3723000), "1:02:03");
  assert.equal(formatElapsed(-5), "0:00");
});

test("plot helpers: nice ticks and curve lookup", () => {
  assert.deepEqual(niceTicks(0, -100, 5), [-100, -80, -60, -40, -20, 0]);
  assert.deepEqual(niceTicks(0, 3500, 7), [0, 500, 1000, 1500, 2000, 2500, 3000, 3500]);
  assert.equal(curveAt([0, -10, -20], [1, 3, 5], -15), 4);
  assert.ok(Number.isNaN(curveAt([0, -10], [1, 2], 5)));
});
