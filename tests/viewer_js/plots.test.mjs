// Slide plots follow scene time, including the silent time steps of a view's
// transition (a mass-function panel's massive stars burst as a sweep passes
// their explosions, not only when it lands).
import test from "node:test";
import assert from "node:assert/strict";

function fakeEl() {
  return {
    attrs: {}, children: [], style: {}, dataset: {}, textContent: "",
    setAttribute(k, v) { this.attrs[k] = v; }, getAttribute(k) { return this.attrs[k]; }, removeAttribute() {},
    append(...c) { this.children.push(...c); }, appendChild(c) { this.children.push(c); return c; }, replaceChildren(...c) { this.children = c; },
    addEventListener() {}, removeEventListener() {}, remove() {}, querySelector() { return null; }, querySelectorAll() { return []; },
    closest() { return null; }, getBoundingClientRect() { return { left: 0, top: 0, width: 100, height: 100 }; },
    classList: { add() {}, remove() {}, toggle() {}, contains() { return false; } },
  };
}

test("plots follow time through a transition's silent frames, once per change", async () => {
  globalThis.document = { createElementNS: () => fakeEl(), createElement: () => fakeEl(), createTextNode: (t) => ({ textContent: t }) };
  const { createSlidePlot } = await import("../../oviz/viewer/web/src/ui/slides-plots.js");
  const listeners = {};
  const viewer = {
    timeline: { time: -36, min: -60, max: 0 }, renderer: { beforeRender: [] },
    on(name, fn) { (listeners[name] ||= []).push(fn); return () => {}; },
  };
  const ctx = { viewer, quiet: true, typeSize: () => 14,
    resolveData: () => ({ bins: [{ lo: 1, hi: 2, n: 3 }], massive: [{ mass: 10, life: 20, death: -16 }] }) };
  const plot = createSlidePlot({ plot: "imf", w: 400, h: 300, data: "d", options: { massive: true } }, ctx);
  assert.equal(viewer.renderer.beforeRender.length, 1);
  let calls = 0;
  const orig = plot.onTime.bind(plot);
  plot.onTime = () => { calls++; orig(); };
  const frame = () => { for (const fn of viewer.renderer.beforeRender) fn(0); };
  viewer.timeline.time = -20; frame();  // a transition step: no "time" event
  frame();                              // the same time again: nothing to do
  viewer.timeline.time = -10; for (const fn of listeners.time) fn();
  frame();                              // already followed through the event
  assert.equal(calls, 2);
  plot.destroy();
  assert.equal(viewer.renderer.beforeRender.length, 0);
  delete globalThis.document;
});
