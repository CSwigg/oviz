// The presenter's story data: what a view and a story ask of it, and caption marks.
import test from "node:test";
import assert from "node:assert/strict";

import { initialViewerState } from "../../oviz/viewer/web/src/app/state.js";
import { importStates, exportStatesBlock, readViewPresent, readStoryPresent } from "../../oviz/viewer/web/src/app/states.js";
import { captionParts, plainCaption } from "../../oviz/viewer/web/src/ui/caption.js";

test("a view's presenter data is read, cleaned and dropped when empty", () => {
  assert.equal(readViewPresent(null), null);
  assert.equal(readViewPresent({}), null);
  assert.equal(readViewPresent({ hold_ms: -5, key: [], free_heading: false }), null);
  assert.deepEqual(readViewPresent({ hold_ms: 6500, key: [["dust", "Gas and dust"], ["#fff"], "x"], free_heading: 1, references: true }),
    { hold_ms: 6500, key: [["dust", "Gas and dust"]], free_heading: true, references: true });
  // A hold is kept within sane bounds.
  assert.equal(readViewPresent({ hold_ms: 1 }).hold_ms, 200);
});

test("a story's presenter data is read, cleaned and dropped when empty", () => {
  assert.equal(readStoryPresent(undefined), null);
  assert.equal(readStoryPresent({ autoplay: false, words: {}, references: [] }), null);
  assert.deepEqual(readStoryPresent({ names: false }), { names: false });
  assert.equal(readStoryPresent({ names: true }), null, "showing names is the default");
  assert.deepEqual(readStoryPresent({ autoplay: true, words: { dust: " #ff9347 ", "bad name": "red", sun: 3 }, references: [["3D dust map", "Edenhofer et al. 2024"], ["x"]] }),
    { autoplay: true, words: { dust: "#ff9347" }, references: [["3D dust map", "Edenhofer et al. 2024"]] });
});

test("presenter data survives a save and a reload of the views", () => {
  const manifest = { title: "t", time: { values: [0] }, traces: [], volumes: [], groups: [], legend: [], initialState: {} };
  const base = initialViewerState(manifest);
  const block = {
    present: { autoplay: true, words: { dust: "#ff9347" }, references: [["Orbits", "galpy, Bovy 2015"]] },
    items: [
      { id: "a", name: "First", caption: "Where the {dust|gas and dust} are.", snapshot: { current_group: "All" }, present: { hold_ms: 7000, key: [["dust", "Gas and dust"]] } },
      { id: "b", name: "Second", snapshot: { current_group: "All" } },
    ],
  };
  const project = importStates({ ...manifest, states: block }, base);
  assert.deepEqual(project.present, block.present);
  assert.deepEqual(project.items[0].present, { hold_ms: 7000, key: [["dust", "Gas and dust"]] });
  assert.equal(project.items[1].present, null);
  const saved = JSON.parse(JSON.stringify(exportStatesBlock(project)));
  assert.equal("present" in saved.items[1], false);
  const again = importStates({ ...manifest, states: saved }, base);
  assert.deepEqual(again.present, project.present);
  assert.deepEqual(again.items[0].present, project.items[0].present);
});

test("caption marks: coloured words and italics, and what is left alone", () => {
  assert.deepEqual(captionParts("Where {supernovae|supernovae} exploded near the {sun|Sun}."), [
    { text: "Where " }, { text: "supernovae", word: "supernovae" }, { text: " exploded near the " }, { text: "Sun", word: "sun" }, { text: "." },
  ]);
  assert.deepEqual(captionParts("_Gaia_ maps (_Gaia_ DR4)."), [
    { text: "Gaia", italic: true }, { text: " maps (" }, { text: "Gaia", italic: true }, { text: " DR4)." },
  ]);
  // Underscores inside names, and braces that name nothing, are plain text.
  assert.deepEqual(captionParts("NGC_3293 and IC_2602 {so} {a b|c}"), [{ text: "NGC_3293 and IC_2602 {so} {a b|c}" }]);
  assert.equal(plainCaption("The {dust|gas and dust} seen by _Gaia_."), "The gas and dust seen by Gaia.");
  assert.equal(plainCaption(""), "");
  assert.equal(plainCaption(null), "");
});
