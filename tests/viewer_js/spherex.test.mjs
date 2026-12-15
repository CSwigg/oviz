// SPHEREx's dust-and-gas sky and its balance slider (web/src/sky/spherex.js).
import test from "node:test";
import assert from "node:assert/strict";

import { SPHEREX_ID, registerSpherex, spherexOffered, isSpherex, balanceOf, snapBalance, describeBalance, expandSpherex } from "../../oviz/viewer/web/src/sky/spherex.js";
import { curatedSurvey, thumbKey, SKY_SURVEYS } from "../../oviz/viewer/web/src/sky/catalog.js";
import { surveySources } from "../../oviz/viewer/web/src/sky/mirrors.js";
import { wavelengthStops } from "../../oviz/viewer/web/src/sky/stack.js";

const layer = (balance, extra = {}) => ({ key: SPHEREX_ID, survey: SPHEREX_ID, label: "SPHEREx", opacity: 1, visible: true, balance, ...extra });
const DSS2 = { key: "P/DSS2/color", survey: "P/DSS2/color", opacity: 1, visible: false };

test("SPHEREx is offered only when the figure says where its tiles are", () => {
  assert.equal(expandSpherex([layer(0.5)]).length, 1, "nothing expands before it is offered");
  assert.equal(registerSpherex(null), false);
  assert.equal(registerSpherex({ base: "" }), false);
  assert.equal(spherexOffered(), false);
  assert.equal(registerSpherex({ base: "nov17_spherex_sky" }, "https://example.org/figs/nov17.html"), true);
  assert.equal(spherexOffered(), true);
  // Tiles beside the page, by a stable ID (saved views do not name the host).
  assert.equal(surveySources(SPHEREX_ID).direct, "https://example.org/figs/nov17_spherex_sky/dustgas");
  assert.equal(surveySources("Oviz/P/SPHEREx/DR1/dust").primary, "https://example.org/figs/nov17_spherex_sky/dust");
  assert.equal(surveySources("Oviz/P/SPHEREx/DR1/hydrogen").primary, "https://example.org/figs/nov17_spherex_sky/hydrogen");
  // A curated survey: in the picker, on the wavelength slider, with its own thumbnail.
  assert.equal(curatedSurvey(SPHEREX_ID).label, "SPHEREx");
  assert.equal(thumbKey(SPHEREX_ID), "oviz_p_spherex_dr1_dust-gas");
  for (let i = 1; i < SKY_SURVEYS.length; i++) assert.ok(SKY_SURVEYS[i].lambda >= SKY_SURVEYS[i - 1].lambda);
  assert.ok(wavelengthStops([]).some((s) => s.id === SPHEREX_ID));
  // Registering again (another page base) keeps one entry.
  registerSpherex({ base: "https://tiles.example.org/sx/" });
  assert.equal(SKY_SURVEYS.filter((s) => s.id === SPHEREX_ID).length, 1);
  assert.equal(surveySources(SPHEREX_ID).direct, "https://tiles.example.org/sx/dustgas");
  // Several places, in order: the folder beside the page, then a server (a
  // talk opened from disk cannot read the folder, so the server answers).
  assert.equal(registerSpherex({ base: ["sx", "", "http://localhost:8765/sx"] }, "file:///Users/me/talk/talk.html"), true);
  assert.equal(surveySources(SPHEREX_ID).primary, "file:///Users/me/talk/sx/dustgas");
  assert.deepEqual(surveySources("Oviz/P/SPHEREx/DR1/dust").mirrors, ["http://localhost:8765/sx/dust"]);
  assert.equal(registerSpherex({ base: [] }), false);
});

test("the balance crossfades the dust-and-gas sky with one end image, in a fixed order", () => {
  registerSpherex({ base: "sx" }, "https://example.org/");
  const keys = (list) => list.map((l) => l.key);
  const at = (b, extra) => Object.fromEntries(expandSpherex([layer(b, extra), DSS2]).map((l) => [l.key.split("~")[1] || l.key, l]));
  // Always hydrogen, dust, then the sky (sliding never reorders Aladin's layers).
  assert.deepEqual(keys(expandSpherex([layer(0), DSS2])), [`${SPHEREX_ID}~hydrogen`, `${SPHEREX_ID}~dust`, SPHEREX_ID, "P/DSS2/color"]);
  let s = at(0);
  assert.equal(s.hydrogen.visible, false);
  assert.equal(s.dust.visible, false);
  assert.equal(s[SPHEREX_ID].opacity, 1);
  s = at(-1);
  assert.equal(s.dust.opacity, 1);
  assert.equal(s[SPHEREX_ID].visible, false);
  s = at(0.25);
  assert.equal(s.hydrogen.opacity, 0.25);
  assert.equal(s.dust.visible, false);
  assert.equal(s[SPHEREX_ID].opacity, 1);
  // Blended at o over another survey: o·((1 − f)·sky + f·image) + (1 − o)·below.
  s = at(-0.5, { opacity: 0.6 });
  const x = s.dust.opacity, y = s[SPHEREX_ID].opacity;
  assert.ok(Math.abs(x - 0.3) < 1e-9);
  assert.ok(Math.abs((1 - x) * y - 0.3) < 1e-9, "sky weight");
  assert.ok(Math.abs((1 - x) * (1 - y) - 0.4) < 1e-9, "what is below");
  // A hidden SPHEREx layer shows nothing; other layers pass through untouched.
  assert.ok(expandSpherex([layer(0.7, { visible: false })]).every((l) => l.visible === false));
  assert.equal(expandSpherex([layer(0), DSS2]).at(-1), DSS2);
});

test("the slider reads, snaps and clamps like the Mac app's", () => {
  assert.ok(isSpherex({ survey: "oviz/p/spherex/dr1/dust-gas" }));
  assert.ok(!isSpherex({ survey: "P/DSS2/color" }));
  assert.equal(balanceOf({}), 0);
  assert.equal(balanceOf({ balance: 3 }), 1);
  assert.equal(snapBalance(-0.97), -1);
  assert.equal(snapBalance(0.03), 0);
  assert.equal(snapBalance(0.5), 0.5);
  assert.equal(describeBalance(0), "Dust and gas");
  assert.equal(describeBalance(-1), "Dust · PAH 3.3 µm");
  assert.equal(describeBalance(1), "Hydrogen · Brackett α 4.05 µm");
  assert.equal(describeBalance(0.4), "Dust and gas – Hydrogen");
});
