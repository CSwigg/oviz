// Sky imagery while the CDS is down: survey mirrors, stand-ins, the Aladin
// Lite fallback and thumbnails that do not need hips2fits.
import test from "node:test";
import assert from "node:assert/strict";

import { SURVEY_SOURCES, SurveyResolver, firstLive, probeProperties, serverName, surveySources } from "../../oviz/viewer/web/src/sky/mirrors.js";
import { loadAladinFrom, ALADIN_NPM_VERSION } from "../../oviz/viewer/web/src/sky/aladin.js";
import { SKY_SURVEYS, normSurveyId, thumbnailUrl, onThumbError, hips2fitsAvailable, SKY_THUMB_PLACEHOLDER } from "../../oviz/viewer/web/src/sky/catalog.js";

const PROPS = "hips_order          = 9\nhips_frame          = equatorial\nhips_tile_format    = jpeg\n";
const CDS_DOWN_PAGE = "<!DOCTYPE html><html><head><title>Page unavailable - CDS</title></head><body>…</body></html>";

/**
 * A fake network. `routes` maps a URL prefix to "ok" (a properties file),
 * "page" (the CDS's 404 page), "html200", "hang" (never answers until
 * aborted), "slow" (a properties file after `slowMs`) or "refused".
 * Requests are recorded.
 */
function network(routes, { registry = null, slowMs = 0 } = {}) {
  const seen = [];
  const fetchImpl = (url, opts = {}) => {
    seen.push(url);
    if (registry && url.startsWith("https://alasky.cds.unistra.fr/MocServer/query")) {
      return Promise.resolve({ ok: true, status: 200, json: async () => registry(url), text: async () => JSON.stringify(registry(url)) });
    }
    const hit = Object.keys(routes).filter((p) => url.startsWith(p)).sort((a, b) => b.length - a.length)[0];
    const kind = hit ? routes[hit] : "refused";
    if (kind === "ok") return Promise.resolve({ ok: true, status: 200, text: async () => PROPS });
    if (kind === "page") return Promise.resolve({ ok: false, status: 404, text: async () => CDS_DOWN_PAGE });
    if (kind === "html200") return Promise.resolve({ ok: true, status: 200, text: async () => CDS_DOWN_PAGE });
    if (kind === "hang") {
      return new Promise((_, reject) => opts.signal?.addEventListener("abort", () => reject(new Error("aborted"))));
    }
    if (kind === "slow") {
      return new Promise((resolve, reject) => {
        const t = setTimeout(() => resolve({ ok: true, status: 200, text: async () => PROPS }), slowMs);
        opts.signal?.addEventListener("abort", () => { clearTimeout(t); reject(new Error("aborted")); });
      });
    }
    return Promise.reject(new TypeError("Failed to fetch"));
  };
  return { fetchImpl, seen };
}

const FAST = { timeoutMs: 120, patientTimeoutMs: 400, hedgeMs: 20, graceMs: 15, primaryGraceMs: 60 };
const ESA = "https://cdn.skies.esac.esa.int";
const IRSA = "https://irsa.ipac.caltech.edu/data/hips";
const CDS = "https://alasky.cds.unistra.fr";
// Everything but the CDS answers (12 Nov 2026).
const MIRRORS_UP = { [`${ESA}/`]: "ok", [`${IRSA}/`]: "ok", "https://hips.china-vo.org/": "ok", "https://casda.csiro.au/": "ok", "https://stpubdata.s3.us-east-1.amazonaws.com/": "ok" };

test("every curated survey has its servers listed, under every spelling", () => {
  for (const s of SKY_SURVEYS) {
    const src = surveySources(s.id);
    assert.ok(src, s.id);
    assert.ok(src.primary || src.mirrors.length, s.id);
    // A survey with no copy anywhere names a stand-in, or is CO (none exists).
    if (!src.mirrors.length && !/glimpse/i.test(s.id)) assert.ok(src.standIn || normSurveyId(s.id) === "p/co", s.id);
  }
  assert.equal(surveySources("CDS/P/DSS2/color").primary, `${CDS}/DSS/DSSColor`);
  assert.equal(surveySources("ivo://CDS/P/DSS2/color").mirrors[0], `${ESA}/DSSColor`);
  assert.equal(surveySources("P/GLIMPSE360").direct, `${IRSA}/Spitzer/GLIMPSE360`);
  // A figure that names a survey by URL, on any CDS host or a mirror, finds its copies.
  assert.equal(surveySources("http://alasky.u-strasbg.fr/DSS/DSSColor/").primary, `${CDS}/DSS/DSSColor`);
  assert.equal(surveySources(`${IRSA}/CDS/2MASS/Color`).direct, `${IRSA}/CDS/2MASS/Color`);
  assert.equal(surveySources("P/not/a/survey"), null);
  // The plan's stand-ins: Mellinger, Pan-STARRS and DECaLS as DSS2, AKARI as ESA's AKARI.
  for (const id of ["P/Mellinger/color", "P/PanSTARRS/DR1/color-z-zg-g", "P/DECaLS/DR5/color"]) assert.equal(surveySources(id).standIn.id, "P/DSS2/color");
  assert.equal(surveySources("P/AKARI/FIS/Color").standIn.url, `${ESA}/AKARI/color`);
  assert.equal(SURVEY_SOURCES["p/co"].mirrors.length, 0);
  assert.equal(serverName(`${ESA}/DSSColor`), "ESA");
  assert.equal(serverName("irsa.ipac.caltech.edu"), "IRSA");
  assert.equal(serverName(`${CDS}/CO`), "CDS");
});

test("a probe accepts only a real properties file", async () => {
  const { fetchImpl } = network({ "https://a/": "ok", "https://b/": "page", "https://c/": "html200", "https://d/": "hang" });
  assert.equal(await probeProperties("https://a/x", fetchImpl), "ok");
  assert.equal(await probeProperties("https://b/x", fetchImpl), "bad");
  assert.equal(await probeProperties("https://c/x", fetchImpl), "bad");
  assert.equal(await probeProperties("https://e/x", fetchImpl), "down");
  assert.equal(await probeProperties("https://d/x", fetchImpl, 40), "down");
});

test("firstLive keeps the order, asks mirrors only when the first is slow or fails", async () => {
  const asked = [];
  const probe = (answers) => (u) => { asked.push(u); return new Promise((r) => setTimeout(() => r(answers[u][0]), answers[u][1])); };
  // The first answers before the hedge: nobody else is asked.
  assert.equal(await firstLive(["p", "m1", "m2"], probe({ p: [true, 5], m1: [true, 1], m2: [true, 1] }), { hedgeMs: 40 }), "p");
  assert.deepEqual(asked, ["p"]);
  // The first fails fast: the rest are asked together; the earliest live one wins.
  asked.length = 0;
  assert.equal(await firstLive(["p", "m1", "m2"], probe({ p: [false, 2], m1: [true, 30], m2: [true, 1] }), { hedgeMs: 500, graceMs: 100 }), "m1");
  assert.deepEqual(asked, ["p", "m1", "m2"]);
  // A slow first one gets its (longer) grace once a mirror answers, then loses.
  assert.equal(await firstLive(["p", "m1"], probe({ p: [true, 400], m1: [true, 1] }), { hedgeMs: 10, primaryGraceMs: 40 }), "m1");
  // ...but wins when it answers within that grace.
  assert.equal(await firstLive(["p", "m1"], probe({ p: [true, 60], m1: [true, 1] }), { hedgeMs: 10, primaryGraceMs: 300 }), "p");
  assert.equal(await firstLive(["p", "m1"], probe({ p: [false, 1], m1: [false, 1] }), { hedgeMs: 10 }), null);
  assert.equal(await firstLive([], () => true), null);
});

test("while the CDS works, Aladin gets exactly what it always got and mirrors are not asked", async () => {
  const net = network({ [`${CDS}/`]: "ok", [`${IRSA}/`]: "ok" });
  const r = new SurveyResolver({ fetchImpl: net.fetchImpl, ...FAST });
  assert.deepEqual(
    [await r.resolve("P/Mellinger/color"), await r.resolve("CDS/P/DSS2/color")].map((x) => [x.url, x.source]),
    [["P/Mellinger/color", "primary"], ["CDS/P/DSS2/color", "primary"]],
  );
  // Another spelling of a settled survey keeps its own spelling.
  assert.equal(r.peek("P/DSS2/color").url, "P/DSS2/color");
  assert.equal((await r.resolve("IPAC/P/GLIMPSE360")).url, `${IRSA}/Spitzer/GLIMPSE360`);
  assert.ok(net.seen.every((u) => u.startsWith(CDS) || u.startsWith(`${IRSA}/Spitzer`)), net.seen.join("\n"));
});

test("with the CDS down, surveys come from mirrors, stand-ins are named, CO is offline", async () => {
  const net = network({ [`${CDS}/`]: "page", ...MIRRORS_UP });
  const r = new SurveyResolver({ fetchImpl: net.fetchImpl, ...FAST });
  const changed = [];
  r.subscribe((id, res) => changed.push([id, res.source]));
  const dss = await r.resolve("P/DSS2/color");
  assert.deepEqual([dss.source, dss.url, dss.host, dss.server], ["mirror", `${ESA}/DSSColor`, "cdn.skies.esac.esa.int", "CDS"]);
  const mel = await r.resolve("P/Mellinger/color");
  assert.deepEqual([mel.source, mel.url, mel.standIn, mel.standInShort], ["stand-in", `${ESA}/DSSColor`, "DSS2 colour", "DSS2"]);
  const akari = await r.resolve("P/AKARI/FIS/Color");
  assert.deepEqual([akari.source, akari.url], ["stand-in", `${ESA}/AKARI/color`]);
  assert.equal((await r.resolve("P/PLANCK/R2/HFI/color")).url, `${IRSA}/CDS/PLANCK/R2/HFI/color`);
  // GLIMPSE360 is IRSA's own: loaded from IRSA directly, no proxy.
  assert.deepEqual([(await r.resolve("P/GLIMPSE360")).source, (await r.resolve("P/GLIMPSE360")).url], ["primary", `${IRSA}/Spitzer/GLIMPSE360`]);
  const co = await r.resolve("P/CO");
  assert.deepEqual([co.source, co.url], ["offline", null]);
  // Every curated survey resolves to something Aladin can load, except CO.
  for (const s of SKY_SURVEYS) {
    const res = await r.resolve(s.id);
    if (normSurveyId(s.id) === "p/co") continue;
    assert.ok(res.url && res.source !== "offline", `${s.id}: ${res.source}`);
    assert.ok(!/unistra|u-strasbg/.test(res.url), `${s.id} still points at the CDS: ${res.url}`);
  }
  assert.ok(changed.some(([id, s]) => id === "P/Mellinger/color" && s === "stand-in"));
  // Each survey is settled once per page.
  const n = net.seen.length;
  await r.resolve("P/DSS2/color");
  assert.equal(net.seen.length, n);
});

test("a CDS that hangs is waited for once, then skipped", async () => {
  const net = network({ [`${CDS}/`]: "hang", ...MIRRORS_UP });
  const r = new SurveyResolver({ fetchImpl: net.fetchImpl, ...FAST });
  let t = Date.now();
  assert.equal((await r.resolve("P/2MASS/color")).url, `${ESA}/2MASSColor`);
  assert.ok(Date.now() - t < 400);
  // The timed-out host is now set aside: the next survey does not ask it.
  await new Promise((res) => setTimeout(res, FAST.timeoutMs + 30));
  const before = net.seen.filter((u) => u.startsWith(CDS)).length;
  t = Date.now();
  assert.equal((await r.resolve("P/IRIS/color")).url, `${ESA}/IRISColor`);
  assert.equal(net.seen.filter((u) => u.startsWith(CDS)).length, before);
  assert.ok(Date.now() - t < 100);
});

test("other CDS surveys find their mirrors in the registry; unknown URLs pass through; no registry, no ID", async () => {
  const registry = () => [{
    ID: "CDS/P/Other/survey",
    hips_service_url: `${CDS}/Other`, hips_service_url_1: "https://alaskybis.cds.unistra.fr/Other", hips_service_url_2: `${IRSA}/CDS/Other`,
  }];
  const net = network({ [`${CDS}/`]: "page", "https://alaskybis.cds.unistra.fr/": "hang", [`${IRSA}/`]: "ok" }, { registry });
  const r = new SurveyResolver({ fetchImpl: net.fetchImpl, ...FAST });
  const other = await r.resolve("P/Other/survey");
  assert.deepEqual([other.source, other.url], ["mirror", `${IRSA}/CDS/Other`]);
  const typed = await r.resolve("https://example.org/hips/thing");
  assert.deepEqual([typed.source, typed.url], ["unknown", "https://example.org/hips/thing"]);
  // The registry knows nothing of it: the ID goes to Aladin unchanged, as before.
  const r2 = new SurveyResolver({ fetchImpl: network({}, { registry: () => [] }).fetchImpl, ...FAST });
  assert.deepEqual([(await r2.resolve("P/Other/survey")).source, (await r2.resolve("P/Other/survey")).url], ["unknown", "P/Other/survey"]);
  // The registry does not answer (asked twice): Aladin, which looks IDs up
  // there too, could not load it either, so it is offline, not handed over.
  const quiet = network({});
  const r3 = new SurveyResolver({ fetchImpl: quiet.fetchImpl, ...FAST });
  assert.deepEqual([(await r3.resolve("erosita/dr1/rate/rgb")).source, (await r3.resolve("erosita/dr1/rate/rgb")).url], ["offline", null]);
  assert.equal(quiet.seen.filter((u) => u.includes("MocServer")).length, 2);
});

test("a server that only timed out is asked again, patiently, before a survey is called offline", async () => {
  // IRSA answers, but after the first deadline (a slow server, or a page
  // too busy decoding its figure to read the answer in time).
  const net = network({ [`${CDS}/`]: "page", [`${IRSA}/`]: "slow" }, { slowMs: FAST.timeoutMs * 2 });
  const r = new SurveyResolver({ fetchImpl: net.fetchImpl, ...FAST });
  const planck = await r.resolve("P/PLANCK/R2/HFI/color");
  assert.deepEqual([planck.source, planck.url], ["mirror", `${IRSA}/CDS/PLANCK/R2/HFI/color`]);
  // IRSA needed patience once: the next IRSA survey asks it patiently at once
  // (one request, no second timeout).
  const glimpse = await r.resolve("IPAC/P/GLIMPSE360");
  assert.deepEqual([glimpse.source, glimpse.url], ["primary", `${IRSA}/Spitzer/GLIMPSE360`]);
  assert.equal(net.seen.filter((u) => u.includes("GLIMPSE360")).length, 1);
  // A server that misses the patient deadline too is offline, and the next
  // survey on it does not wait again.
  const dead = new SurveyResolver({ fetchImpl: network({ [`${CDS}/`]: "page", [`${IRSA}/`]: "hang" }).fetchImpl, ...FAST });
  assert.equal((await dead.resolve("P/PLANCK/R2/HFI/color")).source, "offline");
  const t2 = Date.now();
  assert.equal((await dead.resolve("IPAC/P/GLIMPSE360")).source, "offline");
  assert.ok(Date.now() - t2 < 60);
});

test("the npm Aladin, which cannot look IDs up, is handed each server's URL", async () => {
  const registry = () => [{
    ID: "erosita/dr1/rate/rgb",
    hips_service_url: "https://erosita.mpe.mpg.de/erodat/static/hips/eRASS1_RGB_Rate_c010/",
    hips_service_url_1: `${CDS}/erosita/erosita_P_dr1_rate_rgb`,
  }];
  const net = network({ [`${CDS}/`]: "ok", "https://erosita.mpe.mpg.de/": "ok", [`${IRSA}/`]: "ok" }, { registry });
  const r = new SurveyResolver({ fetchImpl: net.fetchImpl, ...FAST });
  // The CDS's own Aladin: IDs, as always.
  assert.equal((await r.resolve("P/DSS2/color")).url, "P/DSS2/color");
  assert.equal((await r.resolve("erosita/dr1/rate/rgb")).url, "erosita/dr1/rate/rgb");
  // The npm copy: the same answers, by URL (settled results too).
  r.urlsOnly = true;
  assert.equal(r.peek("P/DSS2/color").url, `${CDS}/DSS/DSSColor`);
  assert.equal(r.peek("erosita/dr1/rate/rgb").url, "https://erosita.mpe.mpg.de/erodat/static/hips/eRASS1_RGB_Rate_c010/");
  assert.equal((await r.resolve("IPAC/P/GLIMPSE360")).url, `${IRSA}/Spitzer/GLIMPSE360`);
  assert.equal((await r.resolve("P/Mellinger/color")).url, `${CDS}/MellingerRGB`);
});

test("a source Aladin cannot load is set aside for the next copy", async () => {
  const net = network({ [`${CDS}/`]: "ok", ...MIRRORS_UP });
  const r = new SurveyResolver({ fetchImpl: net.fetchImpl, ...FAST });
  assert.equal((await r.resolve("P/DSS2/color")).source, "primary");
  // The CDS answers but the npm Aladin cannot look the ID up (its registry is down).
  assert.equal(r.reportFailure("P/DSS2/color"), true);
  assert.equal(r.peek("P/DSS2/color"), null);
  assert.equal((await r.resolve("P/DSS2/color")).url, `${ESA}/DSSColor`);
  assert.equal(r.reportFailure("P/DSS2/color"), true);
  assert.equal((await r.resolve("P/DSS2/color")).url, `${IRSA}/CDS/DSS2/color`);
  // A stand-in's own survey is looked at again too.
  assert.equal((await r.resolve("P/Mellinger/color")).source, "primary");
  const offline = new SurveyResolver({ fetchImpl: network({ [`${CDS}/`]: "page" }).fetchImpl, ...FAST });
  assert.equal((await offline.resolve("P/CO")).source, "offline");
  assert.equal(offline.reportFailure("P/CO"), false);
});

test("Aladin Lite falls back to the pinned npm module when the CDS script fails", async () => {
  assert.equal(ALADIN_NPM_VERSION, "3.8.2");
  const A = { aladin() {}, init: Promise.resolve() };
  const calls = [];
  let global = null;
  const got = await loadAladinFrom({
    loadScript: async (src) => { calls.push(["script", src]); return null; },
    importModule: async (src, integrity) => { calls.push(["module", src, integrity]); return A; },
    setGlobal: (x) => { global = x; },
  });
  assert.equal(got.A, A);
  assert.equal(global, A);
  assert.match(got.from, /^https:\/\/cdn\.jsdelivr\.net\/npm\/aladin-lite@3\.8\.2\/dist\/aladin\.js$/);
  assert.deepEqual(calls.map((c) => c[0]), ["script", "script", "module"]);
  assert.match(calls[0][1], /aladin\.cds\.unistra\.fr/);
  assert.match(calls[2][2], /^sha384-[A-Za-z0-9+/]{64}$/);
  // The CDS copy loads: the npm one is never fetched.
  calls.length = 0;
  const cds = await loadAladinFrom({ loadScript: async (src) => { calls.push(src); return A; }, importModule: async () => assert.fail("imported") });
  assert.match(cds.from, /aladin\.cds\.unistra\.fr/);
  assert.equal(calls.length, 1);
  // jsDelivr fails too: unpkg; nothing loads: a clear error.
  const unpkg = await loadAladinFrom({ loadScript: async () => null, importModule: async (src) => (src.includes("unpkg") ? A : null), setGlobal() {} });
  assert.match(unpkg.from, /unpkg\.com\/aladin-lite@3\.8\.2/);
  await assert.rejects(loadAladinFrom({ loadScript: async () => { throw new Error("x"); }, importModule: async () => null, setGlobal() {} }), /could not be loaded/);
  // A CDS script that stalls gives way to npm without trying the CDS's twin host.
  const tried = [];
  const stalled = await loadAladinFrom({
    stallMs: 20,
    loadScript: (src, stallMs) => { tried.push(src); return new Promise((r) => setTimeout(() => r(null), stallMs + 5)); },
    importModule: async () => A,
    setGlobal() {},
  });
  assert.equal(tried.length, 1);
  assert.match(stalled.from, /jsdelivr/);
});

test("thumbnails do not depend on hips2fits", () => {
  hips2fitsAvailable(true);
  const shipped = { p_dss2_color: "data:image/jpeg;base64,x" };
  assert.equal(thumbnailUrl("P/DSS2/color", shipped), "data:image/jpeg;base64,x");
  const url = thumbnailUrl("CDS/P/unknown/survey", shipped);
  assert.match(url, /hips2fits\?/);
  // hips2fits fails once: that image and every later one use the outline.
  const img = { src: url, getAttribute: () => url };
  onThumbError(img);
  assert.equal(img.src, SKY_THUMB_PLACEHOLDER);
  assert.equal(thumbnailUrl("CDS/P/another/survey", shipped), SKY_THUMB_PLACEHOLDER);
  assert.equal(thumbnailUrl("P/DSS2/color", shipped), "data:image/jpeg;base64,x");
  assert.match(SKY_THUMB_PLACEHOLDER, /^data:image\/svg\+xml,/);
  // The outline itself failing does not loop.
  const ph = { src: SKY_THUMB_PLACEHOLDER, getAttribute: () => SKY_THUMB_PLACEHOLDER };
  onThumbError(ph);
  assert.equal(ph.src, SKY_THUMB_PLACEHOLDER);
  hips2fitsAvailable(true);
});

/** A stand-in for Aladin Lite: records layers and opacities. */
function fakeAladin() {
  const layers = new Map();
  const made = [];
  const layer = (url) => ({ url, opacity: 1, query: Promise.resolve(), setOpacity(x) { this.opacity = x; }, setColormap() {}, setCuts() {} });
  const base = layer("base");
  const A = { imageHiPS: (url, opts) => { made.push([url, opts.name]); return layer(url); } };
  const aladin = {
    getBaseImageLayer: () => base,
    getOverlayImageLayer: (name) => layers.get(name) || null,
    setOverlayImageLayer: (hips, name) => { layers.set(name, hips); },
    removeImageLayer: (name) => { layers.delete(name); },
  };
  return { A, aladin, base, layers, made };
}

test("the Sky stack waits for a survey's source, then shows it from the mirror", async () => {
  const { AladinSky } = await import("../../oviz/viewer/web/src/sky/aladin.js");
  const net = network({ [`${CDS}/`]: "page", ...MIRRORS_UP });
  const resolver = new SurveyResolver({ fetchImpl: net.fetchImpl, ...FAST });
  const sky = new AladinSky(null, resolver);
  const fake = fakeAladin();
  Object.assign(sky, { aladin: fake.aladin, A: fake.A, base: `${ESA}/DSSColor`, ready: true });
  const status = [];
  sky.onLayerStatus = (key, s, err) => status.push([key, s, !!err?.offline]);
  let applies = 0;
  sky.onNeedApply = () => { applies++; sky.applyStack(stack); };
  let stack = [
    { key: "P/Planck", survey: "P/PLANCK/R2/HFI/color", opacity: 0.4, visible: true },
    { key: "P/Mellinger/color", survey: "P/Mellinger/color", opacity: 1, visible: true },
  ];
  // Nothing is known yet: the sky in view stays as it is.
  fake.base.opacity = 0.77;
  sky.applyStack(stack);
  assert.equal(fake.base.opacity, 0.77);
  assert.equal(fake.made.length, 0);
  await resolver.prefetch(["P/PLANCK/R2/HFI/color", "P/Mellinger/color"]);
  await new Promise((r) => setTimeout(r, 0));
  assert.ok(applies >= 1);
  // Mellinger (as DSS2, from ESA) is the base layer Aladin opened with; Planck blends over it from IRSA.
  assert.equal(fake.base.opacity, 1);
  assert.deepEqual(fake.made, [[`${IRSA}/CDS/PLANCK/R2/HFI/color`, "P/PLANCK/R2/HFI/color"]]);
  assert.equal(fake.layers.get("ov-P/Planck").opacity, 0.4);
  // CO alone: no server answers, so it is marked offline (once) and the sky goes dark.
  stack = [{ key: "P/CO", survey: "P/CO", opacity: 1, visible: true }, ...stack.map((l) => ({ ...l, visible: false }))];
  sky.applyStack(stack);
  await resolver.resolve("P/CO");
  await new Promise((r) => setTimeout(r, 0));
  assert.equal(fake.base.opacity, 0);
  assert.equal(fake.layers.get("ov-P/Planck").opacity, 0);
  assert.deepEqual(status, [["P/CO", "error", true]]);
  assert.ok(sky.failed.get("P/CO").offline);
});

test("while the CDS works the Sky stack hands Aladin the survey IDs, as before", async () => {
  const { AladinSky } = await import("../../oviz/viewer/web/src/sky/aladin.js");
  const resolver = new SurveyResolver({ fetchImpl: network({ [`${CDS}/`]: "ok" }).fetchImpl, ...FAST });
  const sky = new AladinSky(null, resolver);
  const fake = fakeAladin();
  Object.assign(sky, { aladin: fake.aladin, A: fake.A, base: "P/DSS2/color", ready: true });
  const stack = [
    { key: "P/Finkbeiner", survey: "P/Finkbeiner", opacity: 0.5, visible: true },
    { key: "P/DSS2/color", survey: "P/DSS2/color", opacity: 1, visible: true },
  ];
  sky.onNeedApply = () => sky.applyStack(stack);
  await resolver.prefetch(["P/Finkbeiner", "P/DSS2/color"]);
  sky.applyStack(stack);
  assert.equal(fake.base.opacity, 1);
  assert.deepEqual(fake.made, [["P/Finkbeiner", "P/Finkbeiner"]]);
});
