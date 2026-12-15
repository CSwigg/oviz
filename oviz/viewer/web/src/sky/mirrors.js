// Where a Sky survey's tiles come from. Nearly every survey Oviz offers is
// published by the CDS in Strasbourg, and most are mirrored elsewhere (ESA's
// ESASky, IRSA at Caltech, ...). When a survey's own server does not answer,
// as after the CDS's outage of 9 November 2026, Sky view takes the same
// survey from a mirror. The few surveys that only the CDS hosts show the
// nearest survey that has a copy, and the picker names it.
//
// While a survey's own server answers, Aladin is handed exactly what Oviz
// always handed it (the survey ID, or IRSA's URL for GLIMPSE360), so nothing
// changes while the CDS works. Each survey is checked once per page, by
// asking its servers for the survey's `properties` file.

import { normSurveyId } from "./catalog.js";

const CDS = "https://alasky.cds.unistra.fr";
const ESA = "https://cdn.skies.esac.esa.int";
const IRSA = "https://irsa.ipac.caltech.edu/data/hips";
const DSS2 = { id: "P/DSS2/color", label: "DSS2 colour", short: "DSS2" };

/**
 * The curated surveys' servers, keyed by normSurveyId. `primary` is the
 * survey's own server, `mirrors` copies of it in order of preference (each
 * answered `<base>/properties` with CORS headers when probed on 12 Nov 2026),
 * `standIn` the survey shown in its place when none answers, `direct` what
 * Aladin is given when the primary answers (default: the survey ID).
 */
export const SURVEY_SOURCES = {
  "p/fermi/color": { primary: `${CDS}/Fermi/Color`, mirrors: [`${ESA}/FermiColor`] },
  "p/galexgr6/ais/color": {
    primary: `${CDS}/GALEX/GR6-03-2014/AIS-Color`,
    mirrors: [`${IRSA}/CDS/GALEX/GR6-03-2014/AIS-Color`, "https://hips.china-vo.org/m/CDS_P_GALEXGR6_AIS_color"],
  },
  "p/sdss9/color": { primary: `${CDS}/SDSS/DR9/color`, mirrors: [`${ESA}/SDSS9Color`, `${IRSA}/CDS/SDSS/DR9/color`] },
  "p/mellinger/color": { primary: `${CDS}/MellingerRGB`, mirrors: [], standIn: DSS2 },
  "p/panstarrs/dr1/color-z-zg-g": { primary: `${CDS}/Pan-STARRS/DR1/color-z-zg-g`, mirrors: [], standIn: DSS2 },
  "p/decals/dr5/color": { primary: `${CDS}/DECaLS/DR5/color`, mirrors: [], standIn: DSS2 },
  "p/dss2/color": {
    primary: `${CDS}/DSS/DSSColor`,
    mirrors: [
      `${ESA}/DSSColor`, `${IRSA}/CDS/DSS2/color`,
      "https://stpubdata.s3.us-east-1.amazonaws.com/mast/skybackgrounds/DSSColor", "https://casda.csiro.au/hips/DSS2/color",
    ],
  },
  "p/finkbeiner": { primary: `${CDS}/FinkbeinerHalpha`, mirrors: [`${ESA}/FinkbeinerHa`] },
  "p/2mass/color": { primary: `${CDS}/2MASS/Color`, mirrors: [`${ESA}/2MASSColor`, `${IRSA}/CDS/2MASS/Color`] },
  "ipac/p/glimpse360": { primary: `${IRSA}/Spitzer/GLIMPSE360`, direct: `${IRSA}/Spitzer/GLIMPSE360`, mirrors: [] },
  "p/allwise/color": {
    primary: `${CDS}/AllWISE/RGB-W4-W2-W1`,
    mirrors: [`${ESA}/AllWISEColor`, `${IRSA}/CDS/AllWISE/RGB-W4-W2-W1`, "https://hips.china-vo.org/m/CDS_P_allWISE_color"],
  },
  "p/iris/color": { primary: `${CDS}/IRISColor`, mirrors: [`${ESA}/IRISColor`, `${IRSA}/CDS/IRIS/color`] },
  // ESA's own AKARI FIS colour composite (N60, WideS, WideL): the same bands.
  "p/akari/fis/color": {
    primary: `${CDS}/AKARI-FIS/ColorLSN60`, mirrors: [],
    standIn: { url: `${ESA}/AKARI/color`, label: "ESA's AKARI colour", short: "ESA AKARI" },
  },
  "p/planck/r2/hfi/color": { primary: `${CDS}/PLANCK/R2/HFI_Color_353_545_857`, mirrors: [`${IRSA}/CDS/PLANCK/R2/HFI/color`] },
  "p/co": { primary: `${CDS}/CO`, mirrors: [] },
  "p/hi4pi/nhi": { primary: `${CDS}/HI4PI/P_HI4PI_NHI`, mirrors: [`${ESA}/HI4PI`, "https://casda.csiro.au/hips/HI4PI/P_HI4PI_NHI"] },
};
// Other spellings the figures use for the same surveys.
SURVEY_SOURCES["p/glimpse360"] = SURVEY_SOURCES["glimpse360"] = SURVEY_SOURCES["ipac/p/glimpse360"];

const CDS_HOSTS = /^(alasky|alaskybis)\.(cds\.)?(unistra|u-strasbg)\.fr$/i;
const SERVER_NAMES = [
  [/(^|\.)esac\.esa\.int$/i, "ESA"], [/^irsa\.ipac\.caltech\.edu$/i, "IRSA"], [/china-vo\.org$/i, "China-VO"],
  [/^stpubdata\./i, "MAST"], [/(^|\.)csiro\.au$/i, "CSIRO"], [/(unistra|u-strasbg)\.fr$/i, "CDS"],
];

function hostOf(url) {
  try { return new URL(url).host.toLowerCase(); } catch (_) { return ""; }
}

function isUrl(s) {
  return /^https?:\/\//i.test(String(s || ""));
}

/** "ESA", "IRSA", "CDS"…: who runs the server a survey URL (or host) points at. */
export function serverName(url) {
  const host = isUrl(url) ? hostOf(url) : String(url || "").toLowerCase();
  for (const [re, name] of SERVER_NAMES) if (re.test(host)) return name;
  return host;
}

/** Whether a URL is on the CDS's HiPS servers. */
export function isCdsUrl(url) {
  return CDS_HOSTS.test(hostOf(url));
}

// The curated servers by URL, so a figure that names a survey by its URL
// (on any CDS host, or a mirror) still finds the other copies.
const BY_URL = new Map();
const urlKey = (url) => {
  const s = String(url || "").trim().replace(/\/+$/, "");
  try {
    const u = new URL(s);
    const host = CDS_HOSTS.test(u.host) ? "cds" : u.host.toLowerCase();
    return `${host}${u.pathname.replace(/\/+$/, "")}`.toLowerCase();
  } catch (_) {
    return s.toLowerCase();
  }
};
for (const src of new Set(Object.values(SURVEY_SOURCES))) {
  for (const url of [src.primary, ...src.mirrors]) BY_URL.set(urlKey(url), src);
}

/**
 * Add (or replace) a survey's servers at run time: a survey the figure
 * brings, whose tiles sit beside the page (SPHEREx: see spherex.js).
 */
export function addSurveySource(id, src) {
  const entry = { mirrors: [], ...src };
  SURVEY_SOURCES[normSurveyId(id)] = entry;
  for (const url of [entry.primary, ...entry.mirrors]) if (url) BY_URL.set(urlKey(url), entry);
}

/**
 * The servers for a survey ID or URL from the curated table: {primary,
 * mirrors, standIn, direct}, or null for a survey it does not know. `direct`
 * is set only when Aladin needs something other than the ID as spelled.
 */
export function surveySources(id) {
  const s = String(id || "").trim();
  if (!s) return null;
  if (isUrl(s)) {
    const src = BY_URL.get(urlKey(s));
    return src ? { ...src, direct: s } : null;
  }
  const src = SURVEY_SOURCES[normSurveyId(s)];
  return src ? { ...src } : null;
}

/**
 * Probe one HiPS server: "ok" when `<base>/properties` is a real HiPS
 * properties file, "bad" for any other answer (the CDS's "page unavailable"
 * page, a 404), "down" when nothing answers in time.
 */
export async function probeProperties(base, fetchImpl, timeoutMs = 4000) {
  const ctrl = typeof AbortController === "function" ? new AbortController() : null;
  const timer = setTimeout(() => ctrl?.abort(), timeoutMs);
  try {
    const res = await fetchImpl(`${String(base).replace(/\/+$/, "")}/properties`, {
      mode: "cors", cache: "no-cache", credentials: "omit", signal: ctrl?.signal,
    });
    if (!res || !res.ok) return "bad";
    const text = await res.text();
    return /^\s*hips_(order|tile_format|frame)\s*=/m.test(text) ? "ok" : "bad";
  } catch (_) {
    return "down";
  } finally {
    clearTimeout(timer);
  }
}

/**
 * The first URL in `urls`, in order, whose `probe` answers true. The first
 * URL is asked alone; the rest join after `hedgeMs` or as soon as it fails.
 * Once any answers, earlier ones still out get `graceMs` (the first one,
 * normally the survey's own server, `primaryGraceMs`) to answer too.
 * Resolves null when none answers.
 */
export function firstLive(urls, probe, { hedgeMs = 700, graceMs = 300, primaryGraceMs = 2500 } = {}) {
  const n = urls.length;
  if (!n) return Promise.resolve(null);
  return new Promise((resolve) => {
    const IDLE = 0, OUT = 1, LIVE = 2, DEAD = 3;
    const state = new Array(n).fill(IDLE);
    let done = false, liveAt = 0, graceTimer = 0, hedgeTimer = 0;
    const finish = (i) => {
      if (done) return;
      done = true;
      clearTimeout(graceTimer);
      clearTimeout(hedgeTimer);
      resolve(i >= 0 ? urls[i] : null);
    };
    const startRest = () => {
      clearTimeout(hedgeTimer);
      for (let i = 1; i < n; i++) start(i);
    };
    const decide = () => {
      if (done) return;
      for (let i = 0; i < n; i++) {
        if (state[i] === LIVE) { finish(i); return; } // everything before it failed
        if (state[i] !== DEAD) break;
      }
      if (state.every((s) => s === DEAD)) { finish(-1); return; }
      if (state[0] === DEAD) startRest();
      if (!state.includes(LIVE)) return;
      clearTimeout(graceTimer);
      const wait = state[0] === OUT ? primaryGraceMs : graceMs;
      graceTimer = setTimeout(() => finish(state.indexOf(LIVE)), Math.max(0, liveAt + wait - Date.now()));
    };
    function start(i) {
      if (state[i] !== IDLE) return;
      state[i] = OUT;
      Promise.resolve()
        .then(() => probe(urls[i]))
        .then((ok) => !!ok, () => false)
        .then((ok) => {
          state[i] = ok ? LIVE : DEAD;
          if (ok && !liveAt) liveAt = Date.now();
          decide();
        });
    }
    start(0);
    if (n > 1) hedgeTimer = setTimeout(startRest, hedgeMs);
  });
}

const REGISTRY_URL = "https://alasky.cds.unistra.fr/MocServer/query";
// A server that did not answer at all is not asked again for this long.
const HOST_RETRY_MS = 120000;
// Before a survey is called offline, the servers that only timed out are
// asked once more with this long to answer: a page still busy decoding its
// figure (or a slow server) can miss the first deadline although the server
// is up. Seen with the ESO talk: IRSA, CASDA and MPE all "timed out" in the
// same millisecond, when the page's main thread came free.
const PATIENT_TIMEOUT_MS = 20000;

/**
 * Settles, once per page, where each survey's tiles come from. A result is
 * {id, url, source, server, standIn, host}:
 *   - source "primary": the survey's own server answered; url is what Oviz
 *     always gave Aladin (the ID as the figure spells it, or IRSA's URL);
 *   - "mirror": a copy of the same survey, url its base;
 *   - "stand-in": no copy answered, url is the nearest survey that has one
 *     (standIn names it: "DSS2 colour");
 *   - "offline": nothing answered (or, for an ID Oviz does not list, the
 *     registry Aladin would look it up in could not be reached), url null;
 *   - "unknown": a survey Oviz cannot check, handed to Aladin unchanged.
 * `server` names who runs the survey's own server ("CDS"), `host` the host
 * the tiles come from when that is a mirror or stand-in.
 */
export class SurveyResolver {
  constructor({ fetchImpl = null, timeoutMs = 4000, patientTimeoutMs = PATIENT_TIMEOUT_MS, hedgeMs = 700, graceMs = 300, primaryGraceMs = 2500, registryUrl = REGISTRY_URL } = {}) {
    this.fetchImpl = fetchImpl || ((...args) => globalThis.fetch(...args));
    this.timeoutMs = timeoutMs;
    this.patientTimeoutMs = patientTimeoutMs;
    this.timing = { hedgeMs, graceMs, primaryGraceMs };
    this.registryUrl = registryUrl;
    this.results = new Map(); // survey key → settled result (url for the primary left to `direct`)
    this.pending = new Map(); // survey key → Promise
    this.hostsDown = new Map(); // host → {at: Date.now(), patient} when it did not answer
    this.slowHosts = new Set(); // hosts that answered only when asked patiently: asked so from then on
    this.bad = new Set(); // URLs that answered but Aladin could not load
    this.listeners = new Set();
    // Set while the Aladin in use cannot look survey IDs up (the npm copy,
    // loaded because the CDS is down, asks the CDS's registry): a survey
    // whose own server answers is then handed to Aladin by that server's URL.
    this.urlsOnly = false;
  }

  /** Call `fn(id, result)` whenever a survey's source is settled. */
  subscribe(fn) {
    this.listeners.add(fn);
    return () => this.listeners.delete(fn);
  }

  key(id) {
    return normSurveyId(id);
  }

  /** The settled result for a survey, or null while it is unknown. */
  peek(id) {
    const r = this.results.get(this.key(id));
    return r ? this._forId(r, id) : null;
  }

  /** Where survey `id` comes from (a Promise of the result; never rejects). */
  resolve(id) {
    const key = this.key(id);
    const done = this.results.get(key);
    if (done) return Promise.resolve(this._forId(done, id));
    let p = this.pending.get(key);
    if (!p) {
      p = this._resolve(String(id || "").trim())
        .catch(() => ({ source: "unknown", direct: String(id || "") }))
        .then((r) => {
          this.pending.delete(key);
          this.results.set(key, r);
          for (const fn of this.listeners) {
            try { fn(id, this._forId(r, id)); } catch (err) { console.error(err); }
          }
          return r;
        });
      this.pending.set(key, p);
    }
    return p.then((r) => this._forId(r, id));
  }

  /** Settle several surveys ahead of need (the picker's tiles). */
  prefetch(ids) {
    return Promise.all([...new Set(ids)].filter(Boolean).map((id) => this.resolve(id)));
  }

  /**
   * Aladin could not load survey `id` from where it was sent although that
   * server answered: set the server aside and look again. Returns whether
   * another look may find a different source.
   */
  reportFailure(id) {
    const key = this.key(id);
    const r = this.results.get(key);
    if (!r || r.source === "offline" || r.source === "unknown") return false;
    const used = r.source === "primary" ? r.primary : r.url;
    if (!used || this.bad.has(used)) return false;
    this.bad.add(used);
    this.results.delete(key);
    if (r.standInId) this.results.delete(this.key(r.standInId));
    return true;
  }

  _forId(r, id) {
    const url = r.source === "primary" ? (this.urlsOnly && r.primary) || r.direct || String(id)
      : r.source === "unknown" ? String(id) : r.url;
    return {
      id: String(id), url: url ?? null, source: r.source, server: r.server || "",
      standIn: r.standIn || null, standInShort: r.standInShort || null, host: r.host || "",
    };
  }

  /**
   * Ask one server: "ok", "bad", "down" (no answer in time) or "skipped" (it
   * did not answer another survey's question a moment ago). A patient probe
   * waits `patientTimeoutMs` and skips only hosts that failed one too; a host
   * that has needed one is always asked patiently.
   */
  async _probe(base, { patient = false } = {}) {
    if (this.bad.has(base)) return "bad";
    const host = hostOf(base);
    patient = patient || this.slowHosts.has(host);
    const down = this.hostsDown.get(host);
    if (down && Date.now() - down.at < HOST_RETRY_MS && (!patient || down.patient)) return "skipped";
    const verdict = await probeProperties(base, this.fetchImpl, patient ? this.patientTimeoutMs : this.timeoutMs);
    if (verdict === "down") this.hostsDown.set(host, { at: Date.now(), patient });
    else if (down) this.hostsDown.delete(host);
    if (verdict !== "down" && patient && down) this.slowHosts.add(host);
    return verdict;
  }

  /** The first of `candidates` (in order) that answers, asking again patiently those that only timed out. */
  async _firstLive(candidates) {
    const slow = new Set();
    const ask = (patient) => async (u) => {
      const verdict = await this._probe(u, { patient });
      if (verdict === "down" || verdict === "skipped") slow.add(u);
      else slow.delete(u);
      return verdict === "ok";
    };
    const live = await firstLive(candidates, ask(false), this.timing);
    if (live || !slow.size) return live;
    return firstLive(candidates.filter((u) => slow.has(u)), ask(true), this.timing);
  }

  async _resolve(id) {
    let src = surveySources(id);
    if (!src && !isUrl(id)) {
      src = await this._fromRegistry(id);
      if (src === false) src = await this._fromRegistry(id, { patient: true });
      // The registry did not answer: Aladin, which looks IDs up there too,
      // could not load this survey either (it would only fail noisily).
      if (src === false) return { source: "offline", url: null, server: "CDS" };
    }
    if (!src && isUrl(id)) src = { primary: id, mirrors: [], direct: id, unlisted: true };
    if (!src || (!src.primary && !src.mirrors.length)) return { source: "unknown", direct: id };
    const candidates = [src.primary, ...src.mirrors].filter(Boolean);
    const server = serverName(src.primary || candidates[0]);
    const live = await this._firstLive(candidates);
    if (live && live === src.primary) return { source: "primary", primary: src.primary, direct: src.direct, server };
    if (live) return { source: "mirror", url: live, host: hostOf(live), server };
    if (src.standIn) {
      const via = src.standIn.id ? await this.resolve(src.standIn.id) : (await this._firstLive([src.standIn.url])) ? { url: src.standIn.url } : null;
      if (via?.url) {
        return {
          source: "stand-in", url: via.url, server, host: via.host || (isUrl(via.url) ? hostOf(via.url) : ""),
          standIn: src.standIn.label, standInShort: src.standIn.short || src.standIn.label, standInId: src.standIn.id || null,
        };
      }
    }
    // A URL Oviz knows nothing about may still load in Aladin (a server
    // that only answers tile requests, say): hand it over unchanged.
    if (src.unlisted) return { source: "unknown", direct: id };
    return { source: "offline", url: null, server };
  }

  /**
   * A survey's servers from the CDS registry (the MocServer): null when it
   * does not know the survey, false when it does not answer.
   */
  async _fromRegistry(id, { patient = false } = {}) {
    const q = new URLSearchParams({ ID: `*${id}`, get: "record", fmt: "json", fields: "ID,hips_service_url*" });
    const ctrl = typeof AbortController === "function" ? new AbortController() : null;
    const timer = setTimeout(() => ctrl?.abort(), patient ? this.patientTimeoutMs : this.timeoutMs);
    let records;
    try {
      const res = await this.fetchImpl(`${this.registryUrl}?${q}`, { mode: "cors", credentials: "omit", signal: ctrl?.signal });
      if (!res || !res.ok) return false;
      records = await res.json();
    } catch (_) {
      return false;
    } finally {
      clearTimeout(timer);
    }
    try {
      if (!Array.isArray(records) || !records.length) return null;
      const want = normSurveyId(id);
      const rec = records.find((r) => normSurveyId(r?.ID) === want) || records[0];
      const urls = Object.keys(rec)
        .filter((k) => /^hips_service_url(_\d+)?$/.test(k))
        .sort((a, b) => (Number(a.split("_").pop()) || 0) - (Number(b.split("_").pop()) || 0))
        .map((k) => (Array.isArray(rec[k]) ? rec[k][0] : rec[k]))
        .filter(isUrl);
      if (!urls.length) return null;
      return { primary: urls[0], mirrors: urls.slice(1), direct: id };
    } catch (_) {
      return null;
    }
  }
}

/** The page's resolver, shared by the Sky view and the sky lens. */
export const surveyResolver = new SurveyResolver();
