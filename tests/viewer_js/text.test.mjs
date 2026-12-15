// Text over the figure: the document, the layout on the 1920 × 1080
// reference page (anchored to the nearest corner or edge), snapping, and
// how text moves between saved views.
import test from "node:test";
import assert from "node:assert/strict";

import {
  normalizeText, newTextItem, applyPreset, textScale, screenBox, pinnedBox, anchorFromRect, rectToAnchor, snapRect,
  alignBoxes, distributeBoxes, carryText, propagateKept,
  textTransitionPlan, lerpTextItem, swapOpacity, fadeIn, fadeOut, textPlain, TEXT_PRESETS, TEXT_MIN_FONT_SCALE, TEXT_FADE_MAX,
} from "../../oviz/viewer/web/src/ui/text-model.js";

const full = { x: 0, y: 0, w: 1920, h: 1080 };
const laptop = { x: 0, y: 0, w: 1440, h: 900 };

/** The rect a screen box takes, given its rendered height. */
function rectOf(b, height) {
  return { left: b.left + (b.tx / 100) * b.width, top: b.top + (b.ty / 100) * height, width: b.width, height };
}

test("normalising fills defaults, keeps ids unique and drops broken items", () => {
  const d = normalizeText({ items: [
    { id: "a", html: "Hi" },
    { id: "a", html: "Again", style: { preset: "title" } },
    null,
    { id: "p", html: "Here", pin: "3d", at: { pos: [1, 2, 3] } },
    { id: "q", html: "No place", pin: "3d" },
  ] });
  assert.equal(d.version, 1);
  assert.equal(d.items.length, 4);
  assert.notEqual(d.items[0].id, d.items[1].id);
  const [body, title, pinned, unpinned] = d.items;
  assert.equal(body.pin, "screen");
  assert.equal(body.style.preset, "body");
  assert.equal(body.style.size, TEXT_PRESETS.body.size);
  assert.equal(title.style.weight, 700);
  assert.equal(title.anchor, "tl", "a preset's own place");
  assert.equal(pinned.pin, "3d");
  assert.equal(pinned.anchor, undefined);
  assert.equal(typeof pinned.dx, "number");
  assert.equal(unpinned.pin, "screen", "3D needs a place");
});

test("presets restyle; a colour that was the preset's follows it", () => {
  const cap = newTextItem("caption");
  assert.equal(cap.anchor, "bc");
  assert.equal(cap.style.align, "center", "captions centre");
  assert.equal(newTextItem("title").style.align, "left");
  const title = applyPreset(cap, "title");
  assert.equal(title.style.size, TEXT_PRESETS.title.size);
  assert.equal(title.style.color, "#f5f7fa");
  const red = applyPreset({ ...cap, style: { ...cap.style, color: "#ff0000" } }, "title");
  assert.equal(red.style.color, "#ff0000", "a chosen colour stays");
});

test("the page scales to the view; type never shrinks below the floor", () => {
  assert.deepEqual(textScale(full), { s: 1, f: 1 });
  assert.equal(textScale(laptop).s, 0.75);
  const phone = textScale({ x: 0, y: 0, w: 390, h: 844 });
  assert.ok(phone.s < 0.25);
  assert.equal(phone.f, TEXT_MIN_FONT_SCALE);
});

test("screen boxes are measured from their anchor and keep their margins in any shape", () => {
  const tl = screenBox({ anchor: "tl", x: 96, y: 72, w: 1200 }, laptop);
  assert.equal(tl.left, 72);
  assert.equal(tl.top, 54);
  assert.equal(tl.width, 900);
  assert.equal(tl.tx, 0);
  const br = screenBox({ anchor: "br", x: 40, y: 20, w: 400 }, full);
  assert.equal(br.left, 1880);
  assert.equal(br.top, 1060);
  assert.deepEqual([br.tx, br.ty], [-100, -100]);
  const mc = screenBox({ anchor: "mc", x: 10, y: -10, w: 600 }, full);
  assert.deepEqual([mc.left, mc.top, mc.tx, mc.ty], [970, 530, -50, -50]);
  // A wide window keeps a bottom-right caption at the same distance from its corner.
  const wide = screenBox({ anchor: "br", x: 40, y: 20, w: 400 }, { x: 0, y: 0, w: 2560, h: 1080 });
  assert.equal(2560 - wide.left, 40);
  // Padding: the layout fills the part of the window the figure leaves uncovered.
  const padded = screenBox({ anchor: "tl", x: 0, y: 0, w: 400 }, { x: 300, y: 50, w: 1620, h: 1030 });
  assert.equal(padded.left, 300);
  assert.equal(padded.top, 50);
});

test("bottom boxes keep clear of the bar there; narrow views keep boxes inside", () => {
  const cap = { anchor: "bc", x: 0, y: 150, w: 1100 };
  assert.equal(screenBox(cap, full, { clear: 120 }).top, screenBox(cap, full).top, "already clear: stays put");
  assert.equal(screenBox(cap, full, { clear: 200 }).top, 1080 - 200, "else it rises above the bar");
  const low = { anchor: "bc", x: 0, y: 10, w: 600 };
  assert.equal(screenBox(low, full, { clear: 96 }).top, 1080 - 96);
  const top = { anchor: "tc", x: 0, y: 150, w: 1100 };
  assert.equal(screenBox(top, full, { clear: 500 }).top, screenBox(top, full).top);
  const phone = { x: 0, y: 0, w: 390, h: 844 };
  const b = screenBox({ anchor: "tl", x: 1500, y: 0, w: 1200 }, phone);
  assert.ok(b.width <= phone.w - 24);
  assert.ok(b.left >= 0 && b.left + b.width <= phone.w + 1e-9, "pushed back inside");
  // A box flush with an edge stays there.
  assert.equal(screenBox({ anchor: "tl", x: 0, y: 0, w: 400 }, full).left, 0);
});

test("dropping a box picks the nearest anchor and reproduces its place", () => {
  for (const [rect, anchor] of [
    [{ left: 100, top: 80, width: 600, height: 90 }, "tl"],
    [{ left: 700, top: 480, width: 500, height: 120 }, "mc"],
    [{ left: 1300, top: 900, width: 500, height: 100 }, "br"],
    [{ left: 660, top: 960, width: 600, height: 60 }, "bc"],
  ]) {
    const a = anchorFromRect(rect, full);
    assert.equal(a.anchor, anchor);
    const b = screenBox({ ...a, w: rect.width }, full);
    const back = rectOf(b, rect.height);
    for (const k of ["left", "top", "width"]) assert.ok(Math.abs(back[k] - rect[k]) < 0.02, `${anchor} ${k}`);
  }
  // On a smaller view the offsets are in reference pixels.
  const a = anchorFromRect({ left: 72, top: 54, width: 600, height: 60 }, laptop);
  assert.deepEqual(a, { anchor: "tl", x: 96, y: 72 });
  // A fixed anchor (resizing keeps the edge a box is measured from).
  const r = rectToAnchor({ left: 1300, top: 900, width: 500, height: 100 }, full, "tl");
  assert.deepEqual(r, { anchor: "tl", x: 1300, y: 900 });
});

test("dragging snaps to the centre lines and the margins", () => {
  const near = snapRect({ left: 657, top: 300, width: 600, height: 80 }, full);
  assert.equal(near.rect.left, 660);
  assert.deepEqual(near.guides, [{ axis: "x", at: 960 }]);
  const margin = snapRect({ left: 99, top: 101, width: 300, height: 80 }, full);
  assert.equal(margin.rect.left, 96);
  assert.equal(margin.rect.top, 96);
  const free = snapRect({ left: 300, top: 300, width: 300, height: 80 }, full);
  assert.deepEqual(free.guides, []);
});

test("3D boxes hang off their point and hide behind the camera", () => {
  const it = { pin: "3d", dx: 14, dy: -10, w: 400 };
  const b = pinnedBox(it, [500, 300, 10], full);
  assert.deepEqual([b.left, b.top, b.ty], [514, 290, -100]);
  assert.equal(pinnedBox(it, null, full), null);
});

test("between views: same ids glide, a change of pin or id fades", () => {
  const a = normalizeText({ items: [
    { id: "t", html: "Title", anchor: "tl", x: 96, y: 72 },
    { id: "gone", html: "Bye" },
    { id: "p", html: "Here", pin: "3d", at: { pos: [0, 0, 0] } },
  ] });
  const b = normalizeText({ items: [
    { id: "t", html: "Title", anchor: "tl", x: 300, y: 72, w: 600 },
    { id: "p", html: "Here" },
    { id: "new", html: "Hello" },
  ] });
  const plan = textTransitionPlan(a, b);
  assert.deepEqual(plan.keep.map(([x]) => x.id), ["t"]);
  assert.deepEqual(plan.enter.map((x) => x.id), ["p", "new"]);
  assert.deepEqual(plan.leave.map((x) => x.id).sort(), ["gone", "p"]);
  const mid = lerpTextItem(plan.keep[0][0], plan.keep[0][1], 0.5);
  assert.equal(mid.x, 198);
  assert.equal(mid.w, (a.items[0].w + 600) / 2);
  assert.equal(swapOpacity(0), 1);
  assert.equal(swapOpacity(0.5), 0);
  assert.equal(swapOpacity(1), 1);
  assert.equal(fadeOut(0), 1);
  assert.equal(fadeOut(0.5), 0);
  assert.equal(fadeIn(0.3), 0);
  assert.equal(fadeIn(1), 1);
});

test("plain words of a box", () => {
  assert.equal(textPlain("<b>Clusters</b><br>40&nbsp;Myr &amp; more"), "Clusters 40 Myr & more");
  assert.equal(textPlain("<div><br></div>"), "");
});

test("a view's fade and kept boxes survive normalising; nothing else is added", () => {
  const d = normalizeText({ fade: 2, items: [{ id: "a", html: "Kept", keep: 1 }, { id: "b", html: "Not", keep: false }] });
  assert.equal(d.fade, TEXT_FADE_MAX);
  assert.equal(d.items[0].keep, true);
  assert.equal("keep" in d.items[1], false);
  assert.equal("fade" in normalizeText({ fade: 0, items: [] }), false);
  assert.equal(normalizeText({ fade: 0.35 }).fade, 0.35);
});

test("dragging snaps to other boxes' edges and centres, the nearest line winning", () => {
  const other = { left: 300, top: 600, width: 500, height: 120 };
  // Left edges 4 px apart: the box lines up with the other box.
  const left = snapRect({ left: 304, top: 200, width: 300, height: 80 }, full, { others: [other] });
  assert.equal(left.rect.left, 300);
  assert.deepEqual(left.guides, [{ axis: "x", at: 300 }]);
  // Centres: 553 against the other's 550.
  const mid = snapRect({ left: 403, top: 200, width: 300, height: 80 }, full, { others: [other] });
  assert.equal(mid.rect.left, 400);
  // Tops 2 px apart beat nothing; the view's centre line still wins a tie.
  const top = snapRect({ left: 1200, top: 602, width: 300, height: 80 }, full, { others: [other] });
  assert.equal(top.rect.top, 600);
  const tie = snapRect({ left: 807, top: 200, width: 300, height: 80 }, full, { others: [{ left: 810, top: 900, width: 300, height: 50 }] });
  assert.equal(tie.rect.left, 810);
  assert.deepEqual(tie.guides, [{ axis: "x", at: 960 }]);
});

test("aligning one box puts it on the view's margin or centre line, from that side", () => {
  const item = normalizeText({ items: [{ id: "a", html: "Hi", anchor: "mc", x: 40, y: 30 }] }).items[0];
  const rect = { left: 700, top: 480, width: 600, height: 60 };
  assert.deepEqual(alignBoxes([{ item, rect }], "l", full)[0], { anchor: "ml", x: 96, y: 30 });
  assert.deepEqual(alignBoxes([{ item, rect }], "c", full)[0], { anchor: "mc", x: 0, y: 30 });
  assert.deepEqual(alignBoxes([{ item, rect }], "r", laptop)[0], { anchor: "mr", x: 96, y: 30 });
  assert.deepEqual(alignBoxes([{ item, rect }], "t", full)[0], { anchor: "tc", x: 40, y: 96 });
  assert.deepEqual(alignBoxes([{ item, rect }], "b", full)[0], { anchor: "bc", x: 40, y: 96 });
  assert.deepEqual(alignBoxes([{ item, rect }], "m", full)[0], { anchor: "mc", x: 40, y: 0 });
});

test("aligning several boxes lines them up with each other, and they stay lined up in any window", () => {
  const items = normalizeText({ items: [
    { id: "a", html: "Title", anchor: "tl", x: 96, y: 72, w: 1200 },
    { id: "b", html: "Words", anchor: "mc", x: -100, y: 40, w: 700 },
  ] }).items;
  const boxes = [
    { item: items[0], rect: { left: 96, top: 72, width: 1200, height: 80 } },
    { item: items[1], rect: { left: 510, top: 520, width: 700, height: 100 } },
  ];
  const lefts = alignBoxes(boxes, "l", full);
  assert.deepEqual(lefts, [{ anchor: "tl", x: 96, y: 72 }, { anchor: "ml", x: 96, y: 40 }]);
  const rights = alignBoxes(boxes, "r", full);
  assert.deepEqual(rights.map((p) => [p.anchor, p.x]), [["tr", 1920 - 1296], ["mr", 1920 - 1296]]);
  // Placed again on another window, both left edges are at the same place.
  const placed = lefts.map((p, i) => screenBox({ ...items[i], ...p }, laptop));
  assert.equal(placed[0].left, placed[1].left);
  const middles = alignBoxes(boxes, "c", full);
  assert.deepEqual(middles.map((p) => [p.anchor, p.x]), [["tc", -264], ["mc", -264]]);
});

test("spacing boxes evenly keeps the outermost two and equal gaps between", () => {
  const items = normalizeText({ items: [0, 1, 2, 3].map((i) => ({ id: `b${i}`, html: "x", anchor: "tl", x: 100, y: 0 })) }).items;
  const tops = [100, 260, 300, 700];
  const boxes = items.map((item, i) => ({ item: { ...item, y: tops[i] }, rect: { left: 100, top: tops[i], width: 400, height: 100 } }));
  const out = distributeBoxes(boxes, "y", full);
  // 100…800 holds 400 px of boxes: three gaps of 100.
  assert.deepEqual(out.map((p) => p.y), [100, 300, 500, 700]);
  assert.ok(out.every((p) => p.anchor === "tl" && p.x === 100));
  assert.deepEqual(distributeBoxes(boxes.slice(0, 2), "y", full).map((p) => p.y), [100, 260]);
});

test("a new view starts with the figure's words and the boxes kept, ids and all", () => {
  const from = normalizeText({ fade: 0.5, items: [
    { id: "title", html: "Clusters 5 Myr ago", keep: true },
    { id: "bullet", html: "Born in Sco-Cen" },
  ] });
  const doc = carryText({ items: [{ id: "credit", html: "Swiggum+" }] }, from);
  assert.deepEqual(doc.items.map((it) => it.id), ["credit", "title"]);
  assert.equal(doc.items[1].keep, true);
  assert.equal("fade" in doc, false, "a new view starts without the fade");
  assert.deepEqual(carryText(null, normalizeText({ items: [{ id: "x", html: "Gone" }] })).items, []);
});

test("a change to a kept box carries on to the views after it that still show it as it was", () => {
  const title = { id: "title", html: "Clusters", keep: true, anchor: "tl", x: 96, y: 72 };
  const before = normalizeText({ items: [title, { id: "b", html: "One" }] });
  const after = normalizeText({ items: [{ ...title, html: "Star clusters" }, { id: "b", html: "Two" }] });
  const same = { items: [{ ...title }] };
  const moved = { items: [{ ...title, x: 400 }] };
  const out = propagateKept(before, after, [same, { items: [{ ...title }, { id: "c", html: "Three" }] }, moved, { items: [{ ...title }] }]);
  assert.equal(out[0].items[0].html, "Star clusters");
  assert.equal(out[1].items[0].html, "Star clusters");
  assert.equal(out[1].items[1].html, "Three", "the rest of a view is left alone");
  assert.equal(out[2], null, "a view that shows it otherwise stops the change");
  assert.equal(out[3], null);
  assert.equal(same.items[0].html, "Clusters", "the documents passed in are not changed");
  // Boxes that are not kept, and removing a kept box, stay on their view.
  const plain = propagateKept(normalizeText({ items: [{ id: "p", html: "a" }] }), normalizeText({ items: [{ id: "p", html: "b" }] }), [{ items: [{ id: "p", html: "a" }] }]);
  assert.deepEqual(plain, [null]);
  assert.deepEqual(propagateKept(before, normalizeText({ items: [] }), [same]), [null]);
  // Fields in another order are the same box.
  const reordered = { items: [{ y: 72, x: 96, anchor: "tl", keep: true, html: "Clusters", id: "title" }] };
  assert.equal(propagateKept(before, after, [reordered])[0].items[0].html, "Star clusters");
});
