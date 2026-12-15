"""Slide decks and talks of saved views (oviz.slides), the Keynote reader
(oviz.keynote) and the viewer pieces they rely on: hidden image planes, the
co-rotating view, plot widgets and a view's stage."""

from __future__ import annotations

import io
import json
import re
from pathlib import Path

import numpy as np
import pytest

from oviz.slides import Deck, PlotWidgets, Story, encode_image, pinned_text, text_box, widget_at
from oviz.viewer import build
from oviz.viewer.bundle import Bundle, Blob
from oviz.viewer.figure import render_bundle_html

KEYNOTE = Path.home() / "Desktop/ii8_talk.key"


def _png(w=40, h=30, alpha=False):
    from PIL import Image

    img = Image.new("RGBA" if alpha else "RGB", (w, h), (10, 120, 200, 128) if alpha else (10, 120, 200))
    out = io.BytesIO()
    img.save(out, format="PNG")
    return out.getvalue()


def _manifest(html: str) -> dict:
    return json.loads(re.search(r'id="oviz-manifest">(.*?)</script>', html, re.S).group(1))


def test_deck_json_has_the_slides_format_and_elements():
    deck = Deck(title="Talk", theme={"font": "mono"}, transition=2.0)
    deck.data["sfr"] = {"t": [0, -1], "median": [1, 2]}
    s = deck.slide(title="One", scene={"time": -20, "only": ["Clusters"]}, padding={"left": 600}, transition=0.5)
    s.text("Hello <b>world</b>", 10, 20, 300, 80, size=40, weight=700, panel=True, build=1)
    s.shape("arrow", 0, 0, 100, 10, dash=True)
    s.plot("series", 100, 100, 600, 400, data="sfr", options={"xRange": [0, -100]})
    j = deck.to_json()
    assert j["format"] == "oviz-slides" and j["version"] == 1
    assert j["defaultTransition"] == {"duration_ms": 2000, "easing": "easeInOutCubic"}
    slide = j["slides"][0]
    assert slide["scene"]["time"] == -20 and slide["padding"] == {"left": 600}
    assert slide["transition"]["duration_ms"] == 500
    kinds = [e["kind"] for e in slide["elements"]]
    assert kinds == ["text", "shape", "plot"]
    text = slide["elements"][0]
    assert text["style"] == {"size": 40, "weight": 700} and text["panel"] is True and text["build"] == 1
    assert slide["elements"][1]["dash"] == [10, 8]


def test_deck_rejects_unknown_plots_data_and_duplicate_ids():
    deck = Deck()
    s = deck.slide()
    with pytest.raises(ValueError):
        s.plot("pie", 0, 0, 10, 10, data={})
    with pytest.raises(KeyError):
        s.plot("series", 0, 0, 10, 10, data="missing")
    s.text("a", 0, 0, 1, 1, id="t")
    with pytest.raises(ValueError):
        s.text("b", 0, 0, 1, 1, id="t")
    with pytest.raises(ValueError):
        deck.slide(id=s.id)


def test_images_are_reencoded_deduplicated_and_attached_as_blobs():
    deck = Deck()
    a = deck.add_image(_png())
    b = deck.add_image(_png())
    assert a == b, "the same picture is stored once"
    data, mime, size = encode_image(_png(4000, 100), max_px=1000)
    assert mime == "image/webp" and size == (1000, 25)
    s = deck.slide()
    el = s.image(_png(alpha=True), 0, 0, 100, 100, clip="circle", crop={"x": -10, "y": -10, "w": 200, "h": 200})
    assert el["crop"]["w"] == 200 and el["asset"] in deck.assets
    bundle = Bundle(manifest={"traces": []}, blobs=[Blob(id="b1-x", payload=b"\x00", dtype="u8", shape=(1,), codec="raw")])
    deck.attach(bundle)
    deck.attach(bundle)  # again: replaces, never duplicates
    ids = [x.id for x in bundle.blobs]
    assert ids.count("b1-x") == 1 and len(ids) == 1 + len(deck.assets)
    for aid, asset in bundle.manifest["deck"]["assets"].items():
        blob = bundle.blob(asset["blob"])
        assert blob.codec == "raw" and blob.mime == asset["mime"]


def test_figure_html_carries_the_deck_and_the_slides_runtime():
    deck = Deck(title="T")
    deck.slide().text("Hi", 0, 0, 100, 40)
    bundle = Bundle(manifest={"title": "x", "traces": [], "time": {"times": [0.0]}}, blobs=[])
    deck.attach(bundle)
    html = render_bundle_html(bundle)
    m = _manifest(html)
    assert m["deck"]["format"] == "oviz-slides" and m["deck"]["slides"][0]["elements"][0]["html"] == "Hi"
    js, css = build.bundle_js(), build.bundle_css()
    for needle in ("class SlidesPlugin", "createSlidePlot", "resolveSceneState", '"oviz-slides"', "frameAngleAt",
                   "class SlidesPresenter", "presenterInfo"):
        assert needle in js
    assert ".ov-sl-page" in css and ".ovp-cursor-line" in css and ".ov-pv-notes-input" in css


def test_compiled_scenes_carry_hidden_image_planes_and_the_rotation_rate():
    from oviz.viewer.compile import compile_scene_spec

    spec = _tiny_spec()
    spec["volumes"] = {"enabled": True, "layers": [], "co_rotation_rate_rad_per_myr": 0.0297}
    spec["image_planes"] = [{"key": "plane", "image_data_url": "data:image/png;base64," + __import__("base64").b64encode(_png()).decode(),
                             "width_pc": 100, "height_pc": 100, "visible": False}]
    b = compile_scene_spec(spec)
    assert b.manifest["world"]["coRotationRate"] == pytest.approx(0.0297)
    assert b.manifest["images"][0]["visible"] is False


def _tiny_spec():
    frames = []
    for t in (-2.0, -1.0, 0.0):
        frames.append({"time": t, "traces": [{"key": "trace-0", "name": "A", "showlegend": True, "default_point_size": 3,
                                              "points": [{"x": t, "y": 0.0, "z": 0.0, "motion": {"key": "a", "age_now_myr": 5}}]}]})
    return {"frames": frames, "initial_frame_index": 2, "legend": {"items": [{"key": "trace-0", "name": "A", "kind": "trace"}]},
            "group_visibility": {"All": {"trace-0": True}}, "default_group": "All"}


@pytest.mark.skipif(not KEYNOTE.exists(), reason="needs the II8 Keynote on this workstation")
def test_keynote_reader_reads_text_images_and_masks_without_changing_the_file():
    import hashlib
    from oviz.keynote import Keynote, text_objects

    before = hashlib.sha256(KEYNOTE.read_bytes()).hexdigest()
    k = Keynote(KEYNOTE)
    slides = k.slides()
    assert k.size == (1920.0, 1080.0) and len(slides) == 55
    title = next(t for t in text_objects(slides[0]) if "Reconstructing" in t["text"])
    assert "core-collapse supernovae" in title["html"] and title["style"]["font"] == "Monaco"
    assert title["valign"] == "middle"
    photos = [o for o in slides[4]["objects"] if o["kind"] == "image"]
    assert all(o.get("mask") and o["mask"]["w"] == pytest.approx(400, abs=1) for o in photos)
    movie = [o for o in slides[1]["objects"] if o["kind"] == "movie"]
    assert movie and movie[0]["asset"].endswith(".png")
    k.close()
    assert hashlib.sha256(KEYNOTE.read_bytes()).hexdigest() == before


# ---------------------------------------------------------------- talks of saved views


def test_text_boxes_anchor_to_the_nearest_corner_edge_or_centre_like_text_mode():
    tl = text_box("Title", 96, 72, 900, 80, preset="title")
    assert (tl["anchor"], tl["x"], tl["y"]) == ("tl", 96.0, 72.0) and tl["style"]["size"] == 64
    br = text_box("Ref", 1300, 980, 560, 60, align="right")
    assert (br["anchor"], br["x"], br["y"]) == ("br", 60.0, 40.0)
    mc = text_box("Question", 460, 440, 1000, 200, size=58)
    assert (mc["anchor"], mc["x"], mc["y"]) == ("mc", 0.0, 0.0)
    forced = text_box("Clock", 1312, 960, 560, 60, anchor="bl")
    assert (forced["anchor"], forced["x"], forced["y"]) == ("bl", 1312.0, 60.0)
    # Ids are stable from build to build (not Python's salted hash).
    assert text_box("Title", 96, 72, 900)["id"] == text_box("Title", 96, 72, 900)["id"]
    pin = pinned_text("α Persei", {"trace": "trace-3", "index": 661}, size=26, color="#ffd27a")
    assert pin["pin"] == "3d" and pin["at"] == {"trace": "trace-3", "index": 661} and pin["style"]["color"] == "#ffd27a"
    assert pinned_text("Here", [1, 2, 3])["at"] == {"pos": [1.0, 2.0, 3.0]}
    # Boxes kept on new views say so; the rest carry no flag at all.
    assert text_box("Kept", 96, 72, 900, keep=True)["keep"] is True and "keep" not in tl
    assert pinned_text("Here", [1, 2, 3], keep=True)["keep"] is True and "keep" not in pin


def test_plot_widgets_check_their_plots_and_attach_their_pictures_as_blobs():
    plots = PlotWidgets()
    plots.data["sfr"] = {"t": [0, -1], "median": [1, 2]}
    wid = plots.add("sfr", "series", title="SFR", data="sfr", link={"range": "age-filter"}, size=(900, 600))
    assert wid == "plot-sfr"
    with pytest.raises(ValueError):
        plots.add("pie", "pie", title="Pie")
    with pytest.raises(KeyError):
        plots.add("rate", "series", title="Rate", data="missing")
    with pytest.raises(ValueError):
        plots.add("sfr", "series", title="Again", data="sfr")
    aid = plots.add_image(_png(), key="photo")
    plots.add("photo", "image", title="α Persei", asset=aid, link={"object": {"trace": "trace-3", "index": 661}})
    bundle = Bundle(manifest={"traces": []}, blobs=[Blob(id="b1-x", payload=b"\x00", dtype="u8", shape=(1,), codec="raw")])
    plots.attach(bundle)
    plots.attach(bundle)  # again: replaces, never duplicates
    m = bundle.manifest["plots"]
    assert m["version"] == 1 and [i["id"] for i in m["items"]] == ["sfr", "photo"]
    assert m["items"][0]["size"] == {"w": 900, "h": 600} and m["items"][1]["link"]["object"]["index"] == 661
    blob = bundle.blob(m["assets"]["photo"]["blob"])
    assert blob.codec == "raw" and blob.mime == m["assets"]["photo"]["mime"]
    assert [b.id for b in bundle.blobs].count(m["assets"]["photo"]["blob"]) == 1 and len(bundle.blobs) == 2


def test_story_views_carry_text_widgets_filter_and_stage_and_clear_them_when_absent():
    story = Story(transition=2.0)
    v = story.view("Star formation", scene={"time": -30, "only": ["Clusters"]},
                   text=[text_box("Star formation", 300, 20, 1300, 90)],
                   widgets={"plot-sfr": widget_at(0.015, 0.11, 0.6, 0.85, band=False)},
                   filter={"param": "ageNow", "range": [0, 40], "mode": "hide"}, stage={"left": 0.62, "top": 0},
                   transition=1.2)
    ext = v["scene"]["ext"]
    assert ext["text"]["version"] == 1 and ext["text"]["items"][0]["html"] == "Star formation"
    assert ext["widgets"]["open"]["plot-sfr"] == {"rect": {"fx": 0.015, "fy": 0.11, "fw": 0.6, "fh": 0.85},
                                                   "state": {"options": {"band": False}}}
    assert ext["filter"]["range"] == [0, 40] and ext["stage"] == {"left": 0.62}
    assert v["transition"] == {"duration_ms": 1200, "easing": "easeInOutCubic"}
    bare = story.view("Next", scene={"time": 0})["scene"]["ext"]
    assert bare == {"text": {"version": 1, "items": []}, "widgets": None, "filter": None, "stage": None,
                    "ui": {"selection": None}}
    with pytest.raises(ValueError):
        story.view("Dup", scene={}, id=v["id"])
    # A view can fade the scene behind its words (at most 0.9).
    assert story.view("Focus", scene={}, fade=0.6)["scene"]["ext"]["text"]["fade"] == 0.6
    assert story.view("Too far", scene={}, fade=3)["scene"]["ext"]["text"]["fade"] == 0.9
    j = story.to_json()
    assert j["schema_version"] == 2 and j["default_transition"]["duration_ms"] == 2000 and len(j["items"]) == 4


def test_figure_html_carries_the_plots_and_the_talk_runtime():
    plots = PlotWidgets()
    plots.data["sfr"] = {"t": [0, -1], "median": [1, 2]}
    plots.add("sfr", "series", title="SFR", data="sfr")
    story = Story()
    story.view("One", scene={"time": 0}, widgets={"plot-sfr": widget_at(0, 0.1, 0.5, 0.8)}, stage={"left": 0.5})
    bundle = Bundle(manifest={"title": "x", "traces": [], "time": {"times": [0.0]}}, blobs=[])
    plots.attach(bundle)
    bundle.manifest["states"] = story.to_json()
    m = _manifest(render_bundle_html(bundle))
    assert m["plots"]["items"][0]["id"] == "sfr" and m["states"]["items"][0]["scene"]["ext"]["stage"] == {"left": 0.5}
    js, css = build.bundle_js(), build.bundle_css()
    for needle in ("class PlotWidgetsPlugin", 'stateExtensions.set("stage"', "normalizeStage", "fromFractions",
                   "function richText", "quietAxisTitles", "ctx.quiet"):
        assert needle in js
    assert ".ov-plotw" in css and '.ov-present[data-open="true"][data-quiet="true"][data-idle="true"]' in css
    # Plot widgets draw quietly: no title bar, buttons on hover, hairlines and one small type scale.
    for needle in ('.ov-widget[data-quiet="true"]', ".ovp--quiet .ovp-axis", ".ovp-veil", ".ov-stage-veil", 'data-talk-idle="true"'):
        assert needle in css
    # A stage's veil, and talks whose chrome rests with the pointer.
    for needle in ("paintStageVeil", "talkIdle", "typeSize"):
        assert needle in js
    # Authoring by hand: words stay with their view, new views start clean (kept boxes carry on),
    # Esc leaves a view, a view's fade, and boxes lined up with the view or each other.
    for needle in ('"content-edit"', "carryText", "propagateKept", "leave()", "updateCurrent", "alignBoxes", "distributeBoxes"):
        assert needle in js
    # ⌘S always saves the figure (never the browser's Save Page As), suggesting the file's own name;
    # a Save-Page-As copy starts clean and says why it has no views.
    for needle in ("ownFileName", 'id: "oviz-figure"', "Save Page command", "stopImmediatePropagation"):
        assert needle in js
    for needle in (".ov-text-fade", ".ov-text-aligns", '.ov-text-box[data-keep="true"]'):
        assert needle in css


def test_talk_text_follows_keynote_boxes():
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    talk = pytest.importorskip("ii8_talk_story", reason="needs the II8 talk script, which is not in the repository")
    est_height, flatten_keynote_html, max_line_width = talk.est_height, talk.flatten_keynote_html, talk.max_line_width

    html, size, lead = flatten_keynote_html('<br><span style="font-size: 0.762em">II8, September 2026</span>', 63)
    assert lead == 1 and abs(size - 48.006) < 1e-9 and "font-size" not in html
    # Mixed sizes stay as they are; tags never count as words.
    html, size, lead = flatten_keynote_html('A <span style="color: #a9a9a9">CfA | Harvard &amp; Smithsonian</span>', 45)
    assert (size, lead) == (45, 0)
    assert abs(max_line_width(html, 45) - (len("A CfA | Harvard & Smithsonian") * 0.6 * 45 + 4)) < 1e-9
    assert est_height("one<br>two", 1000, 40) == 2 * 40 * 1.28


def test_story_carries_what_the_presenter_needs():
    plain = Story()
    plain.view("Overview", scene={"time": 0})
    assert "present" not in plain.to_json() and "present" not in plain.items[0]

    story = Story(autoplay=True, words={"dust": "#ff9347"}, references=[("3D dust map", "Edenhofer et al. 2024")])
    v = story.view("Dust", scene={"time": 0}, caption="Where the {dust|gas and dust} are.", hold=6.5,
                   key=[("dust", "Gas and dust")], free_heading=True, references=True)
    assert v["present"] == {"hold_ms": 6500, "key": [["dust", "Gas and dust"]], "free_heading": True, "references": True}
    block = story.to_json()
    assert block["present"] == {"autoplay": True, "words": {"dust": "#ff9347"},
                                "references": [["3D dust map", "Edenhofer et al. 2024"]]}
    assert json.loads(json.dumps(block))["items"][0]["present"]["hold_ms"] == 6500


def test_story_can_show_no_names():
    story = Story(names=False)
    story.view("Overview", scene={"time": 0})
    assert story.to_json()["present"] == {"names": False}
