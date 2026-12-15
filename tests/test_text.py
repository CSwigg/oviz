"""Text mode (Shift+T): titles and captions saved with the views.

The model is tested in ``tests/viewer_js/text.test.mjs``; this checks that
figures carry it and that a figure's own text reaches the viewer.
"""

from __future__ import annotations

import json
import re

from oviz.viewer import build
from oviz.viewer.bundle import Bundle
from oviz.viewer.figure import render_bundle_html


def test_the_runtime_carries_text_mode():
    js, css = build.bundle_js(), build.bundle_css()
    for needle in ("class TextPlugin", "textTransitionPlan", "anchorFromRect", 'stateExtensions.set("text"'):
        assert needle in js
    for needle in (".ov-text-layer", ".ov-text-box", ".ov-text-fmt"):
        assert needle in css


def test_a_figure_opens_with_its_own_text():
    text = {"version": 1, "items": [{"id": "t", "html": "Hello", "anchor": "tl", "x": 96, "y": 72, "style": {"preset": "title"}}]}
    bundle = Bundle(manifest={"title": "x", "traces": [], "time": {"times": [0.0]}, "text": text}, blobs=[])
    html = render_bundle_html(bundle)
    m = json.loads(re.search(r'id="oviz-manifest">(.*?)</script>', html, re.S).group(1))
    assert m["text"] == text
