"""Slide decks inside an Oviz figure.

A :class:`Deck` turns a figure into a presentation: every slide pairs a 3D
scene (camera, time, which layers show and how) with text, images, shapes
and plots laid out on a fixed 16:9 page. In the browser, arrow keys move
through the slides, the 3D view stays live between them, and ``E`` edits the
deck in place (saved back into the HTML with ⌘S).

Build one in Python and hand it to :class:`oviz.OvizFigure`::

    from oviz.slides import Deck

    deck = Deck(title="My talk", theme={"font": "mono"})
    s = deck.slide(scene={"time": -20, "only": ["Clusters"],
                          "camera": {"target": [0, 0, 0], "distance": 3000,
                                     "yaw": -60, "pitch": 35}})
    s.text("Twenty million years ago", 80, 60, 1200, 120, size=56, weight=700)
    s.plot("series", 1180, 560, 680, 440, data="sfr", panel=True,
           options={"xLabel": "Time (Myr)", "yLabel": "SFR"})
    deck.data["sfr"] = {"t": [...], "median": [...], "lo": [...], "hi": [...]}
    OvizFigure(scene_spec, deck=deck).write_html("talk.html")

Page units: the page is ``size`` (1920 × 1080 by default) whatever the
window; x and y run right and down from its top-left corner.

A slide's ``scene`` is a patch over the figure's opening view:

``mode``          ``"3d"`` or ``"sky"``
``camera``        ``{"eye": [x, y, z], "target": [x, y, z], "fov": deg}``, or
                  ``{"target", "distance", "yaw", "pitch", "fov"}`` (degrees),
                  or in Sky ``{"l": deg, "b": deg, "fov": deg}``
``anchor``        ``"lsr"``, ``"sun"`` or ``"free"``
``time``          Myr (negative is the past)
``only``          layer keys or names to show; every other layer hides
``show`` / ``hide``  layers to switch on or off
``traces`` / ``volumes`` / ``images``  per-layer state (opacity, sizeScale, …)
``global``        display settings (pointSize, glow, grid, autoOrbit, …)
``skyOnly``       Sky backgrounds to show (key, survey or label); the others hide
``skyLayers``     per-background state by key, survey or label
                  (``{"GLIMPSE360 Spitzer IR": {"visible": True, "opacity": 0.8}}``)
``ext``           plugin state, e.g. ``{"annotations": {...}}``

Or pass ``state=`` with a full viewer State (what ``Oviz.viewer.getState()``
returns in the browser).
"""

from __future__ import annotations

import hashlib
import io
import json
import mimetypes
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .viewer.bundle import NORMAL, Blob, Bundle

DECK_FORMAT = "oviz-slides"
DECK_VERSION = 1
PLOT_KINDS = ("series", "cmd", "imf", "minimap")
_BLOB_PREFIX = "deck-"


def encode_image(source: str | Path | bytes, *, max_px: int = 2400, fmt: str = "webp",
                 quality: int = 86, lossless: bool | None = None) -> tuple[bytes, str, tuple[int, int]]:
    """Read an image (PNG, JPEG, TIFF, WebP, or the first page of a PDF), fit it
    inside ``max_px`` and re-encode it compactly. Returns ``(bytes, mime, (w, h))``.

    WebP keeps transparency; ``lossless`` defaults to True for small images
    with few colours (diagrams) and False otherwise.
    """
    from PIL import Image

    data = Path(source).read_bytes() if not isinstance(source, (bytes, bytearray)) else bytes(source)
    if data[:4] == b"%PDF":
        data = _rasterize_pdf(data, max_px)
    img = Image.open(io.BytesIO(data))
    img.load()
    if img.mode in ("P", "LA", "PA"):
        img = img.convert("RGBA")
    elif img.mode not in ("RGB", "RGBA"):
        img = img.convert("RGB")
    if max(img.size) > max_px:
        img.thumbnail((max_px, max_px), Image.Resampling.LANCZOS)
    has_alpha = img.mode == "RGBA" and img.getextrema()[3][0] < 255
    if not has_alpha and img.mode == "RGBA":
        img = img.convert("RGB")
    out = io.BytesIO()
    fmt = fmt.lower()
    if fmt == "webp":
        if lossless is None:
            colors = img.getcolors(maxcolors=4096)
            lossless = colors is not None and img.size[0] * img.size[1] <= 1600 * 1200
        img.save(out, format="WEBP", quality=quality, method=6, lossless=bool(lossless))
        mime = "image/webp"
    elif fmt in ("jpg", "jpeg"):
        img.convert("RGB").save(out, format="JPEG", quality=quality, optimize=True, progressive=True)
        mime = "image/jpeg"
    else:
        img.save(out, format="PNG", optimize=True)
        mime = "image/png"
    return out.getvalue(), mime, img.size


def _rasterize_pdf(data: bytes, max_px: int) -> bytes:
    """First page of a PDF as PNG (macOS sips; vector art is drawn at ``max_px``)."""
    with tempfile.TemporaryDirectory(prefix="oviz-pdf-") as tmp:
        src = Path(tmp) / "page.pdf"
        dst = Path(tmp) / "page.png"
        src.write_bytes(data)
        subprocess.run(["sips", "-s", "format", "png", "-Z", str(int(max_px)), str(src), "--out", str(dst)],
                       check=True, capture_output=True)
        return dst.read_bytes()


@dataclass
class Slide:
    """One slide: a 3D scene plus the elements laid out on the page."""

    deck: "Deck" = field(repr=False, compare=False)
    id: str = ""
    title: str = ""
    notes: str = ""
    scene: dict[str, Any] | None = None
    state: dict[str, Any] | None = None
    transition: dict[str, Any] | None = None
    background: dict[str, Any] | None = None
    padding: dict[str, float] | None = None
    steps: dict[str, Any] = field(default_factory=dict)
    hidden: bool = False
    show_time: bool = False
    elements: list[dict[str, Any]] = field(default_factory=list)

    def _add(self, el: dict[str, Any]) -> dict[str, Any]:
        el = {k: v for k, v in el.items() if v is not None}
        el.setdefault("id", f"{el['kind']}-{len(self.elements) + 1}")
        if any(e["id"] == el["id"] for e in self.elements):
            raise ValueError(f"slide {self.id!r} already has an element {el['id']!r}")
        self.elements.append(el)
        return el

    def text(self, html: str, x: float, y: float, w: float, h: float, *, id: str | None = None,
             size: float | None = None, color: str | None = None, weight: int | None = None,
             italic: bool = False, align: str | None = None, valign: str | None = None,
             font: str | None = None, line_height: float | None = None, letter_spacing: float | None = None,
             shadow: bool | None = None, panel: bool = False, build: int = 0, until: int | None = None,
             opacity: float | None = None) -> dict[str, Any]:
        """A text box. ``html`` may use the slide's rich-text subset (b, i,
        span with colour/size, a href, br, ul/li, sub/sup, small)."""
        style = {"size": size, "color": color, "weight": weight, "italic": italic or None, "align": align,
                 "valign": valign, "font": font, "lineHeight": line_height, "letterSpacing": letter_spacing,
                 "shadow": shadow}
        return self._add({"kind": "text", "id": id, "x": x, "y": y, "w": w, "h": h, "html": str(html),
                          "style": {k: v for k, v in style.items() if v is not None}, "panel": panel or None,
                          "build": build or None, "until": until, "opacity": opacity})

    def image(self, image: str | Path | bytes, x: float, y: float, w: float, h: float, *, id: str | None = None,
              fit: str = "contain", clip: str | None = None, border: dict[str, Any] | bool | None = None,
              opacity: float | None = None, alt: str = "", build: int = 0, until: int | None = None,
              max_px: int = 2400, crop: dict[str, float] | None = None) -> dict[str, Any]:
        """An image: a path or bytes (re-encoded, see :func:`encode_image`) or
        an asset id from :meth:`Deck.add_image`. ``crop`` places the whole
        picture at ``{x, y, w, h}`` relative to the element, which then shows
        only its own box of it (a Keynote mask)."""
        asset = image if isinstance(image, str) and image in self.deck.assets else self.deck.add_image(image, max_px=max_px)
        if border is True:
            border = {"color": "rgba(255,255,255,0.85)", "width": 3}
        return self._add({"kind": "image", "id": id, "x": x, "y": y, "w": w, "h": h, "asset": asset, "fit": fit,
                          "clip": clip, "border": border or None, "opacity": opacity, "alt": alt or None,
                          "crop": crop, "build": build or None, "until": until})

    def shape(self, shape: str, x: float, y: float, w: float, h: float, *, id: str | None = None,
              stroke: str | None = "#ffffff", stroke_width: float | None = 3, fill: str | None = None,
              dash: list[float] | bool | None = None, points: list[float] | None = None, radius: float | None = None,
              build: int = 0, until: int | None = None, opacity: float | None = None) -> dict[str, Any]:
        """A rectangle, ellipse, line or arrow (``points`` = [x1, y1, x2, y2] inside the box)."""
        if shape not in ("rect", "ellipse", "line", "arrow"):
            raise ValueError(f"unknown shape {shape!r}")
        return self._add({"kind": "shape", "id": id, "shape": shape, "x": x, "y": y, "w": w, "h": h,
                          "stroke": stroke, "strokeWidth": stroke_width, "fill": fill,
                          "dash": ([10, 8] if dash is True else dash) or None, "points": points, "radius": radius,
                          "build": build or None, "until": until, "opacity": opacity})

    def plot(self, plot: str, x: float, y: float, w: float, h: float, *, data: str | dict[str, Any],
             options: dict[str, Any] | None = None, id: str | None = None, panel: bool = True,
             build: int = 0, until: int | None = None) -> dict[str, Any]:
        """A plot linked to the 3D scene (see ``oviz/viewer/web/src/ui/slides-plots.js``):
        ``series`` (a quantity against time, with a time cursor that scrubs),
        ``cmd`` (colour–magnitude diagram), ``imf`` (mass function and massive
        stars) or ``minimap`` (the frame's place in the Galaxy). ``data`` is a
        key of :attr:`Deck.data` or the data itself."""
        if plot not in PLOT_KINDS:
            raise ValueError(f"unknown plot {plot!r}; use one of {PLOT_KINDS}")
        if isinstance(data, str) and data not in self.deck.data:
            raise KeyError(f"no deck data {data!r}")
        return self._add({"kind": "plot", "id": id, "plot": plot, "x": x, "y": y, "w": w, "h": h, "data": data,
                          "options": options or {}, "panel": panel or None, "build": build or None, "until": until})

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {"id": self.id, "title": self.title, "notes": self.notes, "elements": self.elements}
        for key, value in (("scene", self.scene), ("state", self.state), ("transition", self.transition),
                           ("background", self.background), ("padding", self.padding)):
            if value:
                out[key] = value
        if self.steps:
            out["steps"] = {str(k): v for k, v in self.steps.items()}
        if self.hidden:
            out["hidden"] = True
        if self.show_time:
            out["showTime"] = True
        return out


@dataclass
class Deck:
    """A slide deck embedded in an Oviz figure (see the module docs)."""

    title: str = ""
    size: tuple[int, int] = (1920, 1080)
    theme: dict[str, Any] = field(default_factory=dict)
    autostart: bool = True
    transition: float = 1.4
    easing: str = "easeInOutCubic"
    slides: list[Slide] = field(default_factory=list)
    assets: dict[str, dict[str, Any]] = field(default_factory=dict)
    data: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self._media: dict[str, tuple[bytes, str]] = {}

    def slide(self, *, id: str | None = None, title: str = "", scene: dict[str, Any] | None = None,
              state: dict[str, Any] | None = None, notes: str = "", transition: float | None = None,
              easing: str | None = None, background: dict[str, Any] | str | Path | None = None,
              padding: dict[str, float] | None = None, hidden: bool = False, show_time: bool = False) -> Slide:
        """Add a slide. ``transition`` is how long (s) the scene takes to
        arrive; ``background`` an image (path/asset id) or ``{"color": ...}``
        drawn behind the 3D view; ``padding`` (page units) the part of the
        page the slide's panels take, so the 3D view centres in the rest."""
        sid = id or f"s{len(self.slides) + 1:02d}"
        if any(s.id == sid for s in self.slides):
            raise ValueError(f"duplicate slide id {sid!r}")
        if background is not None and not isinstance(background, dict):
            background = {"asset": background if isinstance(background, str) and background in self.assets
                          else self.add_image(background), "fit": "cover"}
        tr = None
        if transition is not None or easing is not None:
            tr = {"duration_ms": round(1000 * (self.transition if transition is None else float(transition))),
                  "easing": easing or self.easing}
        s = Slide(deck=self, id=sid, title=title, notes=notes, scene=scene, state=state, transition=tr,
                  background=background, padding=padding, hidden=hidden, show_time=show_time)
        self.slides.append(s)
        return s

    def add_image(self, source: str | Path | bytes, *, key: str | None = None, max_px: int = 2400,
                  fmt: str = "webp", quality: int = 86, lossless: bool | None = None) -> str:
        """Embed an image (re-encoded compactly); returns its asset id. The
        same image added twice is stored once."""
        data, mime, (w, h) = encode_image(source, max_px=max_px, fmt=fmt, quality=quality, lossless=lossless)
        digest = hashlib.sha1(data).hexdigest()[:12]
        for aid, (d, _) in self._media.items():
            if hashlib.sha1(d).hexdigest()[:12] == digest:
                return aid
        aid = key or f"img-{len(self._media) + 1}-{digest[:6]}"
        name = Path(source).name if isinstance(source, (str, Path)) and not isinstance(source, bytes) else ""
        self._media[aid] = (data, mime)
        self.assets[aid] = {"mime": mime, "width": int(w), "height": int(h), "name": name, "bytes": len(data)}
        return aid

    def add_media(self, data: bytes, mime: str | None = None, *, key: str | None = None, name: str = "") -> str:
        """Embed already-encoded media as is; returns its asset id."""
        mime = mime or mimetypes.guess_type(name)[0] or "application/octet-stream"
        aid = key or f"media-{len(self._media) + 1}"
        self._media[aid] = (bytes(data), mime)
        self.assets[aid] = {"mime": mime, "name": name, "bytes": len(data)}
        return aid

    def to_json(self, blob_ids: dict[str, str] | None = None) -> dict[str, Any]:
        """The ``manifest.deck`` block (assets point at their blobs)."""
        assets = {}
        for aid, meta in self.assets.items():
            a = dict(meta)
            if blob_ids and aid in blob_ids:
                a["blob"] = blob_ids[aid]
            assets[aid] = a
        return {
            "format": DECK_FORMAT,
            "version": DECK_VERSION,
            "title": self.title,
            "size": list(self.size),
            "theme": self.theme,
            "autostart": self.autostart,
            "defaultTransition": {"duration_ms": round(self.transition * 1000), "easing": self.easing},
            "assets": assets,
            "data": self.data,
            "slides": [s.to_json() for s in self.slides],
        }

    def attach(self, bundle: Bundle) -> Bundle:
        """Put the deck into a compiled bundle: its media as blobs and the
        deck as ``manifest["deck"]``. Attaching again replaces the deck."""
        bundle.blobs[:] = [b for b in bundle.blobs if not b.id.startswith(_BLOB_PREFIX)]
        taken = {b.id for b in bundle.blobs}
        blob_ids: dict[str, str] = {}
        for n, (aid, (data, mime)) in enumerate(self._media.items(), 1):
            safe = "".join(c if c.isalnum() or c in "-_" else "-" for c in aid)[:40]
            bid = f"{_BLOB_PREFIX}{n}-{safe}"
            while bid in taken:
                bid += "x"
            taken.add(bid)
            bundle.blobs.append(Blob(id=bid, payload=data, dtype="bytes", shape=(len(data),), codec="raw",
                                     priority=NORMAL, mime=mime, raw_bytes=len(data)))
            blob_ids[aid] = bid
        bundle.manifest["deck"] = self.to_json(blob_ids)
        return bundle

    def media_bytes(self) -> int:
        """Total size of the embedded media (before base64)."""
        return sum(len(d) for d, _ in self._media.values())


# ---------------------------------------------------------------------------
# Talks built from saved views: text-mode boxes, plot widgets and a Story.
#
# The other way to present in Oviz keeps the figure's own interface: each
# saved view (N in the browser) carries its own text (text mode, ⇧T) and the
# plot widgets it opens, and P presents the views in order. ``Story`` writes
# such views from Python as scene patches (the same ``scene`` as a slide's),
# ``text_box`` places text the way the browser does, and ``PlotWidgets`` adds
# plots that do not live in 3D but follow and steer the scene.

TEXT_PAGE = (1920, 1080)
TEXT_PRESET_SIZES = {"title": 64, "body": 32, "caption": 24}


def _text_id(*parts: Any) -> str:
    # Stable across builds (Python's hash() is salted per process).
    return "tx-" + hashlib.sha1(json.dumps(parts, default=str).encode()).hexdigest()[:10]


def text_box(html: str, x: float, y: float, w: float, h: float | None = None, *, id: str | None = None,
             preset: str = "body", size: float | None = None, weight: int | None = None, italic: bool = False,
             color: str | None = None, align: str | None = None, font: str = "mono", panel: bool = False,
             anchor: str | None = None, keep: bool = False) -> dict[str, Any]:
    """A text-mode box on the 1920 × 1080 reference page, from a Keynote-style
    box (top-left ``x, y``, width ``w``, and height ``h`` to centre it
    vertically). Like the browser's text mode, it is measured from the corner,
    edge or centre of the view nearest to it (by thirds), so it keeps its place
    in any window shape; pass ``anchor`` ("tl" … "br") to choose. ``keep``
    carries the box into new views made from its view in the browser (N);
    give it the same ``id`` on several views to keep it still between them."""
    W, H = TEXT_PAGE
    hh = h if h is not None else 0.0
    cx, cy = x + w / 2, y + hh / 2
    hz = anchor[1] if anchor else ("l" if cx < W / 3 else "r" if cx > 2 * W / 3 else "c")
    v = anchor[0] if anchor else ("t" if cy < H / 3 else "b" if cy > 2 * H / 3 else "m")
    ox = x if hz == "l" else W - (x + w) if hz == "r" else cx - W / 2
    oy = y if v == "t" else H - (y + hh) if v == "b" else cy - H / 2
    style: dict[str, Any] = {"preset": preset, "size": size or TEXT_PRESET_SIZES.get(preset, 32), "font": font, "panel": bool(panel)}
    for key, value in (("weight", weight), ("color", color), ("align", align)):
        if value is not None:
            style[key] = value
    if italic:
        style["italic"] = True
    box = {"id": id or _text_id(html, x, y), "html": str(html), "w": float(w), "pin": "screen",
           "anchor": f"{v}{hz}", "x": round(float(ox), 2), "y": round(float(oy), 2), "style": style}
    if keep:
        box["keep"] = True
    return box


def pinned_text(html: str, at: list[float] | dict[str, Any], *, w: float = 420, dx: float = 14, dy: float = -10,
                id: str | None = None, preset: str = "body", size: float | None = None, weight: int | None = None,
                color: str | None = None, font: str = "mono", panel: bool = False, keep: bool = False) -> dict[str, Any]:
    """A text-mode box hanging off a place in the scene: ``at`` is a point
    ``[x, y, z]`` (pc) or ``{"trace": key, "index": i}`` (it rides with that
    object). Its bottom-left corner sits (dx, dy) reference px from where the
    point projects."""
    style: dict[str, Any] = {"preset": preset, "size": size or TEXT_PRESET_SIZES.get(preset, 32), "font": font, "panel": bool(panel)}
    for key, value in (("weight", weight), ("color", color)):
        if value is not None:
            style[key] = value
    where = {"pos": [float(c) for c in at]} if isinstance(at, (list, tuple)) else dict(at)
    box = {"id": id or _text_id(html, json.dumps(where, sort_keys=True)), "html": str(html), "w": float(w), "pin": "3d",
           "at": where, "dx": float(dx), "dy": float(dy), "style": style}
    if keep:
        box["keep"] = True
    return box


def widget_at(fx: float, fy: float, fw: float, fh: float, **options: Any) -> dict[str, Any]:
    """Where a view opens a plot widget (fractions of the window, 0…1) and
    the plot's settings (see PlotWidgets.add)."""
    return {"rect": {"fx": float(fx), "fy": float(fy), "fw": float(fw), "fh": float(fh)}, "state": {"options": options}}


@dataclass
class PlotWidgets:
    """Plots as floating widgets (``manifest.plots``): see
    ``oviz/viewer/web/src/ui/plot-widgets.js``. Each is in the Widgets menu,
    follows the scene's time and can steer it."""

    items: list[dict[str, Any]] = field(default_factory=list)
    data: dict[str, Any] = field(default_factory=dict)
    assets: dict[str, dict[str, Any]] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self._media: dict[str, tuple[bytes, str]] = {}

    def add(self, id: str, kind: str, *, title: str, data: str | dict[str, Any] | None = None,
            options: dict[str, Any] | None = None, link: dict[str, Any] | None = None, size: tuple[int, int] | None = None,
            description: str = "", caption: str | None = None, asset: str | None = None) -> str:
        """Add a plot; returns its widget id (``plot-<id>``) for ``Story.view(widgets=...)``.

        ``kind``: ``series``, ``cmd``, ``imf``, ``minimap`` or ``image``.
        ``link``: what selecting a time range (⇧ drag) does to the scene:
        ``{"range": "age-filter"}`` dims what was not born then,
        ``{"range": "kde-window", "volume": key, "window": default}`` shows that
        volume's event density over exactly the range. A picture of something
        in the scene says which object it shows, ``{"object": {"trace": key,
        "index": i}}``: hovering one highlights the other.
        """
        if kind not in PLOT_KINDS + ("image",):
            raise ValueError(f"unknown plot kind {kind!r}")
        if isinstance(data, str) and data not in self.data:
            raise KeyError(f"no plot data {data!r}")
        if any(it["id"] == id for it in self.items):
            raise ValueError(f"duplicate plot {id!r}")
        item: dict[str, Any] = {"id": id, "kind": kind, "title": title, "options": options or {}}
        for key, value in (("data", data), ("link", link), ("description", description or None), ("caption", caption), ("asset", asset)):
            if value is not None:
                item[key] = value
        if size:
            item["size"] = {"w": int(size[0]), "h": int(size[1])}
        self.items.append(item)
        return f"plot-{id}"

    def add_image(self, source: str | Path | bytes, *, key: str | None = None, max_px: int = 1600, quality: int = 84) -> str:
        data, mime, (w, h) = encode_image(source, max_px=max_px, quality=quality)
        aid = key or f"plotimg-{len(self._media) + 1}"
        self._media[aid] = (data, mime)
        self.assets[aid] = {"mime": mime, "width": int(w), "height": int(h), "bytes": len(data)}
        return aid

    def attach(self, bundle: Bundle) -> Bundle:
        """Put the plots (and their pictures, as blobs) into a compiled bundle."""
        prefix = "plots-"
        bundle.blobs[:] = [b for b in bundle.blobs if not b.id.startswith(prefix)]
        taken = {b.id for b in bundle.blobs}
        assets = {}
        for n, (aid, (data, mime)) in enumerate(self._media.items(), 1):
            bid = f"{prefix}{n}-{''.join(c if c.isalnum() or c in '-_' else '-' for c in aid)[:40]}"
            while bid in taken:
                bid += "x"
            taken.add(bid)
            bundle.blobs.append(Blob(id=bid, payload=data, dtype="bytes", shape=(len(data),), codec="raw",
                                     priority=NORMAL, mime=mime, raw_bytes=len(data)))
            assets[aid] = {**self.assets[aid], "blob": bid}
        bundle.manifest["plots"] = {"version": 1, "items": self.items, "data": self.data,
                                    "assets": {**{k: v for k, v in self.assets.items() if k not in assets}, **assets}}
        return bundle


@dataclass
class Story:
    """Saved views that present a talk inside the figure's own interface.

    Each view is a scene patch (camera, time, layers: see the module docs),
    the text it shows (``text_box`` / ``pinned_text``) and the plot widgets it
    opens (``{widget_id: widget_at(...)}``). Put ``to_json()`` in the scene
    spec's ``states`` before compiling; P presents the views in order, and
    everything stays editable in the browser (⇧T, N, ⌘S).

    Presented, a view shows one sentence at the top (its ``caption``, else
    its name; with ``names=False`` a view without a caption shows no
    sentence) and the story can play by itself. ``autoplay`` plays it from
    the moment it is first shown; ``words`` gives the colour of each name a
    caption or a key may use ("{dust|the dust}" colours those words;
    "_Gaia_" sets one in italics); ``references`` are rows of (what, who),
    shown beside the views added with ``references=True``."""

    transition: float = 1.6
    easing: str = "easeInOutCubic"
    present_first: bool = False
    items: list[dict[str, Any]] = field(default_factory=list)
    autoplay: bool = False
    words: dict[str, str] = field(default_factory=dict)
    references: list[tuple[str, str]] = field(default_factory=list)
    names: bool = True

    def view(self, name: str, *, scene: dict[str, Any], text: list[dict[str, Any]] = (), widgets: dict[str, Any] | None = None,
             filter: dict[str, Any] | None = None, stage: dict[str, float] | None = None, caption: str = "",
             camera: str = "follow", transition: float | None = None, id: str | None = None,
             fade: float = 0.0, hold: float | None = None, key: list[tuple[str, str]] | None = None,
             free_heading: bool = False, references: bool = False) -> dict[str, Any]:
        """Add a saved view; returns it. ``filter`` is a distribution filter to
        apply ({"param": "ageNow", "range": [lo, hi], "mode": "dim"}); ``stage``
        is the part of the window its plots cover ({"left": 0.5}: fractions per
        edge), so the scene centres in the rest while the text stays put.
        ``fade`` (0…0.9) dims the scene behind the view's words.

        For the presenter: ``hold`` is how many seconds the view stays, once
        the move into it has ended, while the story plays (by default long
        enough to read its caption); ``key`` is rows of (colour, name) shown
        in place of the figure's key and colour bars, a colour being a name
        in the story's ``words`` or a CSS colour; ``free_heading`` reaches a
        3D view from the side the camera is already on; ``references`` shows
        the story's references beside it."""
        vid = id or f"v{len(self.items) + 1:02d}"
        if any(it["id"] == vid for it in self.items):
            raise ValueError(f"duplicate view {vid!r}")
        sc = json.loads(json.dumps(scene))
        ext = dict(sc.get("ext") or {})
        # Every view says what text and which widgets it shows (none clears them).
        ext["text"] = {"version": 1, "items": list(text)}
        if fade:
            ext["text"]["fade"] = round(min(0.9, max(0.0, float(fade))), 3)
        ext["widgets"] = {"open": dict(widgets)} if widgets else None
        ext["filter"] = filter
        ext["stage"] = {k: float(v) for k, v in stage.items() if float(v) > 0} or None if stage else None
        # A selection made in one view never follows the talk into the next.
        ext.setdefault("ui", {"selection": None})
        sc["ext"] = ext
        item: dict[str, Any] = {"id": vid, "name": name, "caption": caption, "camera": camera, "scene": sc}
        if transition is not None:
            item["transition"] = {"duration_ms": round(1000 * float(transition)), "easing": self.easing}
        present: dict[str, Any] = {}
        if hold is not None:
            present["hold_ms"] = round(1000 * float(hold))
        if key:
            present["key"] = [[str(colour), str(label)] for colour, label in key]
        if free_heading:
            present["free_heading"] = True
        if references:
            present["references"] = True
        if present:
            item["present"] = present
        self.items.append(item)
        return item

    def to_json(self) -> dict[str, Any]:
        block: dict[str, Any] = {
            "schema_version": 2, "present_only": False, "default_mode": "present" if self.present_first else "edit",
            "autosave_drafts": True, "default_transition": {"duration_ms": round(1000 * self.transition), "easing": self.easing},
            "items": self.items}
        present: dict[str, Any] = {}
        if self.autoplay:
            present["autoplay"] = True
        if not self.names:
            present["names"] = False
        if self.words:
            present["words"] = dict(self.words)
        if self.references:
            present["references"] = [[str(what), str(who)] for what, who in self.references]
        if present:
            block["present"] = present
        return block
