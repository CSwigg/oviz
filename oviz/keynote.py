"""Read a Keynote (.key) file without opening or changing it.

Keynote stores slides as Snappy-framed protobuf archives (``Index/*.iwa``)
inside a zip; media sit under ``Data/``. This reader decodes the records
slides use for text, images, movies (their poster frames), shapes and
groups, so a script can rebuild a talk as an Oviz slide deck
(:mod:`oviz.slides`) with the talk's exact words and pictures. The archive
is only ever read.

The field layout follows LibreOffice's libetonyek reader. Build effects,
transitions and charts are not decoded.

    from oviz.keynote import Keynote
    key = Keynote("talk.key")
    for slide in key.slides():
        for obj in slide["objects"]:
            if obj["kind"] == "text":
                print(slide["number"], obj["text"])
"""

from __future__ import annotations

import html
import math
import re
import struct
import zipfile
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from typing import Any, Iterator


def _varint(data: bytes, pos: int = 0) -> tuple[int, int]:
    value = shift = 0
    while pos < len(data) and shift <= 70:
        byte = data[pos]
        pos += 1
        value |= (byte & 127) << shift
        if byte < 128:
            return value, pos
        shift += 7
    raise ValueError("Invalid IWA varint")


def _snappy_block(data: bytes) -> bytes:
    expected, pos = _varint(data)
    result = bytearray()
    while pos < len(data):
        tag = data[pos]
        pos += 1
        kind = tag & 3
        if kind == 0:
            length = tag >> 2
            if length < 60:
                length += 1
            else:
                width = length - 59
                length = int.from_bytes(data[pos:pos + width], "little") + 1
                pos += width
            result.extend(data[pos:pos + length])
            pos += length
        else:
            if kind == 1:
                length = 4 + ((tag >> 2) & 7)
                offset = ((tag & 224) << 3) | data[pos]
                pos += 1
            else:
                length = 1 + (tag >> 2)
                width = 2 if kind == 2 else 4
                offset = int.from_bytes(data[pos:pos + width], "little")
                pos += width
            if not 0 < offset <= len(result):
                raise ValueError("Invalid Snappy copy offset")
            for _ in range(length):
                result.append(result[-offset])
    if pos != len(data) or len(result) != expected:
        raise ValueError("Truncated Snappy block")
    return bytes(result)


def _decompress_iwa(data: bytes) -> bytes:
    result = bytearray()
    pos = 0
    while pos < len(data):
        if data[pos] != 0 or pos + 4 > len(data):
            raise ValueError("Unsupported IWA compression frame")
        length = int.from_bytes(data[pos + 1:pos + 4], "little")
        end = pos + 4 + length
        if end > len(data):
            raise ValueError("Truncated IWA frame")
        result.extend(_snappy_block(data[pos + 4:end]))
        pos = end
    return bytes(result)


class _Message:
    """A decoded protobuf message (fields by number; values raw)."""

    def __init__(self, data: bytes = b""):
        self.fields: dict[int, list[Any]] = defaultdict(list)
        pos = 0
        while pos < len(data):
            key, pos = _varint(data, pos)
            fieldno, wire = key >> 3, key & 7
            if fieldno == 0:
                raise ValueError("Invalid protobuf field")
            if wire == 0:
                value, pos = _varint(data, pos)
            elif wire in (1, 5):
                width = 8 if wire == 1 else 4
                value = struct.unpack("<d" if wire == 1 else "<f", data[pos:pos + width])[0]
                pos += width
            elif wire == 2:
                size, pos = _varint(data, pos)
                value = data[pos:pos + size]
                pos += size
                if len(value) != size:
                    raise ValueError("Truncated protobuf field")
            else:
                raise ValueError(f"Unsupported protobuf wire {wire}")
            self.fields[fieldno].append(value)

    def get(self, key: int, default: Any = None) -> Any:
        return self.fields.get(key, [default])[0]

    def all(self, key: int) -> list[Any]:
        return self.fields.get(key, [])

    def msg(self, *path: int) -> "_Message":
        out = self
        for key in path:
            out = _Message(out.get(key, b""))
        return out

    def messages(self, key: int) -> list["_Message"]:
        return [_Message(value) for value in self.all(key)]

    def ref(self, key: int) -> Any:
        return self.msg(key).get(1)

    def text(self, key: int, default: str = "") -> str:
        value = self.get(key)
        return value.decode("utf-8") if isinstance(value, bytes) else default

    def xy(self, key: int, default: tuple[float, float] = (0.0, 0.0)) -> tuple[float, float]:
        child = self.msg(key)
        return (child.get(1, default[0]), child.get(2, default[1]))


def _iwa_records(data: bytes) -> Iterator[tuple[int, int, _Message]]:
    pos = 0
    while pos < len(data):
        length, pos = _varint(data, pos)
        header = _Message(data[pos:pos + length])
        pos += length
        payloads = []
        record_type = None
        for info in header.messages(2):
            size = info.get(3)
            payloads.append(data[pos:pos + size])
            pos += size
            record_type = info.get(1)
        yield header.get(1), record_type, _Message(b"".join(payloads))
    if pos != len(data):
        raise ValueError("Truncated IWA record")


def _color(message: _Message, default: str | None = None) -> str | None:
    if 3 not in message.fields:
        return default
    rgb = [max(0, min(255, round(message.get(k, 0) * 255))) for k in (3, 4, 5)]
    a = message.get(6, 1)
    return "#{:02x}{:02x}{:02x}".format(*rgb) if a >= 0.999 else f"rgba({rgb[0]},{rgb[1]},{rgb[2]},{a:.3g})"


def _geometry(placement: _Message) -> dict[str, float]:
    geo = placement.msg(1)
    x, y = geo.xy(1)
    width, height = geo.xy(2)
    return {"x": x, "y": y, "w": width, "h": height, "rotation": geo.get(4, 0), "flags": geo.get(3, 3)}


class Keynote:
    """A Keynote document, read-only. ``size`` is the slide size in points."""

    MIME = {".jpg": "image/jpeg", ".jpeg": "image/jpeg", ".png": "image/png", ".gif": "image/gif",
            ".tiff": "image/tiff", ".tif": "image/tiff", ".pdf": "application/pdf",
            ".mov": "video/quicktime", ".m4v": "video/mp4", ".mp4": "video/mp4"}

    def __init__(self, path: str | Path):
        self.path = Path(path).expanduser().resolve()
        self.archive = zipfile.ZipFile(self.path, "r")
        self.records: dict[int, _Message] = {}
        self.types: dict[int, int] = {}
        self.assets: dict[int, str] = {}
        for name in self.archive.namelist():
            if name.startswith("Index/") and name.endswith(".iwa"):
                for identifier, kind, message in _iwa_records(_decompress_iwa(self.archive.read(name))):
                    self.records[identifier] = message
                    self.types[identifier] = kind
            if name.startswith("Data/"):
                match = re.search(r"-(\d+)\.[^.]+$", name)
                if match:
                    self.assets[int(match[1])] = name
        document = self.records[1]
        presentation = self.records[document.ref(2)]
        self.size = tuple(presentation.xy(4))
        self._order = [self.records[node.get(1)] for node in presentation.msg(3).messages(2)]

    def close(self) -> None:
        self.archive.close()

    # ---- styles

    @lru_cache(None)
    def _text_style(self, identifier: int | None) -> dict[str, Any]:
        if identifier is None or identifier not in self.records:
            return {}
        msg = self.records[identifier]
        result = dict(self._text_style(msg.msg(1).ref(3)))
        props = msg.msg(11)
        for fieldno, name in ((1, "bold"), (2, "italic"), (3, "size"), (10, "underline")):
            if fieldno in props.fields:
                result[name] = props.get(fieldno)
        if 5 in props.fields:
            result["font"] = props.text(5)
        if 7 in props.fields:
            result["color"] = _color(props.msg(7), "#ffffff")
        if 12 in msg.fields:
            para = msg.msg(12)
            if 1 in para.fields:
                result["align"] = {0: "left", 1: "right", 2: "center", 3: "justify", 4: "center"}.get(para.get(1), "left")
        return result

    @lru_cache(None)
    def _graphic_style(self, identifier: int | None) -> dict[str, Any]:
        if identifier is None or identifier not in self.records:
            return {}
        msg = self.records[identifier]
        is_media = self.types.get(identifier) == 3016
        head = msg if is_media else msg.msg(1)
        result = dict(self._graphic_style(head.msg(1).ref(3)))
        props = head.msg(11)
        if is_media:
            if 1 in props.fields:
                result["stroke"] = _color(props.msg(1, 1))
                result["stroke_width"] = props.msg(1).get(2, 0)
            if 2 in props.fields:
                result["opacity"] = props.get(2)
        else:
            if 1 in props.fields:
                result["fill"] = _color(props.msg(1).msg(1))
            if 2 in props.fields:
                stroke = props.msg(2)
                result["stroke"] = _color(stroke.msg(1))
                result["stroke_width"] = stroke.get(2, 0) if stroke.msg(6).get(1, 1) != 2 else 0
                if stroke.msg(6).get(1) == 3:
                    result["dash"] = True
            if 3 in props.fields:
                result["opacity"] = props.get(3)
            for fieldno, name in ((6, "arrow_end"), (7, "arrow_start")):
                if fieldno in props.fields:
                    result[name] = props.msg(fieldno).text(5) not in ("", "none")
            layout = msg.msg(11)
            if 2 in layout.fields:
                result["valign"] = {0: "top", 1: "middle", 2: "bottom"}.get(layout.get(2), "top")
        return result

    # ---- text

    def _text(self, identifier: int) -> dict[str, Any]:
        """Text with its base style and a small HTML rendering of its runs."""
        msg = self.records.get(identifier, _Message())
        text = b"".join(msg.all(3)).decode("utf-8")
        text = text.replace(" ", "\n").replace(" ", "\n").replace("\x0b", "\n").replace("￼", "").rstrip("\n")
        paras = [(item.get(1, 0), item.ref(2)) for item in msg.msg(5).messages(1)]
        chars = [(item.get(1, 0), item.ref(2)) for item in msg.msg(8).messages(1)]
        base = dict(self._text_style(next((ref for _, ref in paras if ref), None)))
        breaks = sorted({0, len(text), *[i for i, _ in paras if i <= len(text)], *[i for i, _ in chars if i <= len(text)]})
        parts = []
        paragraph: dict[str, Any] = dict(base)
        character: dict[str, Any] = {}
        sizes = []
        for start, end in zip(breaks, breaks[1:]):
            for offset, ref in paras:
                if offset == start and ref:
                    paragraph = dict(self._text_style(ref))
            for offset, ref in chars:
                if offset == start:
                    character = self._text_style(ref) if ref else {}
            style = {**paragraph, **character}
            chunk = text[start:end]
            if chunk.strip():
                sizes.append(style.get("size", base.get("size", 30)))
            css = []
            if style.get("color") and style.get("color") != base.get("color"):
                css.append(f"color: {style['color']}")
            if bool(style.get("bold")) != bool(base.get("bold")):
                css.append(f"font-weight: {700 if style.get('bold') else 400}")
            if bool(style.get("italic")) != bool(base.get("italic")):
                css.append(f"font-style: {'italic' if style.get('italic') else 'normal'}")
            if style.get("size") and base.get("size") and abs(style["size"] - base["size"]) > 0.5:
                css.append(f"font-size: {style['size'] / base['size']:.3f}em")
            if style.get("underline"):
                css.append("text-decoration: underline")
            body = html.escape(chunk).replace("\n", "<br>")
            parts.append(f'<span style="{"; ".join(css)}">{body}</span>' if css else body)
        return {"text": text, "html": "".join(parts), "style": base, "max_size": max(sizes) if sizes else base.get("size")}

    # ---- objects

    def _drawable(self, identifier: int, dx: float = 0.0, dy: float = 0.0, ancestry: tuple[int, ...] = ()) -> list[dict[str, Any]]:
        if identifier in ancestry:
            raise ValueError("Cyclic Keynote group")
        msg = self.records[identifier]
        kind = self.types[identifier]
        if kind == 7:
            msg, kind = msg.msg(1), 2011
        if kind == 3008:
            geo = _geometry(msg.msg(1))
            out = []
            for r in msg.messages(2):
                out.extend(self._drawable(r.get(1), dx + geo["x"], dy + geo["y"], ancestry + (identifier,)))
            return out
        if kind in (3005, 3007):
            geo = _geometry(msg.msg(1))
            asset_id = msg.ref(11 if kind == 3005 else 15)
            obj = {"kind": "movie" if kind == 3007 else "image", **geo, "x": geo["x"] + dx, "y": geo["y"] + dy,
                   "asset": self.assets.get(asset_id), "style": self._graphic_style(msg.ref(3 if kind == 3005 else 19)),
                   "masked": kind == 3005 and msg.ref(5) in self.records}
            if obj["masked"]:
                # The visible part of the picture: the mask's box, relative to the image's own box.
                mg = _geometry(self.records[msg.ref(5)].msg(1))
                obj["mask"] = {"x": mg["x"], "y": mg["y"], "w": mg["w"], "h": mg["h"]}
            return [obj]
        if kind == 2011:
            shape = msg.msg(1)
            geo = _geometry(shape.msg(1))
            intrinsic = shape.msg(3, 5).xy(2)
            for axis, dim, flag, size in (("x", "w", 1, intrinsic[0]), ("y", "h", 2, intrinsic[1])):
                if not geo["flags"] & flag and size:
                    geo[dim] = size
                    geo[axis] -= size / 2
            obj = {"kind": "shape", **geo, "x": geo["x"] + dx, "y": geo["y"] + dy, "style": self._graphic_style(shape.ref(2))}
            obj["valign"] = obj["style"].get("valign", "middle")
            if msg.get(6, 1) and msg.ref(2) in self.records:
                t = self._text(msg.ref(2))
                if t["text"].strip():
                    obj.update(kind="text", **t)
            return [obj]
        return [{"kind": "unsupported", "id": identifier, "type": kind}]

    def slides(self) -> list[dict[str, Any]]:
        """Every slide in order: its objects (flattened, page coordinates) and notes."""
        result = []
        for number, node in enumerate(self._order, 1):
            identifier = node.ref(2)
            slide = self.records[identifier]
            objects: list[dict[str, Any]] = []
            # Field 7 is the ordered drawable list; placeholders in 5/6 may repeat it.
            for ref in slide.messages(7):
                objects.extend(self._drawable(ref.get(1)))
            notes_ref = self.records.get(slide.ref(27), _Message()).ref(1)
            notes = self._text(notes_ref)["text"] if notes_ref in self.records else ""
            thumb = self.assets.get(node.ref(16))
            result.append({"number": number, "id": identifier, "objects": objects, "notes": notes, "thumbnail": thumb})
        return result

    def read(self, name: str) -> bytes:
        """The bytes of a member (e.g. an object's ``asset``), read from the archive."""
        return self.archive.read(name)

    def find(self, pattern: str) -> str:
        """The one ``Data/`` member whose name contains ``pattern``."""
        hits = [n for n in self.archive.namelist() if n.startswith("Data/") and pattern in n]
        if len(hits) != 1:
            raise KeyError(f"{len(hits)} Keynote media match {pattern!r}: {hits[:5]}")
        return hits[0]


def text_objects(slide: dict[str, Any]) -> list[dict[str, Any]]:
    """A slide's text objects, top to bottom."""
    return sorted((o for o in slide["objects"] if o["kind"] == "text"), key=lambda o: (round(o["y"]), o["x"]))


def mono_font(style: dict[str, Any]) -> bool:
    """Whether a Keynote text style uses a monospaced face (the talk's Monaco)."""
    return bool(re.search(r"monaco|menlo|courier|mono", str(style.get("font", "")), re.I))


def degrees(radians: float) -> float:
    return radians * 180.0 / math.pi
