"""Build a native CDXML TLC plate and retain its observations separately."""

from __future__ import annotations

import csv
import io
import itertools
import json
import math
import textwrap
from pathlib import Path
from xml.etree import ElementTree as ET


_SPOT_KEYS = {
    "rf", "baseline", "front", "center", "layout_fraction", "width_pt",
    "height_pt", "tail_pt", "style", "uncertainty", "note",
}
_COORDINATE_KEYS = ("baseline", "front", "center")
_TABLE_COLUMNS = (
    "lane", "lane_index", "spot", "rf", "layout_fraction", "rf_method",
    "width_pt", "height_pt", "tail_pt", "style", "uncertainty", "note",
)
_FIXED_SCALE = 65536
_MAX_SPOT_DIMENSION = (2**31 - 1) / _FIXED_SCALE


def _object(value: object, allowed: set[str], field: str) -> dict:
    if not isinstance(value, dict):
        raise ValueError(f"{field} must be an object")
    unknown = value.keys() - allowed
    if unknown:
        raise ValueError(f"{field} has unknown fields: {', '.join(sorted(map(str, unknown)))}")
    return value


def _text(value: object, field: str, *, required: bool = False) -> str:
    if not isinstance(value, str) or any(
        ord(char) < 32 or 0xD800 <= ord(char) <= 0xDFFF or ord(char) in {0xFFFE, 0xFFFF}
        for char in value
    ):
        raise ValueError(f"{field} must be a single line of text")
    if required and not value.strip():
        raise ValueError(f"{field} must be nonempty")
    return value


def _number(value: object, field: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (float, int)):
        raise ValueError(f"{field} must be a finite number")
    try:
        result = float(value)
    except OverflowError as error:
        raise ValueError(f"{field} must be a finite number") from error
    if not math.isfinite(result):
        raise ValueError(f"{field} must be a finite number")
    return result


def _fraction(value: object, field: str) -> float:
    result = _number(value, field)
    if not 0 <= result <= 1:
        raise ValueError(f"{field} must be between 0 and 1")
    return 0.0 if result == 0 else result


def _point(value: object, field: str) -> list[float]:
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise ValueError(f"{field} must contain exactly two coordinates")
    return [_number(coordinate, field) for coordinate in value]


def _dimensions(spot: dict, field: str) -> dict:
    result = {}
    for name, default in (("width_pt", 8), ("height_pt", 5), ("tail_pt", 0)):
        value = _number(spot.get(name, default), f"{field}.{name}")
        if not 0 <= value <= _MAX_SPOT_DIMENSION or (name != "tail_pt" and round(value * _FIXED_SCALE) == 0):
            raise ValueError(f"{field}.{name} is outside the representable range for this dimension")
        result[name] = value
    return result


def _spot(value: object, label: str, lane_index: int, spot_index: int) -> dict:
    field = f"lane {lane_index}, spot {spot_index}"
    spot = _object(value, _SPOT_KEYS, field)
    coordinates = {
        key: _point(spot[key], f"{field}.{key}")
        for key in _COORDINATE_KEYS if key in spot
    }
    if "rf" in spot and coordinates:
        raise ValueError(f"{field} supplies both rf and coordinates")
    note = _text(spot.get("note", ""), f"{field}.note")
    uncertainty = _text(spot.get("uncertainty", ""), f"{field}.uncertainty")
    style = spot.get("style", "filled")
    if style not in ("filled", "outline"):
        raise ValueError(f"{field}.style must be filled or outline")

    baseline = coordinates.get("baseline")
    front = coordinates.get("front")
    if baseline is not None and front is not None:
        axis_x = front[0] - baseline[0]
        axis_y = front[1] - baseline[1]
        scale = max(abs(axis_x), abs(axis_y))
        if not scale:
            raise ValueError(f"{field} has a zero-length baseline-to-front axis")
        if not math.isfinite(scale):
            raise ValueError(f"{field} baseline-to-front axis exceeds the finite coordinate range")

    if "rf" in spot or len(coordinates) == len(_COORDINATE_KEYS):
        if "layout_fraction" in spot:
            raise ValueError(f"{field}.layout_fraction is only for spots without a measured Rf")
        if "rf" in spot:
            rf = _fraction(spot["rf"], f"{field}.rf")
            method = "supplied"
        else:
            center = coordinates["center"]
            scaled_x, scaled_y = axis_x / scale, axis_y / scale
            projected = (
                ((center[0] - baseline[0]) / scale) * scaled_x
                + ((center[1] - baseline[1]) / scale) * scaled_y
            ) / (scaled_x**2 + scaled_y**2)
            rf = _fraction(projected, f"{field} projected Rf")
            method = "projected"
        layout_fraction = None
    else:
        if "layout_fraction" not in spot or not note.strip():
            raise ValueError(f"{field} without a measured Rf requires layout_fraction and a descriptive note")
        layout_fraction = _fraction(spot["layout_fraction"], f"{field}.layout_fraction")
        rf = None
        method = "unmeasured"

    return {
        "lane": label,
        "lane_index": lane_index,
        "spot": spot_index,
        "rf": rf,
        "layout_fraction": layout_fraction,
        "rf_method": method,
        **coordinates,
        **_dimensions(spot, field),
        "style": style,
        "uncertainty": uncertainty,
        "note": note,
    }


def _source(value: object) -> dict:
    source = _object(value, {"kind", "path"}, "source")
    if source.get("kind") not in ("description", "photo", "measurements"):
        raise ValueError("source.kind must be description, photo, or measurements")
    if "path" in source:
        _text(source["path"], "source.path", required=True)
    return dict(source)


def _caption(
    page: ET.Element, identifier: str, text: str, x: float, y: float, *,
    size: int = 9, justification: str = "Left",
) -> None:
    caption = ET.SubElement(page, "t", id=identifier, p=f"{x:.6g} {y:.6g}", Justification=justification)
    ET.SubElement(caption, "s", font="3", size=str(size)).text = text


def _cdxml(title: str, lanes: list[tuple[str, list[dict]]]) -> bytes:
    ids = (str(identifier) for identifier in itertools.count(4))
    doc = ET.Element("CDXML", BondLength="14.4")
    font_table = ET.SubElement(doc, "fonttable")
    ET.SubElement(font_table, "font", id="3", charset="iso-8859-1", name="Helvetica")
    page = ET.SubElement(doc, "page", id=next(ids), BoundingBox="0 0 612 792")
    plate = ET.SubElement(
        page, "tlcplate", id=next(ids), BoundingBox="40 40 240 260",
        TopLeft="40 40", TopRight="240 40", BottomLeft="40 260", BottomRight="240 260",
        OriginFraction="0.1", SolventFrontFraction="0.1",
        ShowOrigin="yes", ShowSolventFront="yes", ShowBorders="yes",
    )
    if not any(row["rf"] is not None for _, rows in lanes for row in rows):
        plate.set("ShowSolventFront", "no")
    if title:
        _caption(page, next(ids), title, 40, 30, size=12)
    note_y = 295
    for index, (label, rows) in enumerate(lanes, start=1):
        lane = ET.SubElement(plate, "tlclane", id=next(ids))
        lane_x = 45 + 190 * (index - 0.5) / len(lanes)
        _caption(page, next(ids), label, lane_x, 275, justification="Center")
        for row in rows:
            measured = row["rf"] is not None
            position = row["rf"] if measured else row["layout_fraction"]
            ET.SubElement(
                lane, "tlcspot", id=next(ids), Rf=format(position, ".16g"),
                Width=str(round(row["width_pt"] * _FIXED_SCALE)),
                Height=str(round(row["height_pt"] * _FIXED_SCALE)),
                Tail=str(round(row["tail_pt"] * _FIXED_SCALE)),
                CurveType="128" if row["style"] == "filled" else "0",
                ShowRf="yes" if measured else "no",
            )
            notes = [text for text in (row["note"], row["uncertainty"]) if text]
            if notes:
                description = " · ".join(notes)
                for line in textwrap.wrap(f"{label}, spot {row['spot']}: {description}", width=90):
                    _caption(page, next(ids), line, 40, note_y)
                    note_y += 12
    if note_y > 750:
        raise ValueError("Too many TLC notes for one page; split the request into separate plates")
    ET.indent(doc, space="  ")
    return ET.tostring(doc, encoding="utf-8", xml_declaration=True) + b"\n"


def prepare(spec: dict, out_dir: str | Path) -> dict:
    """Validate the observations and write input.cdxml, spots.csv, and spots.json."""
    spec = _object(spec, {"title", "source", "lanes"}, "TLC specification")
    title = _text(spec.get("title", ""), "title")
    source = _source(spec["source"]) if "source" in spec else None
    values = spec.get("lanes")
    if not isinstance(values, list) or not values:
        raise ValueError("lanes must be a nonempty list")
    lanes = []
    for index, value in enumerate(values, start=1):
        lane = _object(value, {"label", "spots"}, f"lane {index}")
        label = _text(lane.get("label"), f"lane {index}.label", required=True)
        spots = lane.get("spots")
        if not isinstance(spots, list):
            raise ValueError(f"lane {index}.spots must be a list")
        rows = [_spot(value, label, index, number) for number, value in enumerate(spots, start=1)]
        lanes.append((label, rows))
    rows = [row for _, spots in lanes for row in spots]
    report = {
        "title": title,
        "source": source,
        "lane_count": len(lanes),
        "spot_count": len(rows),
        "spots": rows,
    }

    csv_data = io.StringIO(newline="")
    writer = csv.DictWriter(csv_data, fieldnames=_TABLE_COLUMNS, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    directory = Path(out_dir).absolute()
    files = {
        "input_cdxml": (directory / "input.cdxml", _cdxml(title, lanes)),
        "spots_csv": (directory / "spots.csv", csv_data.getvalue().encode("utf-8")),
        "spots_json": (directory / "spots.json", (json.dumps(report, ensure_ascii=False, indent=2) + "\n").encode("utf-8")),
    }
    created = []
    try:
        directory.mkdir(parents=True, exist_ok=True)
        for path, content in files.values():
            with path.open("xb") as stream:
                created.append(path)
                stream.write(content)
    except OSError as error:
        for path in created:
            path.unlink(missing_ok=True)
        raise ValueError(f"Could not write TLC preparation files: {error}") from error
    return {**report, **{name: str(path) for name, (path, _) in files.items()}}
