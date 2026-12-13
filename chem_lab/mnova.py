"""Traceable 1D workups. Candidate interpretation is kept separate from measurements."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import shutil
import numpy as np
from scipy.signal import find_peaks

from .data import extract_archive, hash_tree, inspect_bruker, metadata_conflicts
from .json_input import read_json
from .native import SCRIPTS, mnova_run, app_info, MNOVA
from .structures import prepare as prepare_structure


SPECTRUM_NUCLEI = ("1H", "13C")
SPECTRUM_NUMBER_TYPES = (int, float, np.integer, np.floating)


def validate_regions(regions: list, nucleus: str) -> list:
    """Validate reviewed regions without changing their values or order."""
    if nucleus not in SPECTRUM_NUCLEI:
        raise ValueError("Integration requires a 1H or 13C nucleus")
    if not isinstance(regions, list):
        raise ValueError("Regions must be a JSON list")

    def finite_number(value):
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return False
        try:
            return math.isfinite(value)
        except OverflowError:
            return False

    labels = set()
    bounds = []
    for region in regions:
        if not isinstance(region, dict):
            raise ValueError("Each region must be an object")
        for key in ("from", "to"):
            if not finite_number(region.get(key)):
                raise ValueError(f"Region {key} must be a finite ppm value")
        if region["from"] == region["to"]:
            raise ValueError("An integration region must have nonzero width")
        label = region.get("label")
        if not isinstance(label, str) or not label.strip() or label in labels:
            raise ValueError("Every region needs a unique nonempty label")
        labels.add(label)
        if region.get("role", "unassigned") not in ("analyte", "solvent", "unassigned", "possible_impurity"):
            raise ValueError("Unknown region role")
        if "protons" in region:
            protons = region["protons"]
            if nucleus != "1H" or not finite_number(protons) or protons <= 0:
                raise ValueError("Proton counts must be positive and may only normalize 1H data")
        bounds.append(tuple(sorted((region["from"], region["to"]))))
    bounds.sort()
    for previous, current in zip(bounds, bounds[1:]):
        if previous[1] > current[0]:
            raise ValueError("Overlapping integral regions would double-count signal; use a grouped region")
    return regions


def spectrum_axis(series: dict, points: int) -> tuple[np.ndarray, float]:
    """Validate the exported descending ppm grid and return it with Hz spacing."""
    axis_values = (series["x_step_ppm"], series["x_start_ppm"], series["frequency_mhz"])
    if any(isinstance(value, bool) or not isinstance(value, SPECTRUM_NUMBER_TYPES) for value in axis_values):
        raise ValueError("Exported ppm axis and acquisition frequency must be numbers")
    try:
        step, start, frequency = map(float, axis_values)
    except (OverflowError, ValueError) as error:
        raise ValueError("Exported ppm axis and acquisition frequency must be finite") from error
    for raw, converted in zip(axis_values, (step, start, frequency)):
        _require_exact_integer(raw, converted)
    if not math.isfinite(start) or not math.isfinite(step) or step >= 0:
        raise ValueError("Exported ppm axis requires a finite start and negative finite step")
    spacing_hz = abs(step) * frequency
    if not math.isfinite(spacing_hz) or spacing_hz <= 0:
        raise ValueError("Exported acquisition frequency and resulting Hz spacing must be positive and finite")
    with np.errstate(over="ignore", invalid="ignore"):
        x = start + np.arange(points) * step
    if not np.all(np.isfinite(x)) or not np.all(x[1:] < x[:-1]):
        raise ValueError("Exported ppm axis must be finite and strictly descending at each point")
    return x, spacing_hz


def _require_exact_integer(raw, converted: float) -> None:
    if isinstance(raw, (int, np.integer)) and int(raw) != int(converted):
        raise ValueError("An exported integer loses precision in binary64")


def spectrum_values(raw) -> np.ndarray:
    """Use the same numeric input contract for measurement and saved readback."""
    values = np.asarray(raw, dtype=object)
    if values.ndim != 1 or len(values) < 4 or any(
        isinstance(value, bool) or not isinstance(value, SPECTRUM_NUMBER_TYPES) for value in values
    ):
        raise ValueError("Exported spectrum values must be a one-dimensional list of at least four numbers")
    try:
        y = values.astype(float)
    except (OverflowError, ValueError) as error:
        raise ValueError("Exported spectrum values must be finite") from error
    if not np.all(np.isfinite(y)):
        raise ValueError("Exported spectrum values must be finite")
    for original, converted in zip(values, y):
        _require_exact_integer(original, converted)
    return y


def measurements(series: dict, regions: list, normalize: str | None = None) -> dict:
    """Measure peaks and signed region areas on the exported descending ppm grid."""
    required = {"nucleus", "values", "x_step_ppm", "x_start_ppm", "frequency_mhz"}
    if not isinstance(series, dict) or not required.issubset(series):
        raise ValueError("Exported spectrum requires nucleus, values, ppm axis and acquisition frequency")
    nucleus = series["nucleus"]
    validate_regions(regions, nucleus)
    if normalize is not None:
        if nucleus != "1H":
            raise ValueError("Proton normalization is only available for 1H data")
        if not isinstance(normalize, str) or not normalize.strip():
            raise ValueError("Normalization needs a nonempty integration region label")

    y = spectrum_values(series["values"])
    x, spacing_hz = spectrum_axis(series, len(y))

    # Local derivative MAD estimates noise; this is a heuristic, not a quality certificate.
    with np.errstate(over="ignore", invalid="ignore"):
        dy = np.diff(y)
        noise = float(np.median(np.abs(dy - np.median(dy))) / 0.67448975 / math.sqrt(2))
    intensity_range = float(np.max(y)) - float(np.min(y))
    if not math.isfinite(6 * noise) or not math.isfinite(intensity_range):
        raise ValueError("Exported intensities exceed the finite range for peak picking")
    threshold = max(6 * noise, intensity_range * 0.001)
    indices, properties = find_peaks(y, prominence=threshold, distance=2)
    peaks = [{"ppm": float(x[i]), "height": float(y[i]), "prominence": float(prom),
              "method": "local maximum; six derivative-MAD noise estimates or 0.1% range"}
             for i, prom in zip(indices, properties["prominences"])]

    rows = []
    ascending_ppm, ascending_intensity = x[::-1], y[::-1]
    minimum, maximum = float(ascending_ppm[0]), float(ascending_ppm[-1])
    # Decimal bounds can round differently than the computed grid endpoint.
    # Cap the tolerance well below one measured point to prevent extrapolation.
    endpoint_tolerance = min(2 * math.ulp(max(abs(minimum), abs(maximum))),
                             abs(float(series["x_step_ppm"])) * 1e-6)
    for region in regions:
        lo, hi = sorted((region["from"], region["to"]))
        clipped_lo, clipped_hi = max(lo, minimum), min(hi, maximum)
        if (clipped_lo - lo > endpoint_tolerance or hi - clipped_hi > endpoint_tolerance
                or clipped_lo >= clipped_hi):
            raise ValueError(f"Region {region['label']} lies outside the measured axis")
        lo, hi = clipped_lo, clipped_hi
        interior_start = np.searchsorted(ascending_ppm, lo, side="right")
        interior_end = np.searchsorted(ascending_ppm, hi, side="left")
        interior = slice(interior_start, interior_end)
        endpoints = np.interp([lo, hi], ascending_ppm, ascending_intensity)
        region_ppm = np.concatenate(([lo], ascending_ppm[interior], [hi]))
        region_intensity = np.concatenate(([endpoints[0]], ascending_intensity[interior], [endpoints[1]]))
        with np.errstate(over="ignore", invalid="ignore"):
            area = float(np.trapezoid(region_intensity, region_ppm))
        if not math.isfinite(area):
            raise ValueError(f"Region {region['label']} exceeds the finite range for integration")
        rows.append({**region, "raw_area_intensity_ppm": area, "normalized_protons": None})

    if normalize is not None:
        ref = next((r for r in rows if r["label"] == normalize), None)
        if not ref or ref.get("role") != "analyte" or not ref.get("protons") or ref["raw_area_intensity_ppm"] <= 0:
            raise ValueError("Normalization requires a positive-area analyte region with justified proton count")
        for row in rows:
            if row.get("role") == "analyte":
                count = row["raw_area_intensity_ppm"] / ref["raw_area_intensity_ppm"] * ref["protons"]
                if not math.isfinite(count):
                    raise ValueError(f"Region {row['label']} exceeds the finite range for normalization")
                row["normalized_protons"] = count
    return {"noise_estimate": noise, "peak_threshold": threshold, "peaks": peaks,
            "integrals": rows, "normalization_region": normalize,
            "integration_method": "Signed trapezoidal area with linear interpolation at the supplied ppm bounds, "
                                  "with roundoff snapped at the sampled endpoints",
            "axis_ppm_min": float(ascending_ppm[0]), "axis_ppm_max": float(ascending_ppm[-1]),
            "point_spacing_hz": spacing_hz,
            "quality_status": "requires_phase_baseline_and_assignment_review"}


def write_tables(result: dict, out: Path):
    for name, rows, fields in [
        ("peaks", result["peaks"], ["ppm", "height", "prominence", "method"]),
        ("integrals", result["integrals"], ["label", "from", "to", "role", "protons", "raw_area_intensity_ppm", "normalized_protons", "assignment", "evidence"]),
    ]:
        with (out / f"{name}.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fields, extrasaction="ignore"); w.writeheader(); w.writerows(rows)


def run(source: Path, out: Path, *, solvent: str | None = None, candidates: list[str] | None = None,
        regions: list | None = None, normalize: str | None = None, reference: dict | None = None,
        experiment: str | None = None, baseline: bool = True) -> dict:
    if source.is_symlink():
        raise ValueError("Input cannot be a symbolic link")
    source, out = source.resolve(), out.resolve()
    if not source.exists() or source.is_symlink():
        raise ValueError("Input must be an existing regular archive or dataset directory")
    if source == out or source in out.parents:
        raise ValueError("Output must be outside the source dataset")
    before = hash_tree(source)
    if source.is_file() and source.suffix.lower() == ".zip":
        extraction = extract_archive(source, out / "input")
    elif source.is_dir():
        # hash_tree rejects links before copy; do not follow external dataset entries.
        shutil.copytree(source, out / "input")
        extraction = None
    else:
        raise ValueError("Supply the complete raw dataset directory or ZIP, not an isolated FID")
    metadata = inspect_bruker(out / "input")
    experiments = metadata["experiments"]
    if experiment:
        experiments = [e for e in experiments if e["path"] == experiment]
    if len(experiments) != 1:
        raise ValueError("Select one experiment with --experiment using an exact path from nmr inspect")
    exp = experiments[0]
    if exp["status"] != "raw_1d":
        raise ValueError("Unsupported or incomplete acquisition: " + json.dumps(exp["issues"]))
    conflicts = metadata_conflicts({**metadata, "experiments": [exp]}, solvent=solvent)
    if conflicts:
        raise ValueError("Solvent conflicts with acquisition metadata: " + json.dumps(conflicts))
    solvent_metadata = {"recorded": exp.get("solvent"), "supplied": solvent,
                        "effective": solvent or exp.get("solvent"),
                        "source": "user" if solvent else "acquisition"}
    regions = validate_regions(regions or [], exp["nucleus"])
    if reference:
        for key in ("observed", "target"):
            value = reference.get(key)
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError("Reference observed/target must be finite ppm values")
        if not reference.get("reason"):
            raise ValueError("Reference needs an observed-signal identification and source reason")
    candidate_info = []
    for i, smiles in enumerate(candidates or []):
        p = out / f"candidate-{i+1}"; p.mkdir()
        candidate_info.append(prepare_structure(smiles, p, title=f"Candidate {i+1}; stereochemistry as supplied"))
    cfg = {"input": str(out / "input" / exp["path"] / "fid"), "out": str(out),
           "nucleus": exp["nucleus"], "baseline": baseline, "regions": regions,
           "reference": reference, "title": source.stem,
           "note": "Measured data; candidate compatibility requires reviewed evidence."}
    (out / "request.json").write_text(json.dumps({"source": str(source), "config": cfg,
                                                 "candidates": candidate_info, "normalize": normalize,
                                                 "solvent_metadata": solvent_metadata}, indent=2))
    script = out / "job.qs"
    script.write_text((SCRIPTS / "mnova.qs").read_text().replace("CONFIG_JSON", json.dumps(cfg, ensure_ascii=True)))
    mnova_run(script, out)
    native = read_json(out / "native-result.json")
    if native.get("status") != "processed_requires_review":
        raise ValueError("Mnova script failed: " + str(native.get("error", native.get("status"))))
    for name in ("workup.mnova", "spectrum.pdf", "series.json"):
        if not (out / name).is_file() or (out / name).stat().st_size == 0:
            raise ValueError(f"Native save did not produce {name}")
    from .verification import verify_project
    readback_dir = out / "readback"
    readback_dir.mkdir()
    readback = verify_project(out / "workup.mnova", out / "series.json", readback_dir)
    data = measurements(read_json(out / "series.json"), regions, normalize)
    (out / "measurements.json").write_text(json.dumps(data, indent=2))
    write_tables(data, out)
    after = hash_tree(source)
    if before != after:
        raise ValueError("Source changed during processing; preserve both states and investigate")
    result = {"status": "processed_requires_review", "source_preserved": True,
              "source_manifest": before, "metadata": metadata, "experiment": exp,
              "app": app_info(MNOVA), "extraction": extraction,
              "candidates": candidate_info, "reference": reference,
              "solvent_metadata": solvent_metadata,
              "normalization": normalize, "missing_companion": metadata["missing_companion"],
              "native_readback": readback,
              "scientific_validation": "Numerical preservation verified; phase, baseline, referencing and chemical interpretation require review for this sample"}
    (out / "manifest.json").write_text(json.dumps(result, indent=2))
    return result
