"""Native readback checks that do not reprocess or change measured spectra."""
import hashlib
import json
from pathlib import Path
import numpy as np
from .json_input import read_json
from .mnova import SPECTRUM_NUCLEI, spectrum_axis, spectrum_values
from .native import SCRIPTS, mnova_run


def compare_series(expected: dict, actual: dict) -> dict:
    keys = ("nucleus", "frequency_mhz", "x_start_ppm", "x_step_ppm")
    for series in (expected, actual):
        if not isinstance(series, dict) or any(series.get(key) is None for key in (*keys, "values")):
            raise ValueError("Readback requires nucleus, frequency, both ppm axis fields, and values")
        nucleus = series["nucleus"]
        if not isinstance(nucleus, str) or nucleus not in SPECTRUM_NUCLEI:
            raise ValueError("Readback requires a 1H or 13C nucleus")
    e, a = spectrum_values(expected["values"]), spectrum_values(actual["values"])
    spectrum_axis(expected, len(e))
    spectrum_axis(actual, len(a))
    mismatches = {k: {"expected": expected[k], "actual": actual[k]}
                  for k in keys if expected[k] != actual[k]}
    overlap = min(len(e), len(a))
    differences = e[:overlap] != a[:overlap]
    first = int(differences.argmax()) if differences.any() else None
    maximum, overflow = None, False
    if len(e) != len(a):
        if first is None:
            first = overlap
    else:
        with np.errstate(over="ignore"):
            maximum = float(np.max(np.abs(e-a)))
        if not np.isfinite(maximum):
            maximum, overflow = None, True
    equal = first is None
    return {"matches": not mismatches and equal, "metadata_mismatches": mismatches,
            "values_identical": equal, "expected_points": len(e), "actual_points": len(a),
            "first_difference_index": first, "max_absolute_difference": maximum,
            "difference_overflow": overflow}


def compare_files(expected: Path, actual: Path) -> dict:
    """Compare distinct saved series files without invoking either native application."""
    if not expected.is_file() or not actual.is_file():
        raise ValueError("Comparison requires two saved series files")
    if expected.samefile(actual):
        raise ValueError("Expected and actual must be distinct files")
    return compare_series(read_json(expected), read_json(actual))


def verify_project(project: Path, expected_series: Path, out: Path) -> dict:
    before = hashlib.sha256(project.read_bytes()).hexdigest()
    cfg = {"input": str(project.resolve()), "out": str(out.resolve())}
    script = out / "job.qs"
    script.write_text((SCRIPTS / "saved-spectrum.qs").read_text().replace("CONFIG_JSON", json.dumps(cfg)))
    mnova_run(script, out)
    native = read_json(out / "native-result.json")
    if native.get("status") != "readback_complete":
        raise ValueError("Native project readback failed: " + str(native.get("error", native)))
    result = compare_files(expected_series, out / "series.json")
    result["native"] = native
    result["project_unchanged"] = before == hashlib.sha256(project.read_bytes()).hexdigest()
    (out / "verification.json").write_text(json.dumps(result, indent=2))
    if not result["matches"] or not result["project_unchanged"]:
        raise ValueError("Saved spectrum failed preservation verification; inspect verification.json")
    return result
