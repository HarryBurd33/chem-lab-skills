"""Native readback checks that do not reprocess or change measured spectra."""
import hashlib
import json
from pathlib import Path
import numpy as np
from .mnova import SPECTRUM_NUCLEI, spectrum_axis
from .native import SCRIPTS, mnova_run


def compare_series(expected: dict, actual: dict) -> dict:
    keys = ("nucleus", "frequency_mhz", "x_start_ppm", "x_step_ppm")
    for series in (expected, actual):
        if not isinstance(series, dict) or any(series.get(key) is None for key in (*keys, "values")):
            raise ValueError("Readback requires nucleus, frequency, both ppm axis fields, and values")
        nucleus = series["nucleus"]
        if not isinstance(nucleus, str) or nucleus not in SPECTRUM_NUCLEI:
            raise ValueError("Readback requires a 1H or 13C nucleus")
    e, a = np.asarray(expected["values"], dtype=float), np.asarray(actual["values"], dtype=float)
    if not e.size or not a.size or e.ndim != 1 or a.ndim != 1 or not np.all(np.isfinite(e)) or not np.all(np.isfinite(a)):
        raise ValueError("Readback contains invalid spectrum values")
    spectrum_axis(expected, len(e))
    spectrum_axis(actual, len(a))
    mismatches = {k: {"expected": expected[k], "actual": actual[k]}
                  for k in keys if expected[k] != actual[k]}
    equal = np.array_equal(e, a)
    return {"matches": not mismatches and equal, "metadata_mismatches": mismatches,
            "values_identical": equal, "expected_points": len(e), "actual_points": len(a),
            "max_absolute_difference": float(np.max(np.abs(e-a))) if len(e) == len(a) and len(e) else None}


def verify_project(project: Path, expected_series: Path, out: Path) -> dict:
    before = hashlib.sha256(project.read_bytes()).hexdigest()
    cfg = {"input": str(project.resolve()), "out": str(out.resolve())}
    script = out / "job.qs"
    script.write_text((SCRIPTS / "saved-spectrum.qs").read_text().replace("CONFIG_JSON", json.dumps(cfg)))
    mnova_run(script, out)
    native = json.loads((out / "native-result.json").read_text())
    if native.get("status") != "readback_complete":
        raise ValueError("Native project readback failed: " + str(native.get("error", native)))
    result = compare_series(json.loads(expected_series.read_text()), json.loads((out / "series.json").read_text()))
    result["native"] = native
    result["project_unchanged"] = before == hashlib.sha256(project.read_bytes()).hexdigest()
    (out / "verification.json").write_text(json.dumps(result, indent=2))
    if not result["matches"] or not result["project_unchanged"]:
        raise ValueError("Saved spectrum failed preservation verification; inspect verification.json")
    return result
