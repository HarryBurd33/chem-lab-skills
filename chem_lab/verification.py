"""Native readback checks that do not reprocess or change measured spectra."""
import hashlib
import json
from pathlib import Path
import numpy as np
from .native import SCRIPTS, mnova_run


def compare_series(expected: dict, actual: dict) -> dict:
    keys = ("nucleus", "frequency_mhz", "x_start_ppm", "x_step_ppm")
    mismatches = {k: {"expected": expected.get(k), "actual": actual.get(k)}
                  for k in keys if expected.get(k) != actual.get(k)}
    e, a = np.asarray(expected["values"], dtype=float), np.asarray(actual["values"], dtype=float)
    if e.ndim != 1 or a.ndim != 1 or not np.all(np.isfinite(e)) or not np.all(np.isfinite(a)):
        raise ValueError("Readback contains invalid spectrum values")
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
