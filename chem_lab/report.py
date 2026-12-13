"""Assemble reviewed analysis without reprocessing the saved spectrum."""

from __future__ import annotations

from bisect import bisect_left
import csv
from html import escape
import json
import math
from pathlib import Path
import re
import shutil
import textwrap

from rdkit import Chem
from scipy.signal import find_peaks

from .data import hash_tree
from .json_input import read_json
from .mnova import measurements, validate_regions, write_tables
from .native import SCRIPTS, mnova_run
from .structures import validate_roundtrip
from .verification import verify_project


_CONCLUSIONS = {"consistent": "support", "contradicted": "contradictions", "inconclusive": "limitations"}
_QUALITY_FIELDS = ("phase", "baseline", "referencing")
_ANALYSIS_FIELDS = {
    "summary", "quality_review", "candidate_assessments", "regions", "normalize", "unassigned",
    "references", "multiplets",
}


def _object(value: object, fields: set[str], name: str) -> dict:
    if not isinstance(value, dict) or value.keys() - fields:
        raise ValueError(f"{name} must be an object with fields from {', '.join(sorted(fields))}")
    return value


def _text(value: object, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be nonempty text")
    if any((ord(char) < 32 and char not in "\t\n\r") or 0xD800 <= ord(char) <= 0xDFFF for char in value):
        raise ValueError(f"{name} contains an unsupported text character")
    return value


def _text_list(value: object, name: str) -> list[str]:
    if not isinstance(value, list):
        raise ValueError(f"{name} must be a list of strings")
    return [_text(item, name) for item in value]


def _candidate_id(value: object, count: int, name: str) -> int:
    if type(value) is not int or not 1 <= value <= count:
        raise ValueError(f"{name} must identify an existing 1-based candidate")
    return value


def _candidate_reviews(value: object, count: int, quality: dict) -> list[dict]:
    if not isinstance(value, list):
        raise ValueError("candidate_assessments must be an array")
    seen = set()
    reviews = []
    for entry in value:
        assessment = _object(entry, {"candidate", "conclusion", "support", "contradictions", "limitations"}, "Candidate assessment")
        candidate = _candidate_id(assessment.get("candidate"), count, "Candidate assessment ID")
        if candidate in seen:
            raise ValueError(f"Candidate {candidate} has more than one assessment")
        seen.add(candidate)
        conclusion = _text(assessment.get("conclusion"), f"Candidate {candidate} conclusion")
        if conclusion not in _CONCLUSIONS:
            raise ValueError(f"Invalid conclusion for candidate {candidate}: {conclusion}")
        evidence = {
            key: _text_list(assessment.get(key), f"Candidate {candidate} {key}")
            for key in _CONCLUSIONS.values()
        }
        required = _CONCLUSIONS[conclusion]
        if not evidence[required]:
            raise ValueError(f"Candidate {candidate} needs {required} for a {conclusion} conclusion")
        if conclusion == "consistent":
            if "needs_review" in quality.values():
                raise ValueError(f"Candidate {candidate} cannot be marked consistent while spectrum quality needs review")
            if evidence["contradictions"]:
                raise ValueError(f"Candidate {candidate} cannot be marked consistent with unresolved contradictions")
        reviews.append({"candidate": candidate, "conclusion": conclusion, **evidence})
    if len(seen) != count:
        raise ValueError("Supply exactly one assessment for every existing candidate")
    return sorted(reviews, key=lambda review: review["candidate"])


def _reviewed_regions(value: object, nucleus: str, candidates: list[dict]) -> list[dict]:
    regions = validate_regions(value, nucleus)
    for region in regions:
        label = region["label"]
        _object(
            region, {"label", "from", "to", "role", "protons", "assignment", "evidence", "candidate", "atoms"},
            f"Region {label}",
        )
        _text(label, "Region label")
        for field in ("assignment", "evidence"):
            if field in region:
                _text(region[field], f"Region {label} {field}")
        if "candidate" in region:
            _candidate_id(region["candidate"], len(candidates), f"Region {label} candidate")
        if "atoms" in region:
            candidate = _candidate_id(region.get("candidate"), len(candidates), f"Region {label} atom mapping candidate")
            atom_count = candidates[candidate - 1]["atom_count"]
            atoms = region["atoms"]
            if not isinstance(atoms, list) or not atoms or any(
                type(atom) is not int or not 1 <= atom <= atom_count for atom in atoms
            ) or len(set(atoms)) != len(atoms):
                raise ValueError(f"Region {label} atoms must be unique 1-based atom IDs in candidate {candidate}")
    return regions


def _peak_ppm(value: object, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"Multiplet {label} peak_ppm must contain finite numbers")
    try:
        ppm = float(value)
    except OverflowError as error:
        raise ValueError(f"Multiplet {label} peak_ppm must contain finite numbers") from error
    if not math.isfinite(ppm):
        raise ValueError(f"Multiplet {label} peak_ppm must contain finite numbers")
    return ppm


def _multiplets(value: object, regions: list[dict], series: dict) -> list[dict]:
    if not isinstance(value, list):
        raise ValueError("multiplets must be an array")
    if not value:
        return []
    by_label = {row["label"]: row for row in regions}
    start, step = float(series["x_start_ppm"]), float(series["x_step_ppm"])
    frequency = float(series["frequency_mhz"])
    peak_indices, _ = find_peaks(series["values"])
    local_maxima = sorted(float(start + index * step) for index in peak_indices)
    # Tiny absolute tolerance compensates for the last rounding bit of an axis
    # computed from the same reported origin and sample interval.
    one_point = abs(step)
    seen = set()
    rows = []
    for item in value:
        spec = _object(item, {"label", "region", "multiplicity", "peak_ppm", "evidence"}, "Multiplet")
        label = _text(spec.get("label"), "Multiplet label")
        if label in seen:
            raise ValueError(f"Duplicate multiplet label: {label}")
        seen.add(label)
        region = _text(spec.get("region"), f"Multiplet {label} region")
        if region not in by_label:
            raise ValueError(f"Multiplet {label} references unknown region {region}")
        lower, upper = sorted((by_label[region]["from"], by_label[region]["to"]))
        multiplicity = _text(spec.get("multiplicity"), f"Multiplet {label} multiplicity")
        evidence = _text(spec.get("evidence"), f"Multiplet {label} evidence")
        peaks = spec.get("peak_ppm")
        if not isinstance(peaks, list):
            raise ValueError(f"Multiplet {label} peak_ppm must be an array")
        picked = sorted(_peak_ppm(peak, label) for peak in peaks)
        matched = set()
        for peak in picked:
            if not lower <= peak <= upper:
                raise ValueError(f"Multiplet {label} line at {peak:g} ppm lies outside region {region}")
            index = bisect_left(local_maxima, peak)
            options = [point for point in local_maxima[max(0, index - 1):index + 1] if lower <= point <= upper]
            if not options:
                raise ValueError(f"Multiplet {label} has no local maximum at {peak:g} ppm")
            nearest = min(options, key=lambda point: abs(point - peak))
            delta = abs(nearest - peak)
            if delta > one_point and not math.isclose(delta, one_point, rel_tol=1e-10):
                raise ValueError(f"Multiplet {label} has no local maximum within one point at {peak:g} ppm")
            if nearest in matched:
                raise ValueError(f"Multiplet {label} lists the same measured line more than once")
            matched.add(nearest)
        separations = [(right - left) * frequency for left, right in zip(picked, picked[1:])]
        if not all(math.isfinite(spacing) and spacing > 0 for spacing in separations):
            raise ValueError(f"Multiplet {label} line separations must be positive and finite")
        rows.append({
            "label": label, "region": region, "multiplicity": multiplicity,
            "peak_ppm": picked, "line_separations_hz": separations, "evidence": evidence,
        })
    return rows


def _load(path: Path) -> dict:
    try:
        value = read_json(path)
    except (OSError, ValueError) as error:
        raise ValueError(f"Cannot read {path.name} from {path.parent}: {error}") from error
    if not isinstance(value, dict):
        raise ValueError(f"{path.name} must contain a JSON object")
    return value


def _read_candidates(job: Path, request: dict, manifest: dict) -> list[dict]:
    candidates = request.get("candidates")
    if not isinstance(candidates, list) or candidates != manifest.get("candidates"):
        raise ValueError("Job request and manifest disagree on the original candidate list")
    result = []
    for index, candidate in enumerate(candidates, start=1):
        if not isinstance(candidate, dict):
            raise ValueError(f"Invalid record for candidate {index}")
        path = job / f"candidate-{index}" / "input.mol"
        smiles = _text(candidate.get("smiles"), f"Candidate {index} SMILES")
        atom_count = candidate.get("atom_count")
        graph = validate_roundtrip(smiles, path)
        if (
            not graph["matches"] or type(atom_count) is not int
            or atom_count != graph["actual"]["atom_count"]
            or candidate.get("canonical_smiles") != graph["actual"]["canonical_smiles"]
        ):
            raise ValueError(f"Saved molecule disagrees with the original record for candidate {index}")
        result.append({"candidate": index, "atom_count": atom_count, "path": path, "smiles": smiles})
    return result


def _numbered_graph(path: Path) -> str:
    mol = Chem.MolFromMolFile(str(path), sanitize=True, removeHs=True, strictParsing=True)
    if mol is None:
        raise ValueError(f"Cannot read the numbered candidate graph: {path}")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(atom.GetIdx() + 1)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def _verify_native_candidates(candidates: list[dict], native: dict, out: Path) -> list[dict]:
    exports = native.get("candidates")
    if not isinstance(exports, list) or len(exports) != len(candidates):
        raise ValueError("Mnova did not export every numbered candidate")
    checked = []
    for expected, exported in zip(candidates, exports):
        identifier = expected["candidate"]
        atom_count = expected["atom_count"]
        numbers = [str(number) for number in range(1, atom_count + 1)]
        if (
            not isinstance(exported, dict) or type(exported.get("candidate")) is not int
            or exported["candidate"] != identifier or type(exported.get("atom_count")) is not int
            or exported["atom_count"] != atom_count or exported.get("numbers") != numbers
        ):
            raise ValueError(f"Mnova candidate {identifier} did not preserve its numbered atom list")
        export_path = out / f"candidate-{identifier}-mnova.mol"
        if not validate_roundtrip(expected["smiles"], export_path)["matches"]:
            raise ValueError(f"Mnova candidate {identifier} changed molecular identity")
        if _numbered_graph(expected["path"]) != _numbered_graph(export_path):
            raise ValueError(f"Mnova candidate {identifier} changed graph atom numbering")
        checked.append({"candidate": identifier, "atom_count": atom_count, "molfile": str(export_path)})
    return checked


def _sections(
    analysis: dict, experiment: dict, series: dict, manifest: dict, request: dict, data: dict, candidates: list[dict],
) -> list[tuple[str, list[str]]]:
    solvent = experiment.get("solvent") or "unrecorded"
    acquisition = [
        f"{series['nucleus']} at {series['frequency_mhz']:.9g} MHz. Recorded solvent {solvent}.",
        f"Experiment {experiment.get('path', 'unrecorded')}. Sample spacing {data['point_spacing_hz']:.6g} Hz.",
    ]
    reference = manifest.get("reference")
    if reference:
        acquisition.append(
            f"Reference shifted from {reference['observed']:g} to {reference['target']:g} ppm. {reference['reason']}"
        )
    else:
        acquisition.append("Original processing job recorded no explicit shift correction.")
    quality = [f"{key.title()} {value.replace('_', ' ')}" for key, value in analysis["quality_review"].items()]
    provenance = [
        "Conclusions, assignments and selected lines are supplied in the reviewed analysis.",
        "Areas and line separations use the saved measured series from the original workup.",
    ]
    source_manifest = manifest.get("source_manifest", {})
    if source_manifest.get("sha256"):
        provenance.append(f"Original acquisition checksum {source_manifest['sha256']}.")
    app = manifest.get("app", {})
    if app.get("version"):
        provenance.append(f"Original Mnova version {app['version']}.")
    config = request.get("config", {})
    if isinstance(config.get("baseline"), bool):
        status = "requested" if config["baseline"] else "omitted"
        provenance.append(f"Baseline correction {status} in the original processing job.")
    sections = [
        ("Summary", [analysis["summary"]]), ("Acquisition", acquisition),
        ("Processing provenance", provenance), ("Quality review", quality),
    ]
    for review, candidate in zip(analysis["candidate_assessments"], candidates):
        contents = [f"Supplied SMILES {candidate['smiles']}.", f"Conclusion {review['conclusion']}."]
        for key in ("support", "contradictions", "limitations"):
            contents.extend(f"{key.title()} — {item}" for item in review[key])
        sections.append((f"Candidate {candidate['candidate']}", contents))
    integrals = []
    if data["normalization_region"] is not None:
        integrals.append(f"Proton normalization uses {data['normalization_region']}.")
    for row in data["integrals"]:
        description = f"{row['label']} ({row.get('role', 'unassigned')}, {row['from']:g} to {row['to']:g} ppm), signed area {row['raw_area_intensity_ppm']:.7g} intensity·ppm."
        if row["normalized_protons"] is not None:
            description += f" Normalized area {row['normalized_protons']:.5g} H."
        if "assignment" in row:
            description += f" Assignment {row['assignment']}."
        if "candidate" in row:
            description += f" Candidate {row['candidate']}."
        if "atoms" in row:
            description += f" MOL atom IDs {', '.join(map(str, row['atoms']))}."
        if "evidence" in row:
            description += f" {row['evidence']}"
        integrals.append(description)
    sections.append(("Integration and assignments", integrals or ["No reviewed integration regions supplied."]))
    if analysis["multiplets"]:
        lines = []
        for row in analysis["multiplets"]:
            spacings = ", ".join(f"{spacing:.5g}" for spacing in row["line_separations_hz"])
            observed = f"Adjacent selected-line separations {spacings} Hz." if spacings else "No line separations reported."
            lines.append(f"{row['label']} ({row['region']}), {row['multiplicity']}. {observed} {row['evidence']}")
        sections.append(("Reviewed multiplets", lines))
    for key, title in (("unassigned", "Unassigned observations"), ("references", "References")):
        if analysis[key]:
            sections.append((title, analysis[key]))
    return sections


def _html_pages(sections: list[tuple[str, list[str]]]) -> list[str]:
    pages = []
    page = []
    char_count = 0

    def flush():
        if page:
            pages.append('<div style="font-family:Helvetica; font-size:10pt;">' + "\n".join(page) + "</div>")
            page.clear()

    for title, contents in sections:
        lines = [line for text in contents for line in textwrap.wrap(text, width=92)]
        heading = title
        for index, line in enumerate(lines):
            if len(page) + 1 + bool(heading) > 24 or char_count + len(heading) + len(line) > 1600:
                flush()
                char_count = 0
                heading = title + " (continued)" if index else title
            if heading:
                page.append(f'<p style="margin:0;"><b>{escape(heading)}</b></p>')
                char_count += len(heading)
                heading = ""
            page.append(f'<p style="margin:0;">{escape(line)}</p>')
            char_count += len(line)
    flush()
    return pages


def _write_csv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: json.dumps(value) if isinstance(value, list) else value for key, value in row.items()})


def _write_json(path: Path, value: dict) -> None:
    with path.open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write("\n")


def _write_review(out: Path, analysis: dict, data: dict, sections: list[tuple[str, list[str]]]) -> None:
    _write_json(out / "analysis.json", analysis)
    _write_json(out / "measurements.json", data)
    write_tables(data, out)
    _write_csv(out / "assignments.csv", ["label", "from", "to", "role", "assignment", "evidence", "candidate", "atoms"], data["integrals"])
    _write_csv(out / "multiplets.csv", ["label", "region", "multiplicity", "peak_ppm", "line_separations_hz", "evidence"], analysis["multiplets"])
    with (out / "report.md").open("x", encoding="utf-8") as stream:
        stream.write("# Reviewed NMR workup\n")
        for title, contents in sections:
            stream.write(f"\n## {title}\n\n")
            for text in contents:
                plain = re.sub(r"([\\`*_\[\]])", r"\\\1", escape(text, quote=False))
                stream.write(plain + "\n\n")


def report(job: Path, analysis: dict, out: Path) -> dict:
    """Save an annotated copy of a completed workup and verify spectrum readback."""
    if Path(out).is_symlink():
        raise ValueError("Report output cannot be a symbolic link")
    job, out = Path(job).resolve(), Path(out).resolve()
    if not job.is_dir():
        raise ValueError(f"Workup job is missing: {job}")
    if job == out or job in out.parents or out in job.parents:
        raise ValueError("Use a separate report directory outside the original workup")
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError("Report output must be a new or empty directory")
    before = hash_tree(job)
    request = _load(job / "request.json")
    manifest = _load(job / "manifest.json")
    series_path = job / "series.json"
    series = _load(series_path)
    project = job / "workup.mnova"
    if manifest.get("status") != "processed_requires_review" or not project.is_file() or not project.stat().st_size:
        raise ValueError("Report requires a completed workup with a saved Mnova project")
    experiment = manifest.get("experiment")
    if not isinstance(experiment, dict) or experiment.get("nucleus") != series.get("nucleus"):
        raise ValueError("Saved spectrum nucleus disagrees with the workup manifest")
    candidates = _read_candidates(job, request, manifest)
    analysis = _object(analysis, _ANALYSIS_FIELDS, "Analysis")
    summary = _text(analysis.get("summary"), "Analysis summary")
    quality = _object(analysis.get("quality_review"), set(_QUALITY_FIELDS), "Quality review")
    if any(quality.get(field) not in ("acceptable", "needs_review") for field in _QUALITY_FIELDS):
        raise ValueError("Review phase, baseline, and referencing as acceptable or needs_review")
    quality = {field: quality[field] for field in _QUALITY_FIELDS}
    reviews = _candidate_reviews(analysis.get("candidate_assessments"), len(candidates), quality)
    regions = _reviewed_regions(analysis.get("regions", []), series["nucleus"], candidates)
    normalize = analysis.get("normalize")
    data = measurements(series, regions, normalize)
    reviewed = {
        "summary": summary, "quality_review": quality, "candidate_assessments": reviews,
        "regions": regions, "normalize": normalize, "unassigned": _text_list(analysis.get("unassigned", []), "Unassigned observations"),
        "references": _text_list(analysis.get("references", []), "References"),
        "multiplets": _multiplets(analysis.get("multiplets", []), regions, series),
    }
    sections = _sections(reviewed, experiment, series, manifest, request, data, candidates)
    if manifest.get("solvent_metadata"):
        solvents = manifest["solvent_metadata"]
        sections.insert(1, ("Solvent provenance", [
            f"Recorded solvent: {solvents.get('recorded') or 'unrecorded'}. "
            f"Supplied solvent: {solvents.get('supplied') or 'not supplied'}. "
            f"Interpretation solvent: {solvents.get('effective') or 'unknown'}."
        ]))
    pages = _html_pages(sections)

    out.mkdir(parents=True, exist_ok=True)
    try:
        _write_review(out, reviewed, data, sections)
        native_candidates = []
        for candidate in candidates:
            index = candidate["candidate"]
            copy = out / f"candidate-{index}.mol"
            from .numbering import numbered_structure
            numbered_structure(candidate["smiles"], candidate["path"], out / f"candidate-{index}-chemdraw")
            shutil.copyfile(candidate["path"], copy)
            numbered = sorted({
                atom for region in regions if region.get("candidate") == index for atom in region.get("atoms", [])
            })
            native_candidates.append({
                "candidate": index, "path": str(copy), "atom_count": candidate["atom_count"], "numbered_atoms": numbered,
            })
        input_copy = out / "input-workup.mnova"
        shutil.copyfile(project, input_copy)
        config = {
            "input": str(input_copy), "out": str(out), "regions": regions, "normalize": normalize,
            "candidates": native_candidates, "report_pages": pages,
        }
        script = out / "report-job.qs"
        with script.open("x", encoding="utf-8") as stream:
            stream.write((SCRIPTS / "report.qs").read_text(encoding="utf-8").replace("CONFIG_JSON", json.dumps(config)))
        mnova_run(script, out)
        native = _load(out / "native-result.json")
        if native.get("status") != "annotated_requires_visual_review":
            raise ValueError("Mnova annotation failed: " + str(native.get("error", native.get("status"))))
        annotated, pdf = out / "annotated.mnova", out / "annotated.pdf"
        for path in (annotated, pdf):
            if not path.is_file() or not path.stat().st_size:
                raise ValueError(f"Native annotation did not save {path.name}")
        candidate_checks = _verify_native_candidates(candidates, native, out)
        verification_dir = out / "readback"
        verification_dir.mkdir()
        verification = verify_project(annotated, series_path, verification_dir)
        if verification.get("matches") is not True or verification.get("project_unchanged") is not True:
            raise ValueError("Annotated project did not pass strict spectrum preservation verification")
        if verification.get("native", {}).get("molecule_count") != len(candidates):
            raise ValueError("Reopened native project has an unexpected number of editable molecules")
        reopened_candidates = _verify_native_candidates(candidates, verification["native"], verification_dir)
        page_count = native.get("page_count")
        if (
            type(page_count) is not int or page_count < 1 + len(pages) + len(candidates)
            or verification["native"].get("page_count") != page_count
        ):
            raise ValueError("Reopened native project did not preserve the report pages")
    finally:
        if hash_tree(job) != before:
            raise ValueError("Original workup changed while producing its report")

    result = {
        "status": "annotated_requires_visual_review",
        "analysis_status": "partial" if not regions or "needs_review" in quality.values() else "reviewed",
        "original_job": str(job), "original_job_sha256": before["sha256"], "original_job_unchanged": True,
        "native": native, "verification": verification, "candidate_graph_checks": candidate_checks,
        "candidate_count": len(candidates), "region_count": len(regions), "multiplet_count": len(reviewed["multiplets"]),
        "artifacts": {
            "project": str(annotated), "pdf": str(pdf), "report": str(out / "report.md"),
            "analysis": str(out / "analysis.json"), "measurements": str(out / "measurements.json"),
            "integrals": str(out / "integrals.csv"), "assignments": str(out / "assignments.csv"),
            "peaks": str(out / "peaks.csv"), "multiplets": str(out / "multiplets.csv"),
        },
    }
    _write_json(out / "manifest.json", result)
    return result
