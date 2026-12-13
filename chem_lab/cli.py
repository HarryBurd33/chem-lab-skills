"""User-facing command entry points; callers get JSON and a nonzero failure status."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import tempfile
import xml.etree.ElementTree as ET

from . import __version__
from . import data, native, structures, tlc
from .json_input import read_json


def _job_source(path: str, *, allow_archive: bool) -> Path:
    source = Path(path).expanduser()
    if source.is_symlink():
        raise ValueError(f"Input must not be a symbolic link: {source}")
    if source.is_dir() or (allow_archive and source.is_file() and source.suffix.lower() == ".zip"):
        return source.resolve(strict=True)
    expected = "a complete dataset directory or ZIP" if allow_archive else "an existing workup directory"
    raise ValueError(f"Input must be {expected}: {source}")


def new_job(path: str, *, source: Path | None = None) -> Path:
    requested = Path(path).expanduser()
    if requested.is_symlink():
        raise ValueError(f"Output must not be a symbolic link: {requested}")
    out = requested.resolve()
    if source is not None and (
        out == source or out in source.parents
        or any(parent.exists() and parent.samefile(source) for parent in out.parents)
    ):
        raise ValueError("Choose a separate output directory outside the source.")
    if out.exists():
        raise ValueError("Output already exists. Choose a new job directory; originals are never overwritten.")
    out.mkdir(parents=True)
    return out


def inspect_source(path: str) -> dict:
    source = Path(path).expanduser().resolve()
    if source.is_file() and source.suffix.lower() == ".zip":
        with tempfile.TemporaryDirectory(prefix="chem-lab-inspect-") as temp:
            archive = data.extract_archive(source, Path(temp) / "input")
            result = data.inspect_bruker(Path(temp) / "input")
            result["root"] = str(source)
            result["archive_sha256"] = archive["source_sha256"]
            return result
    return data.inspect_bruker(source)


def draw(smiles: str, out: Path, title: str = "") -> dict:
    result = structures.prepare(smiles, out, title)
    result["native"] = native.chemdraw_roundtrip(Path(result["input_mol"]), out, True)
    result["graph_check"] = structures.validate_roundtrip(smiles, out / "reopened.mol")
    if not result["graph_check"]["matches"]:
        raise ValueError("Reopened molecule differs from intended graph; inspect outputs before use")
    result["status"] = "native_roundtrip_verified_visual_review_required"
    (out / "manifest.json").write_text(json.dumps(result, indent=2))
    return result


def plate(spec: dict, out: Path) -> dict:
    result = tlc.prepare(spec, out)
    result["native"] = native.chemdraw_roundtrip(Path(result["input_cdxml"]), out, False)
    expected = ET.parse(result["input_cdxml"]).findall(".//tlclane")
    actual = ET.parse(out / "reopened.cdxml").findall(".//tlclane")
    if len(expected) != len(actual):
        raise ValueError("Native TLC lane count changed")
    for e, a in zip(expected, actual):
        es, ac = e.findall("tlcspot"), a.findall("tlcspot")
        if len(es) != len(ac):
            raise ValueError("Native TLC spot count changed")
        for x, y in zip(es, ac):
            for key, default in [("Rf", "0"), ("Width", "0"), ("Height", "0"), ("Tail", "0"), ("CurveType", "0")]:
                if abs(float(x.get(key, default)) - float(y.get(key, default))) > 1e-6:
                    raise ValueError("Native TLC spot geometry/style changed: " + key)
            if x.get("ShowRf", "no") != y.get("ShowRf", "no"):
                raise ValueError("Native TLC Rf visibility changed")
    result["status"] = "native_roundtrip_verified_visual_review_required"
    (out / "manifest.json").write_text(json.dumps(result, indent=2))
    return result


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="chem-lab", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    commands = p.add_subparsers(dest="command", required=True)
    commands.add_parser("doctor", help="Read installed app and Python dependency versions; no license assumptions")
    d = commands.add_parser("draw", help="Verified SMILES to native ChemDraw files")
    d.add_argument("--smiles", required=True); d.add_argument("--out", required=True); d.add_argument("--title", default="")
    t = commands.add_parser("tlc", help="Reviewed JSON observations to an editable native TLC plate")
    t.add_argument("--input", required=True); t.add_argument("--out", required=True)
    n = commands.add_parser("nmr").add_subparsers(dest="nmr_command", required=True)
    i = n.add_parser("inspect"); i.add_argument("input")
    compare = n.add_parser("compare", help="Compare two saved series JSON files offline")
    compare.add_argument("--expected", required=True)
    compare.add_argument("--actual", required=True)
    r = n.add_parser("run", help="Process one raw 1D Bruker experiment in an isolated Mnova job")
    r.add_argument("--input", required=True); r.add_argument("--out", required=True)
    r.add_argument("--solvent"); r.add_argument("--candidate", action="append", default=[], help="Candidate SMILES; repeat for alternatives")
    r.add_argument("--experiment"); r.add_argument("--regions", help="JSON region list; use after reviewing spectrum")
    r.add_argument("--normalize", help="Region label whose explicit proton count defines scaling")
    r.add_argument("--reference", help="JSON {observed,target,reason}; no guessed solvent referencing")
    r.add_argument("--no-baseline", action="store_true")
    a = n.add_parser("report", help="Annotate a saved workup with reviewed analysis, without reprocessing")
    a.add_argument("--job", required=True); a.add_argument("--analysis", required=True); a.add_argument("--out", required=True)
    return p


def main():
    args = parser().parse_args(); out = None
    try:
        if args.command == "doctor":
            import rdkit, numpy, scipy
            result = {"toolkit": __version__, "python": sys.version.split()[0],
                      "rdkit": rdkit.__version__, "numpy": numpy.__version__, "scipy": scipy.__version__,
                      "chemdraw": native.app_info(native.CHEMDRAW), "mnova": native.app_info(native.MNOVA),
                      "tested": {"chemdraw": "23.1.2.7", "mnova": "15.0.0.34764"}}
        elif args.command == "draw":
            out = new_job(args.out); result = draw(args.smiles, out, args.title)
        elif args.command == "tlc":
            spec = read_json(Path(args.input)); out = new_job(args.out); result = plate(spec, out)
        elif args.nmr_command == "inspect":
            result = inspect_source(args.input)
        elif args.nmr_command == "compare":
            from .verification import compare_files
            result = compare_files(Path(args.expected), Path(args.actual))
            print(json.dumps(result, indent=2, allow_nan=False))
            if not result["matches"]:
                raise SystemExit(1)
            return
        elif args.nmr_command == "report":
            from .report import report
            source = _job_source(args.job, allow_archive=False)
            analysis = read_json(Path(args.analysis))
            out = new_job(args.out, source=source)
            result = report(source, analysis, out)
        else:
            from .mnova import run
            source = _job_source(args.input, allow_archive=True)
            regions = read_json(Path(args.regions)) if args.regions else []
            reference = read_json(Path(args.reference)) if args.reference else None
            out = new_job(args.out, source=source)
            result = run(source, out, solvent=args.solvent, candidates=args.candidate,
                         regions=regions, normalize=args.normalize, reference=reference,
                         experiment=args.experiment, baseline=not args.no_baseline)
        print(json.dumps(result, indent=2, ensure_ascii=False))
    except (ValueError, OSError, KeyError, TypeError, ImportError) as e:
        error = {"status": "failed", "error": str(e), "job": str(out) if out else None}
        if out and out.is_dir():
            (out / "failure.json").write_text(json.dumps(error, indent=2))
        print(json.dumps(error), file=sys.stderr)
        raise SystemExit(2)
