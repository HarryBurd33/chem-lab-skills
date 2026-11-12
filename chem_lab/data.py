"""Read-only acquisition inspection and bounded, atomic ZIP extraction."""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import stat
import tempfile
import unicodedata
import zipfile
import zlib
from pathlib import Path
from typing import BinaryIO


_CHUNK_SIZE = 1024 * 1024
_MAX_ARCHIVE_BYTES = 2 * 1024**3
_MAX_UNCOMPRESSED_BYTES = 2 * 1024**3
_MAX_MEMBER_BYTES = 512 * 1024**2
_MAX_MEMBERS = 10_000
_MAX_PATH_DEPTH = 64
_MAX_ACQUS_BYTES = 2 * 1024**2
_SUPPORTED_NUCLEI = ("1H", "13C")
_BRUKER_WORD_BYTES = {0: 4, 2: 8}
_REQUIRED_AXIS_FIELDS = ("frequency_mhz", "spectral_width_hz", "points")
_PARAMETER_FIELDS = {
    "NUC1": "nucleus",
    "SOLVENT": "solvent",
    "SFO1": "frequency_mhz",
    "SW_h": "spectral_width_hz",
    "TD": "points",
    "NS": "scans",
    "PARMODE": "parmode",
    "DTYPA": "data_type",
}
_PARAMETER_LINE = re.compile(r"^##\$([^=\s]+)\s*=\s*(.*?)\s*$")


def _sha256(stream: BinaryIO) -> str:
    digest = hashlib.sha256()
    while chunk := stream.read(_CHUNK_SIZE):
        digest.update(chunk)
    return digest.hexdigest()


def _ignored(parts: tuple[str, ...]) -> bool:
    return any(part in {"__MACOSX", ".DS_Store"} for part in parts)


def _zip_parts(info: zipfile.ZipInfo) -> tuple[str, ...]:
    # ZipInfo.filename can truncate at NUL. Check the original spelling.
    name = info.orig_filename
    normalized = name[:-1] if info.is_dir() else name
    parts = tuple(normalized.split("/"))
    if (
        "\\" in name
        or "\0" in name
        or len(parts) > _MAX_PATH_DEPTH
        or any(part in {"", ".", ".."} or ":" in part for part in parts)
    ):
        raise ValueError(f"Unsafe ZIP member path: {name!r}")
    return parts


def _zip_members(
    archive: zipfile.ZipFile,
) -> tuple[list[tuple[zipfile.ZipInfo, tuple[str, ...]]], list[str], int]:
    entries = archive.infolist()
    if len(entries) > _MAX_MEMBERS:
        raise ValueError(f"ZIP contains more than {_MAX_MEMBERS} entries")

    # Include implicit parent directories to reject file/directory collisions.
    paths: dict[tuple[str, ...], tuple[tuple[str, ...], bool, bool]] = {}
    members = []
    skipped = []
    total = 0
    extracted_total = 0
    for info in entries:
        parts = _zip_parts(info)
        if info.flag_bits & 1:
            raise ValueError(f"Encrypted ZIP member: {info.orig_filename!r}")
        mode = stat.S_IFMT(info.external_attr >> 16)
        if mode not in (0, stat.S_IFDIR if info.is_dir() else stat.S_IFREG):
            raise ValueError(f"ZIP member is not a regular file or directory: {info.orig_filename!r}")
        if info.compress_type not in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED):
            raise ValueError(f"Unsupported ZIP compression for {info.orig_filename!r}")
        if info.is_dir() and info.file_size:
            raise ValueError(f"ZIP directory contains data: {info.orig_filename!r}")
        if info.file_size > _MAX_MEMBER_BYTES:
            raise ValueError(f"ZIP member exceeds {_MAX_MEMBER_BYTES} bytes: {info.orig_filename!r}")
        total += info.file_size
        if total > _MAX_UNCOMPRESSED_BYTES:
            raise ValueError(f"ZIP exceeds {_MAX_UNCOMPRESSED_BYTES} uncompressed bytes")
        if _ignored(parts):
            skipped.append(info.orig_filename)
            continue

        for depth in range(1, len(parts) + 1):
            prefix = parts[:depth]
            key = tuple(unicodedata.normalize("NFC", part.casefold()) for part in prefix)
            explicit = depth == len(parts)
            directory = not explicit or info.is_dir()
            previous = paths.get(key)
            if previous is not None:
                previous_path, previous_directory, previous_explicit = previous
                if prefix != previous_path or directory != previous_directory or (explicit and previous_explicit):
                    raise ValueError(f"ZIP path collision: {info.orig_filename!r} and {'/'.join(previous_path)!r}")
                explicit = explicit or previous_explicit
            paths[key] = (prefix, directory, explicit)
        members.append((info, parts))
        extracted_total += info.file_size
    return members, skipped, extracted_total


def _unpack_member(
    archive: zipfile.ZipFile, info: zipfile.ZipInfo, target: Path,
) -> None:
    if info.is_dir():
        target.mkdir(parents=True, exist_ok=True)
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with archive.open(info) as source, target.open("xb") as output:
        while chunk := source.read(_CHUNK_SIZE):
            written += len(chunk)
            if written > info.file_size:
                raise ValueError(f"ZIP member exceeds its declared size: {info.orig_filename!r}")
            output.write(chunk)
    if written != info.file_size:
        raise ValueError(f"ZIP member size mismatch: {info.orig_filename!r}")


def extract_archive(zip_path: str | Path, destination: str | Path) -> dict:
    """Extract a stored/deflated ZIP into a new or empty directory.

    The destination's parent must exist. Rename from private staging commits the
    extracted tree only after all files and the source checksum are verified.
    """
    source_path = Path(zip_path).absolute()
    target_path = Path(destination).absolute()
    try:
        if not target_path.parent.is_dir():
            raise ValueError(f"Destination parent must be an existing directory: {target_path.parent}")
        if os.path.lexists(target_path) and (
            target_path.is_symlink() or not target_path.is_dir() or any(target_path.iterdir())
        ):
            raise ValueError(f"Destination must be a new or empty directory: {target_path}")
        if not source_path.is_file():
            raise ValueError(f"ZIP source is not a regular file: {source_path}")
        with source_path.open("rb") as source:
            if os.fstat(source.fileno()).st_size > _MAX_ARCHIVE_BYTES:
                raise ValueError(f"ZIP archive exceeds {_MAX_ARCHIVE_BYTES} bytes")
            source_sha256 = _sha256(source)
            source.seek(0)
            with zipfile.ZipFile(source) as archive:
                members, skipped, size = _zip_members(archive)
                with tempfile.TemporaryDirectory(prefix=".chem-lab-", dir=target_path.parent) as temp:
                    staging = Path(temp) / "dataset"
                    staging.mkdir(mode=0o700)
                    for info, parts in members:
                        _unpack_member(archive, info, staging.joinpath(*parts))
                    source.seek(0)
                    if _sha256(source) != source_sha256:
                        raise ValueError(f"ZIP source changed during extraction: {source_path}")
                    os.replace(staging, target_path)
    except (OSError, zipfile.BadZipFile, EOFError, RuntimeError, zlib.error) as error:
        raise ValueError(f"Could not extract ZIP {source_path}: {error}") from error
    return {
        "source": str(source_path),
        "source_sha256": source_sha256,
        "destination": str(target_path),
        "files": sorted("/".join(parts) for info, parts in members if not info.is_dir()),
        "skipped": sorted(skipped),
        "uncompressed_bytes": size,
    }


def _raise_walk_error(error: OSError) -> None:
    raise error


def hash_tree(path: str | Path) -> dict:
    """Return content hashes and a location-independent digest of relative paths."""
    root = Path(path).absolute()
    files = []
    directories = []
    try:
        mode = root.lstat().st_mode
        if stat.S_ISREG(mode):
            candidates = [root]
        elif stat.S_ISDIR(mode):
            candidates = []
            for directory, subdirs, filenames in os.walk(root, onerror=_raise_walk_error):
                current = Path(directory)
                for name in subdirs:
                    item = current / name
                    if item.is_symlink():
                        raise ValueError(f"Cannot hash a symbolic link: {item}")
                    directories.append(item.relative_to(root).as_posix())
                candidates.extend(current / name for name in filenames)
        else:
            raise ValueError(f"Hash input must be a regular file or directory: {root}")
        for item in sorted(candidates):
            if not stat.S_ISREG(item.lstat().st_mode):
                raise ValueError(f"Cannot hash a non-regular file: {item}")
            relative = item.relative_to(root).as_posix() if item != root else root.name
            with item.open("rb") as stream:
                size = os.fstat(stream.fileno()).st_size
                files.append({"path": relative, "sha256": _sha256(stream), "size": size})
    except OSError as error:
        raise ValueError(f"Could not hash {root}: {error}") from error
    files.sort(key=lambda item: item["path"])
    content = {"directories": sorted(directories), "files": files}
    manifest = json.dumps(content, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return {"root": str(root), "sha256": hashlib.sha256(manifest).hexdigest(), **content}


def _acqus_parameters(path: Path) -> dict[str, list[str]]:
    with path.open("rb") as source:
        content = source.read(_MAX_ACQUS_BYTES + 1)
    if len(content) > _MAX_ACQUS_BYTES:
        raise ValueError(f"acqus exceeds {_MAX_ACQUS_BYTES} bytes")
    try:
        decoded = content.decode("utf-8-sig")
    except UnicodeDecodeError:
        decoded = content.decode("latin-1")
    parameters: dict[str, list[str]] = {}
    for line in decoded.splitlines():
        match = _PARAMETER_LINE.match(line)
        if match and match[1] in _PARAMETER_FIELDS:
            parameters.setdefault(match[1], []).append(match[2])
    return parameters


def _normalize_nucleus(value: str) -> str:
    return {
        "H1": "1H",
        "C13": "13C",
    }.get(value.upper(), value.upper())


def _parse_parameter(key: str, value: str) -> str | float | int:
    if key in {"NUC1", "SOLVENT"}:
        result = value.removeprefix("<").removesuffix(">").strip()
        if not result or "<" in result or ">" in result or value.startswith("<") != value.endswith(">"):
            raise ValueError("expected a text value")
        return _normalize_nucleus(result) if key == "NUC1" else result
    if key in {"SFO1", "SW_h"}:
        numeric = float(value)
        if not math.isfinite(numeric) or numeric <= 0:
            raise ValueError("expected a positive finite number")
        return numeric
    numeric = int(value)
    if key == "DTYPA":
        if numeric not in _BRUKER_WORD_BYTES:
            raise ValueError("expected Bruker DTYPA 0 (32-bit integer) or 2 (64-bit double)")
        return numeric
    minimum = 0 if key == "PARMODE" else 1
    if numeric < minimum:
        raise ValueError(f"expected an integer of at least {minimum}")
    return numeric


def _inspect_experiment(directory: Path, relative: str, names: set[str]) -> dict:
    result = dict.fromkeys(_PARAMETER_FIELDS.values())
    raw: dict[str, str | list[str]] = {}
    issues = []
    result.update(path=relative, raw_parameters=raw, issues=issues)

    if "acqus" in names:
        path = directory / "acqus"
        try:
            if not stat.S_ISREG(path.lstat().st_mode):
                raise ValueError("acqus is not a regular file")
            parameters = _acqus_parameters(path)
        except (OSError, ValueError) as error:
            issues.append(f"Cannot read acqus: {error}")
        else:
            for key, field in _PARAMETER_FIELDS.items():
                values = parameters.get(key, [])
                if not values:
                    if key != "DTYPA":
                        issues.append(f"Missing acquisition parameter {key}")
                    continue
                raw[key] = values[0] if len(values) == 1 else values
                if len(set(values)) > 1:
                    issues.append(f"Conflicting values for acquisition parameter {key}")
                    continue
                try:
                    result[field] = _parse_parameter(key, values[0])
                except ValueError as error:
                    issues.append(f"Invalid acquisition parameter {key}: {values[0]!r} ({error})")
    else:
        issues.append("Missing acqus acquisition metadata")

    fid_valid = False
    fid_bytes = None
    if "fid" in names:
        fid_stat = (directory / "fid").lstat()
        if stat.S_ISREG(fid_stat.st_mode):
            fid_bytes = fid_stat.st_size
        fid_valid = fid_bytes is not None and fid_bytes > 0
        if not fid_valid:
            issues.append("fid must be a nonempty regular file")
    elif "ser" not in names:
        issues.append("Missing raw fid")

    parmode = result["parmode"]
    result["dimensionality"] = None if parmode is None else parmode + 1
    result["fid_bytes"] = fid_bytes
    word_bytes = _BRUKER_WORD_BYTES.get(result["data_type"])
    result["data_word_bytes"] = word_bytes
    if fid_valid and parmode == 0 and word_bytes is not None and result["points"] is not None:
        # Padding may follow the acquired data. A complete FID has at least TD
        # words, and its total length must contain only whole data words.
        minimum_bytes = result["points"] * word_bytes
        if fid_bytes < minimum_bytes or fid_bytes % word_bytes:
            fid_valid = False
            issues.append(
                f"fid has {fid_bytes} bytes; TD and DTYPA require at least "
                f"{minimum_bytes} bytes in whole {word_bytes}-byte words"
            )
    axis_valid = all(result[field] is not None for field in _REQUIRED_AXIS_FIELDS)
    optional_valid = all(
        key not in raw or result[field] is not None for key, field in (("NS", "scans"), ("DTYPA", "data_type"))
    )
    if "ser" in names or (parmode is not None and parmode > 0):
        status = "unsupported_2d"
        issues.append("Unsupported multidimensional input (ser or PARMODE above zero)")
    elif result["nucleus"] is not None and result["nucleus"] not in _SUPPORTED_NUCLEI:
        status = "unsupported_nucleus"
        issues.append(f"Unsupported recorded nucleus: {result['nucleus']}")
    elif fid_valid and axis_valid and optional_valid and parmode == 0 and result["nucleus"] in _SUPPORTED_NUCLEI:
        status = "raw_1d"
    else:
        status = "incomplete"
    result["status"] = status
    return result


def inspect_bruker(path: str | Path) -> dict:
    """Inspect Bruker acquisition directories without opening or processing FIDs."""
    root = Path(path).absolute()
    experiments = []
    issues = []
    format_name = "unknown"
    try:
        if root.is_symlink() or not root.is_dir():
            raise ValueError(f"Inspect input must be a dataset directory: {root}")
        for current, subdirs, filenames in os.walk(root, onerror=_raise_walk_error):
            subdirs[:] = sorted(name for name in subdirs if not _ignored((name,)))
            names = set(filenames).intersection({"acqus", "fid", "ser"})
            if names:
                directory = Path(current)
                if "acqus" in names:
                    format_name = "bruker"
                experiments.append(_inspect_experiment(directory, directory.relative_to(root).as_posix(), names))
    except OSError as error:
        raise ValueError(f"Could not inspect {root}: {error}") from error
    if format_name == "unknown":
        issues.append("Unknown dataset format: no Bruker acqus file found")
    detected = {item["nucleus"] for item in experiments if item["status"] == "raw_1d"}
    return {
        "root": str(root),
        "format": format_name,
        "experiments": experiments,
        "detected_nuclei": [nucleus for nucleus in _SUPPORTED_NUCLEI if nucleus in detected],
        "missing_companion": [nucleus for nucleus in _SUPPORTED_NUCLEI if nucleus not in detected],
        "issues": issues,
    }


def metadata_conflicts(report: dict, *, solvent: str | None = None, nucleus: str | None = None) -> list[dict]:
    """Compare explicit inputs with recorded values while preserving both."""
    conflicts = []
    for experiment in report["experiments"]:
        for field, supplied in (("solvent", solvent), ("nucleus", nucleus)):
            recorded = experiment[field]
            if recorded is None or supplied is None:
                continue
            provided = supplied.strip()
            if field == "nucleus":
                matches = recorded == _normalize_nucleus(provided)
            else:
                matches = "".join(recorded.split()).casefold() == "".join(provided.split()).casefold()
            if not matches:
                conflicts.append({
                    "path": experiment["path"],
                    "field": field,
                    "recorded": recorded,
                    "supplied": supplied,
                })
    return conflicts
