"""Bounded native-app invocations; no screen coordinates or shell interpolation."""
from __future__ import annotations

from contextlib import contextmanager
from pathlib import Path
import fcntl
import json
import os
import plistlib
import subprocess
import tempfile

CHEMDRAW = Path("/Applications/ChemDraw 23.1.2.app")
MNOVA = Path("/Applications/MestReNova.app")
SCRIPTS = Path(__file__).parent / "scripts"


def app_info(path: Path) -> dict:
    plist = path / "Contents/Info.plist"
    if not plist.is_file():
        return {"path": str(path), "installed": False}
    data = plistlib.loads(plist.read_bytes())
    return {"path": str(path), "installed": True,
            "version": data.get("CFBundleVersion"),
            "bundle_id": data.get("CFBundleIdentifier"),
            "license": "not inferred from installation"}


@contextmanager
def app_lock(name: str):
    path = Path(tempfile.gettempdir()) / f"chem-lab-{os.getuid()}-{name}.lock"
    with path.open("a+") as f:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as e:
            raise ValueError(f"Another chem-lab job owns {name}; do not duplicate it") from e
        try:
            yield
        finally:
            fcntl.flock(f, fcntl.LOCK_UN)


def run_command(args: list[str], out: Path, timeout: int = 120) -> dict:
    """Always leave execution evidence, including ambiguous timeout outcomes."""
    status = out / "execution.json"
    status.write_text(json.dumps({"status": "running", "argv": args}, indent=2))
    try:
        r = subprocess.run(args, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired as e:
        status.write_text(json.dumps({"status": "uncertain", "reason": "timeout",
                                      "next_action": "Reconcile app and saved files before retrying"}, indent=2))
        raise ValueError("Native call timed out; execution outcome is uncertain. Inspect this job before retrying.") from e
    (out / "stdout.log").write_text(r.stdout)
    (out / "stderr.log").write_text(r.stderr)
    data = {"status": "returned", "returncode": r.returncode}
    status.write_text(json.dumps(data, indent=2))
    if r.returncode:
        raise ValueError(f"Native command failed ({r.returncode}); see {out / 'stderr.log'}")
    return data


def chemdraw_roundtrip(source: Path, out: Path, molecule: bool) -> dict:
    if not CHEMDRAW.is_dir():
        raise ValueError(f"ChemDraw is unavailable at {CHEMDRAW}")
    for name in ("native.cdx", "native.cdxml", "preview.pdf", "reopened.cdxml"):
        if (out / name).exists():
            raise ValueError("Native outputs already exist; use a new job directory")
    with app_lock("chemdraw"):
        run_command(["osascript", str(SCRIPTS / "chemdraw.applescript"),
                     str(CHEMDRAW), str(source.resolve()), str(out.resolve()),
                     "molecule" if molecule else "tlc"], out)
    names = ["native.cdx", "native.cdxml", "preview.pdf", "reopened.cdxml"]
    if molecule:
        names += ["native.mol", "reopened.mol"]
    for name in names:
        if not (out / name).is_file() or (out / name).stat().st_size == 0:
            raise ValueError(f"Native output missing or empty: {name}")
    return {"native_roundtrip": True, "files": names, "app": app_info(CHEMDRAW)}


def require_mnova_idle() -> None:
    # --wait can dispatch into an existing GUI. Refuse that unsafe ambiguity.
    p = subprocess.run(["ps", "-axo", "pid=,command="], capture_output=True, text=True)
    if p.returncode:
        raise ValueError("Cannot inspect Mnova process state. Run with normal host process access before launching.")
    executable = str(MNOVA / "Contents/MacOS/MestReNova")
    for line in p.stdout.splitlines():
        parts = line.strip().split(None, 1)
        if len(parts) == 2 and parts[1].startswith(executable):
            raise ValueError("Mnova is already running. Save and close that session before this isolated job; no documents were changed.")


def mnova_run(script: Path, out: Path, function: str = "chemLabJob") -> dict:
    binary = MNOVA / "Contents/MacOS/MestReNova"
    if not binary.is_file():
        raise ValueError(f"Mnova executable unavailable: {binary}")
    with app_lock("mnova"):
        require_mnova_idle()
        return run_command([str(binary), "--nogui", "--wait", "--logfile",
                            str(out / "mnova.log"), str(script), "--sf", function], out, 180)
