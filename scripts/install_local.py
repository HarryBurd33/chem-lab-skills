#!/usr/bin/env python3
"""Plan or install the two local chemistry skills and their shared runtime."""

from __future__ import annotations

import argparse
from contextlib import ExitStack, contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile


PROJECT = Path(__file__).resolve().parents[1]
SKILLS = ("chemdraw-lab", "mnova-workup")
MARKER = ".chem-lab-install.json"
OWNER = "chem-lab-tools"


def sources(project: Path) -> dict[str, dict[Path, Path]]:
    """List distributable files and exclude project work, inputs and handoffs."""
    runtime = [project / name for name in ("pyproject.toml", "LICENSE", "THIRD_PARTY.md")]
    runtime.extend(sorted((project / "chem_lab").glob("*.py")))
    runtime.extend(
        path for path in sorted((project / "chem_lab/scripts").glob("*"))
        if path.suffix in (".applescript", ".qs")
    )
    if not (project / "chem_lab/cli.py").is_file():
        raise ValueError("Project runtime is missing chem_lab/cli.py")
    result = {"runtime": {path.relative_to(project): path for path in runtime}}
    for skill in SKILLS:
        root = project / "skills" / skill
        files = [root / "SKILL.md", root / "scripts/chem-lab"]
        files.extend(sorted((root / "references").glob("*.md")))
        result[skill] = {path.relative_to(root): path for path in files}
    for files in result.values():
        for path in files.values():
            if not path.is_file() or path.resolve() != path:
                raise ValueError(f"Package source must be an existing regular file without symbolic links: {path}")
    return result


def _snapshot(root: Path) -> dict:
    """Fingerprint contents, permissions and symlinks without following links."""
    result = {}
    paths = [root]
    while paths:
        directory = paths.pop()
        for path in sorted(directory.iterdir()):
            if path == root / MARKER:
                continue
            relative = path.relative_to(root).as_posix()
            mode = path.lstat().st_mode
            if stat.S_ISREG(mode) and directory.name == "__pycache__" and path.suffix in (".pyc", ".pyo"):
                continue
            if stat.S_ISLNK(mode):
                result[relative] = {"link": os.readlink(path)}
            elif stat.S_ISDIR(mode):
                if path.name != "__pycache__":
                    result[relative] = {"directory": stat.S_IMODE(mode)}
                paths.append(path)
            elif stat.S_ISREG(mode):
                digest = hashlib.sha256()
                with path.open("rb") as stream:
                    while chunk := stream.read(1024 * 1024):
                        digest.update(chunk)
                result[relative] = {"sha256": digest.hexdigest(), "mode": stat.S_IMODE(mode)}
            else:
                raise ValueError(f"Unexpected entry in installed component: {path}")
    return result


def _ownership(component: str, target: Path) -> tuple[str, str | None]:
    if not os.path.lexists(target):
        return "install", None
    marker = target / MARKER
    if target.is_symlink() or not target.is_dir() or marker.is_symlink() or not marker.is_file():
        return "conflict", "Destination exists without a matching ownership manifest"
    try:
        state = json.loads(marker.read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        return "conflict", f"Cannot read ownership manifest: {error}"
    if not isinstance(state, dict) or (
        state.get("owner"), state.get("schema"), state.get("component")
    ) != (OWNER, 1, component) or not isinstance(state.get("files"), dict):
        return "conflict", "Destination has an unrecognized ownership manifest"
    current = _snapshot(target)
    if current != state["files"]:
        previous = state["files"]
        changed = sorted(key for key in current.keys() | previous.keys() if current.get(key) != previous.get(key))
        names = ", ".join(changed[:4])
        return "conflict", f"Installed files have changed: {names}"
    return "replace", None


def make_plan(
    project: Path, runtime: Path, skills_root: Path, python: str, wheelhouse: Path | None, offline: bool,
) -> tuple[dict, dict[str, dict[Path, Path]]]:
    source_files = sources(project)
    targets = {"runtime": runtime, **{skill: skills_root / skill for skill in SKILLS}}
    resolved = [path.resolve() for path in targets.values()]
    for index, target in enumerate(resolved):
        if any(target == other or target in other.parents or other in target.parents for other in resolved[index + 1:]):
            raise ValueError("Installation destinations must be disjoint")
    components = []
    for name, target in targets.items():
        action, reason = _ownership(name, target)
        components.append({
            "component": name, "destination": str(target), "action": action, "reason": reason,
            "source_files": [path.as_posix() for path in source_files[name]],
        })
    return {
        "components": components, "python": python, "offline": offline,
        "wheelhouse": str(wheelhouse) if wheelhouse else None,
    }, source_files


@contextmanager
def _install_lock(directory: Path):
    directory.mkdir(parents=True, exist_ok=True)
    lock = directory / ".chem-lab-install.lock"
    fd = os.open(lock, os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600)
    with os.fdopen(fd, "rb") as stream:
        if not stat.S_ISREG(os.fstat(stream.fileno()).st_mode):
            raise ValueError(f"Install lock is not a regular file: {lock}")
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError(f"Another chem-lab install is using {directory}") from error
        yield


def _checked_command(args: list[str], description: str) -> None:
    try:
        result = subprocess.run(args, capture_output=True, text=True, errors="replace", timeout=600)
    except subprocess.TimeoutExpired as error:
        raise ValueError(f"{description} timed out") from error
    if result.returncode:
        detail = (result.stderr or result.stdout).strip().splitlines()[-10:]
        raise ValueError(f"{description} failed (exit {result.returncode})\n" + "\n".join(detail))


def _verify_runtime(root: Path) -> None:
    executable = root / ".venv/bin/python"
    _checked_command([str(executable), "-I", "-B", "-m", "chem_lab", "--version"], "Runtime smoke check")


def _prepare_runtime(payload: Path, build: Path, python: str, wheelhouse: Path | None, offline: bool) -> None:
    shutil.copytree(payload, build)
    environment = payload / ".venv"
    _checked_command([python, "-I", "-B", "-m", "venv", str(environment)], "Virtual environment creation")
    executable = environment / "bin/python"
    pip = [str(executable), "-I", "-B", "-m", "pip", "--disable-pip-version-check"]
    options = ["--no-compile", "--only-binary=:all:"]
    if offline:
        options.append("--no-index")
    if wheelhouse is not None:
        options.extend(("--find-links", str(wheelhouse)))
    _checked_command(pip + ["install", *options, str(build)], "Pinned dependency and runtime installation")
    _checked_command(pip + ["check"], "Installed dependency check")
    # pip generates an absolute shebang pointing to the temporary build path.
    # Resolve the shipped command via the Python executable beside it instead.
    wrapper = environment / "bin/chem-lab"
    wrapper.write_text('#!/bin/sh\nexec "$(dirname "$0")/python" -I -B -m chem_lab "$@"\n', encoding="utf-8")
    _verify_runtime(payload)


def _stage_component(
    component: dict, files: dict[Path, Path], working: Path, python: str,
    wheelhouse: Path | None, offline: bool,
) -> Path:
    payload = working / "payload"
    payload.mkdir()
    for relative, source in files.items():
        target = payload / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
    name = component["component"]
    if name == "runtime":
        _prepare_runtime(payload, working / "build", python, wheelhouse, offline)
    state = {"owner": OWNER, "schema": 1, "component": name, "files": _snapshot(payload)}
    (payload / MARKER).write_text(json.dumps(state, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    return payload


def _commit(plan: dict, stages: dict[str, Path]) -> list[str]:
    backups = {}
    installed = []
    try:
        for component in plan["components"]:
            name, target = component["component"], Path(component["destination"])
            action, reason = _ownership(name, target)
            if action != component["action"]:
                raise ValueError(f"Destination changed during staging: {target}. {reason or 'Inspect it before retrying.'}")
            if action == "replace":
                backup = Path(tempfile.mkdtemp(prefix=f".{target.name}.backup-", dir=target.parent)) / "previous"
                backups[target] = backup
                target.rename(backup)
            if os.path.lexists(target):
                raise ValueError(f"Destination appeared during staging: {target}")
            stage = stages[name]
            stage.rename(target)
            installed.append((target, stage))
        _verify_runtime(Path(plan["components"][0]["destination"]))
    except BaseException as error:
        recovery_errors = []
        for target, stage in reversed(installed):
            try:
                target.rename(stage)
            except OSError as recovery_error:
                recovery_errors.append(f"Could not move {target} back to staging: {recovery_error}")
        for target, backup in reversed(list(backups.items())):
            try:
                if backup.exists():
                    if os.path.lexists(target):
                        raise ValueError(f"Restore target is occupied: {target}")
                    backup.rename(target)
                backup.parent.rmdir()
            except (OSError, ValueError) as recovery_error:
                recovery_errors.append(f"Recovery directory {backup.parent}: {recovery_error}")
        if recovery_errors:
            raise ValueError(f"{error}\n" + "\n".join(recovery_errors)) from error
        raise
    warnings = []
    for backup in backups.values():
        try:
            shutil.rmtree(backup.parent)
        except OSError as error:
            warnings.append(f"Install succeeded. Could not remove backup {backup.parent}: {error}")
    return warnings


def apply_install(
    project: Path, runtime: Path, skills_root: Path, python: str, wheelhouse: Path | None, offline: bool,
) -> dict:
    # Acquire both locations' locks in a stable order to serialize custom layouts too.
    with ExitStack() as stack:
        for directory in sorted({runtime.parent.resolve(), skills_root.resolve()}):
            stack.enter_context(_install_lock(directory))
        plan, files = make_plan(project, runtime, skills_root, python, wheelhouse, offline)
        conflicts = [item for item in plan["components"] if item["action"] == "conflict"]
        if conflicts:
            detail = "\n".join(f"{item['destination']}: {item['reason']}" for item in conflicts)
            raise ValueError(f"Install refused because existing destinations need review:\n{detail}")
        stages = {}
        for component in plan["components"]:
            target = Path(component["destination"])
            working = Path(stack.enter_context(tempfile.TemporaryDirectory(
                prefix=f".{target.name}.stage-", dir=target.parent,
            )))
            name = component["component"]
            stages[name] = _stage_component(component, files[name], working, python, wheelhouse, offline)
        return {**plan, "status": "installed", "warnings": _commit(plan, stages)}


def _absolute(value: str | Path) -> Path:
    return Path(os.path.abspath(Path(value).expanduser()))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="Install the reviewed plan. Default is read-only.")
    parser.add_argument("--python", default=sys.executable, help="Python executable for the new virtual environment")
    parser.add_argument("--runtime-root", default=Path.home() / ".local/share/chem-lab")
    parser.add_argument("--skills-root", default=Path.home() / ".agents/skills")
    parser.add_argument("--wheelhouse", help="Additional directory of compatible dependency and build wheels")
    parser.add_argument("--offline", action="store_true", help="Disable package indexes; requires --wheelhouse")
    args = parser.parse_args(argv)
    try:
        python = shutil.which(os.path.expanduser(args.python))
        if python is None:
            raise ValueError(f"Cannot find Python executable: {args.python}")
        # Preserve the requested virtual environment executable instead of resolving its symlink.
        python = str(_absolute(python))
        runtime, skills_root = _absolute(args.runtime_root), _absolute(args.skills_root)
        wheelhouse = _absolute(args.wheelhouse) if args.wheelhouse else None
        if args.offline and wheelhouse is None:
            raise ValueError("--offline requires --wheelhouse")
        if wheelhouse is not None and not wheelhouse.is_dir():
            raise ValueError(f"Wheelhouse must be an existing directory: {wheelhouse}")
        plan, _ = make_plan(PROJECT, runtime, skills_root, python, wheelhouse, args.offline)
        conflicts = any(item["action"] == "conflict" for item in plan["components"])
        if args.apply and not conflicts:
            result = apply_install(PROJECT, runtime, skills_root, python, wheelhouse, args.offline)
        else:
            result = {**plan, "status": "conflict" if conflicts else "plan"}
        print(json.dumps(result, indent=2))
        return 2 if conflicts else 0
    except (OSError, ValueError) as error:
        print(json.dumps({"status": "failed", "error": str(error)}), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
