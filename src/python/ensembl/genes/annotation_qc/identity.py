"""
Implementation identity of analytical components (fingerprint scheme 3).

Schemes 1 and 2 (benchmark/registry.py) fingerprint the annotation_qc files a
*process* happened to load, so a run started through the ``annotation-qc`` entry
point also covered the dashboard and benchmark code and changed whenever those
changed. Scheme 3 fingerprints what a *component* declares it needs:

    files         every annotation_qc source file in the static import closure of
                  the component's entry modules (imports anywhere in a file,
                  including lazy ones, are followed; package ``__init__`` files
                  that hold only comments or a docstring are left out), plus the
                  data files the component reads (definitions, class maps)
    versions      the Python version and the installed version of every
                  third-party distribution imported anywhere in those files

The fingerprint is ``sha256(json({"files": ..., "versions": ...}, sort_keys))``,
the same formula as schemes 1 and 2, so the existing registry can hold scheme-3
builds; (scheme, fingerprint) pairs of different schemes are never compared.

Analytical identity and report-generation identity are separate components:
changing the report templates changes only the report component's fingerprint.
Software version (package version, Git commit, uncommitted changes) is recorded
beside the fingerprint but is not part of it, so the identity of an installed
wheel and of a checkout with the same file contents is the same.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.metadata
import json
import platform
import subprocess
import sys
from pathlib import Path

SCHEME_STATIC_CLOSURE = "annotation_qc_static_closure/3"
PACKAGE_DIR = Path(__file__).resolve().parent  # .../annotation_qc
PACKAGE = "ensembl.genes.annotation_qc"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_path(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fingerprint(files: dict, versions: dict) -> str:
    """The fingerprint formula shared by schemes 1-3."""
    text = json.dumps({"files": files, "versions": versions}, sort_keys=True)
    return sha256_bytes(text.encode())


def _module_file(module: str, package_dir: Path) -> str | None:
    """'ensembl.genes.annotation_qc.a.b' -> 'a/b.py' or 'a/b/__init__.py'; None outside."""
    if module != PACKAGE and not module.startswith(PACKAGE + "."):
        return None
    parts = module[len(PACKAGE) + 1 :].split(".") if module != PACKAGE else []
    for rel in ("/".join(parts) + ".py", "/".join(parts + ["__init__.py"])):
        if rel != ".py" and (package_dir / rel).is_file():
            return rel
    return None


def _module_name(rel: str) -> str:
    parts = rel[: -len(".py")].split("/")
    if parts[-1] == "__init__":
        parts = parts[:-1]
    return ".".join([PACKAGE, *parts]) if parts else PACKAGE


def _resolve_relative(rel: str, node: ast.ImportFrom) -> str:
    """Absolute module name of a relative 'from . import x' in file rel."""
    package = _module_name(rel)
    if not rel.endswith("__init__.py"):
        package = package.rsplit(".", 1)[0]
    for _ in range(node.level - 1):
        package = package.rsplit(".", 1)[0]
    return f"{package}.{node.module}" if node.module else package


def _imports(rel: str, package_dir: Path) -> tuple[set[str], set[str]]:
    """(in-package files, top-level third-party module names) imported by one file."""
    found, external = set(), set()
    for node in ast.walk(ast.parse((package_dir / rel).read_text())):
        if isinstance(node, ast.Import):
            names = [alias.name for alias in node.names]
        elif isinstance(node, ast.ImportFrom):
            base = _resolve_relative(rel, node) if node.level else node.module
            if not base:
                continue
            names = [base] + [f"{base}.{a.name}" for a in node.names]
        else:
            continue
        for name in names:
            if name.split(".")[0] not in ("ensembl",):
                external.add(name.split(".")[0])
                continue
            target = _module_file(name, package_dir)
            if target:
                found.add(target)
            parts = name.split(".")
            for i in range(len(PACKAGE.split(".")), len(parts)):
                init = _module_file(".".join(parts[:i]), package_dir)
                if init and init.endswith("__init__.py"):
                    found.add(init)
    return found, external


def _has_code(rel: str, package_dir: Path) -> bool:
    """False for files holding nothing but comments and an optional docstring."""
    body = ast.parse((package_dir / rel).read_text()).body
    if (
        body
        and isinstance(body[0], ast.Expr)
        and isinstance(body[0].value, ast.Constant)
    ):
        body = body[1:]
    return bool(body)


def source_closure(
    entries: tuple[str, ...], package_dir: Path = PACKAGE_DIR
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """
    (files, third-party top-level modules) of the static import closure of ``entries``.

    ``entries`` are paths relative to annotation_qc/ (e.g. "assessment/composition.py").
    """
    seen, todo, external = set(), list(entries), set()
    while todo:
        rel = todo.pop()
        if rel in seen:
            continue
        seen.add(rel)
        files, ext = _imports(rel, package_dir)
        external |= ext
        todo.extend(files - seen)
    stdlib = set(sys.stdlib_module_names) | {"__future__"}
    third_party = tuple(sorted(m for m in external if m not in stdlib))
    return tuple(sorted(r for r in seen if _has_code(r, package_dir))), third_party


def distributions(modules: tuple[str, ...]) -> dict[str, str | None]:
    """Installed distribution and version of each top-level module name."""
    mapping = importlib.metadata.packages_distributions()
    versions: dict[str, str | None] = {}
    for module in modules:
        for dist in mapping.get(module, [module]):
            try:
                versions[dist] = importlib.metadata.version(dist)
            except importlib.metadata.PackageNotFoundError:
                versions[dist] = None
    return dict(sorted(versions.items()))


def component_identity(
    component: str,
    entries: tuple[str, ...],
    data_files: tuple[str, ...] = (),
    package_dir: Path = PACKAGE_DIR,
) -> dict:
    """
    Scheme-3 identity of one analytical (or report) component.

    Returns {scheme, component, entries, fingerprint, source_files, versions}.
    ``source_files`` maps each closure file and data file (relative to
    annotation_qc/) to its SHA-256.
    """
    files, third_party = source_closure(entries, package_dir)
    hashes = {rel: sha256_path(package_dir / rel) for rel in files}
    for rel in data_files:
        hashes[rel] = sha256_path(package_dir / rel)
    hashes = dict(sorted(hashes.items()))
    versions = {"python": platform.python_version(), **distributions(third_party)}
    return {
        "scheme": SCHEME_STATIC_CLOSURE,
        "component": component,
        "entries": list(entries),
        "fingerprint": fingerprint(hashes, versions),
        "source_files": hashes,
        "versions": versions,
    }


def software_version(package_dir: Path = PACKAGE_DIR) -> dict:
    """Package version and Git state (recorded beside the fingerprint, not in it)."""
    try:
        version = importlib.metadata.version("ensembl-genes")
    except importlib.metadata.PackageNotFoundError:
        version = None
    out: dict = {"ensembl_genes": version, "git_commit": None}
    try:
        commit = subprocess.run(
            ["git", "-C", str(package_dir), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        dirty = subprocess.run(
            ["git", "-C", str(package_dir), "status", "--porcelain", "--", "."],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        out.update(git_commit=commit, git_uncommitted_changes=bool(dirty))
    except (OSError, subprocess.CalledProcessError):
        pass
    return out


def execution_environment() -> dict:
    """Volatile facts about where a run happened (never part of an identity)."""
    return {
        "python_executable": sys.executable,
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "machine": platform.machine(),
    }
