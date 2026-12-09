"""
Load and validate optional evidence manifests (evidence_manifest/1.0).

A manifest is JSON (assessment/data/evidence_manifest.schema.json). Several
manifests may be given to one run: they share one id space, and derived_from
may refer across them. Everything that can be checked from the manifest text
alone is checked here, and any problem stops the run before computation
(ManifestError lists every problem found). Problems that need the file itself
(missing, unreadable, checksum mismatch) are not manifest errors: they are
recorded per source by registration.py.

Inheritance, per manifest (never across manifests):
  1. the manifest-level `assembly` (every source) and `annotation`
     (annotation-level sources only);
  2. `defaults` (any source field except id, path, sha256 and selection);
  3. the source's own fields.
Identity objects (`assembly`, `annotation`, `protein_database`) are replaced as
a whole: a source that declares its own assembly never inherits another
assembly's FASTA checksum. Other objects merge one level deep (the later key
wins); lists and scalars replace, except `limitations`, which are concatenated
(earlier first, duplicates once).

Paths: '~' is expanded, then a relative path is resolved against the directory
of the manifest that declares it. Resolved paths go to run_info.json only.

Only JSON is read (decision E1: YAML is not supported until PyYAML is a
dependency; a .yaml/.yml manifest is refused with that reason).
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parents[1] / "data"
SCHEMA_PATH = DATA_DIR / "evidence_manifest.schema.json"
SPEC_PATH = DATA_DIR / "evidence_spec.json"
NOT_INHERITED = ("id", "path", "sha256", "selection")
REPLACED_WHOLE = ("assembly", "annotation", "protein_database")  # identities: never partially merged


class ManifestError(ValueError):
    """One or more manifests are invalid; ``problems`` lists every problem."""

    def __init__(self, problems: list[str]):
        self.problems = list(problems)
        super().__init__("invalid evidence manifest(s):\n  " + "\n  ".join(self.problems))


def schema() -> dict:
    return json.loads(SCHEMA_PATH.read_text())


def spec() -> dict:
    return json.loads(SPEC_PATH.read_text())


@dataclass
class DeclaredSource:
    """One source as declared, after inheritance and path resolution (nothing observed yet)."""

    id: str
    type: str
    format: str
    level: str
    path: str  # resolved; volatile (run_info.json only)
    manifest: str  # manifest file name
    record: dict  # merged declaration (path as declared)
    manifest_dir: str = ""  # resolves auxiliary paths (assembly.seqname_map, assembly.sequence_digests); volatile


@dataclass
class ManifestSet:
    manifests: list[dict] = field(default_factory=list)  # name, bytes, sha256, sources (+ path: volatile)
    sources: list[DeclaredSource] = field(default_factory=list)  # sorted by id


# -- a small validator for the JSON Schema subset the manifest schema uses ---------------

_TYPES = {
    "object": lambda v: isinstance(v, dict),
    "array": lambda v: isinstance(v, list),
    "string": lambda v: isinstance(v, str),
    "integer": lambda v: isinstance(v, int) and not isinstance(v, bool),
}


def _resolve_ref(root: dict, node: dict) -> dict:
    while "$ref" in node:
        target = root
        for part in node["$ref"].lstrip("#/").split("/"):
            target = target[part]
        node = {**target, **{k: v for k, v in node.items() if k != "$ref"}}
    return node


def validate(value, node: dict, root: dict, where: str, problems: list[str]) -> None:
    """Append a problem for every violation of ``node`` (subset: type, const, enum, pattern,
    minLength, minimum, required, properties, additionalProperties: false, items, minItems, $ref)."""
    node = _resolve_ref(root, node)
    if "const" in node and value != node["const"]:
        problems.append(f"{where}: must be {node['const']!r}, got {value!r}")
        return
    if "enum" in node and value not in node["enum"]:
        problems.append(f"{where}: {value!r} is not one of {', '.join(map(str, node['enum']))}")
        return
    kind = node.get("type")
    if kind and not _TYPES[kind](value):
        problems.append(f"{where}: expected {kind}, got {type(value).__name__}")
        return
    if isinstance(value, str):
        if "minLength" in node and len(value) < node["minLength"]:
            problems.append(f"{where}: must not be empty")
        if "pattern" in node and not re.search(node["pattern"], value):
            problems.append(f"{where}: {value!r} does not match {node['pattern']}")
    if isinstance(value, int) and not isinstance(value, bool) and "minimum" in node and value < node["minimum"]:
        problems.append(f"{where}: must be >= {node['minimum']}")
    if isinstance(value, dict):
        for key in node.get("required", []):
            if key not in value:
                problems.append(f"{where}: required field '{key}' is missing")
        props = node.get("properties", {})
        for key, item in value.items():
            if key in props:
                validate(item, props[key], root, f"{where}.{key}", problems)
            elif node.get("additionalProperties") is False:
                problems.append(f"{where}: unknown field '{key}'")
    if isinstance(value, list):
        if "minItems" in node and len(value) < node["minItems"]:
            problems.append(f"{where}: needs at least {node['minItems']} item(s)")
        if "items" in node:
            for i, item in enumerate(value):
                validate(item, node["items"], root, f"{where}[{i}]", problems)


# -- inheritance and paths -------------------------------------------------------------


def _merge(base: dict, over: dict) -> dict:
    out = copy.deepcopy(base)
    for key, value in over.items():
        if key == "limitations" and isinstance(out.get(key), list) and isinstance(value, list):
            out[key] = list(dict.fromkeys(out[key] + value))
        elif isinstance(value, dict) and isinstance(out.get(key), dict) and key not in REPLACED_WHOLE:
            out[key] = {**out[key], **copy.deepcopy(value)}
        else:
            out[key] = copy.deepcopy(value)
    return out


def resolve_path(declared: str, manifest_dir: Path) -> str:
    path = Path(os.path.expanduser(declared))
    if not path.is_absolute():
        path = manifest_dir / path
    return os.path.normpath(str(path))


def _read(path: Path, problems: list[str]) -> dict | None:
    if path.suffix.lower() in (".yaml", ".yml"):
        problems.append(f"{path.name}: YAML manifests are not supported (decision E1: JSON only until PyYAML is a dependency)")
        return None
    try:
        data = json.loads(path.read_text())
    except FileNotFoundError:
        problems.append(f"{path}: manifest not found")
        return None
    except (OSError, UnicodeDecodeError) as error:
        problems.append(f"{path}: cannot read manifest ({error})")
        return None
    except json.JSONDecodeError as error:
        problems.append(f"{path.name}: not valid JSON ({error})")
        return None
    return data


def _has(record: dict, dotted: str) -> bool:
    """True when at least one alternative of 'a.b|c' is declared with a known value (not empty, not 'unknown')."""
    for alternative in dotted.split("|"):
        node = record
        for part in alternative.split("."):
            node = node.get(part) if isinstance(node, dict) else None
        if node not in (None, "", [], {}, "unknown"):
            return True
    return False


def missing_critical(record: dict, spec_: dict) -> list[str]:
    """Interpretation-critical fields of the source's type that are not declared (with a known value)."""
    out = []
    for name in spec_["types"][record["type"]]["interpretation_critical"]:
        if name == "generation":
            gen = record.get("generation") or {}
            ok = bool(gen.get("used_to_build")) or "default_relation" in gen
        elif name == "annotation_identity":
            ok = _has(record, "annotation.sha256|annotation.protein_set.sha256")
        else:
            ok = _has(record, name)
        if not ok:
            out.append(name)
    return out


def _cycles(edges: dict[str, list[str]]) -> list[list[str]]:
    """Every cycle (as a path) found by depth-first search over derived_from edges, deterministic."""
    found, state = [], {}

    def visit(node, stack):
        state[node] = "open"
        stack.append(node)
        for nxt in sorted(edges.get(node, [])):
            if state.get(nxt) == "open":
                found.append(stack[stack.index(nxt):] + [nxt])
            elif nxt not in state:
                visit(nxt, stack)
        stack.pop()
        state[node] = "done"

    for node in sorted(edges):
        if node not in state:
            visit(node, [])
    return found


def load(paths: list[str | Path]) -> ManifestSet:
    """Read, validate and merge one or more manifests; raise ManifestError listing every problem."""
    root, spec_ = schema(), spec()
    source_schema = root["$defs"]["source"]
    problems: list[str] = []
    result = ManifestSet()
    seen: dict[str, str] = {}  # lower-case id -> where
    names = [Path(p).name for p in paths]
    for path in map(Path, paths):
        data = _read(path, problems)
        if data is None:
            continue
        name = path.name if names.count(path.name) == 1 else str(path)
        if not isinstance(data, dict):
            problems.append(f"{name}: expected a JSON object")
            continue
        before = len(problems)
        top = {k: v for k, v in data.items() if k != "sources"}  # sources are validated one by one, merged
        validate(top, {**root, "required": ["evidence_manifest"]}, root, name, problems)
        sources = data.get("sources")
        if not isinstance(sources, list) or not sources:
            problems.append(f"{name}: 'sources' must be a non-empty list")
            continue
        defaults = data.get("defaults") or {}
        if isinstance(defaults, dict):
            for key, value in defaults.items():
                if key in NOT_INHERITED:
                    problems.append(f"{name}.defaults: '{key}' cannot be set in defaults")
                elif key not in source_schema["properties"]:
                    problems.append(f"{name}.defaults: unknown field '{key}'")
                else:
                    validate(value, source_schema["properties"][key], root, f"{name}.defaults.{key}", problems)
        if len(problems) > before:
            continue
        manifest_dir = path.resolve().parent
        raw = path.read_bytes()
        result.manifests.append({"name": path.name, "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
                                 "sources": len(sources), "path": str(path.resolve())})
        for i, src in enumerate(sources):
            where = f"{name}: sources[{i}]" + (f" ({src.get('id')})" if isinstance(src, dict) and src.get("id") else "")
            if not isinstance(src, dict):
                problems.append(f"{where}: expected an object")
                continue
            merged: dict = {}
            if "assembly" in data:
                merged = _merge(merged, {"assembly": data["assembly"]})
            merged = _merge(merged, {k: v for k, v in defaults.items() if k not in NOT_INHERITED})
            merged = _merge(merged, src)
            kind = merged.get("type")
            if "annotation" in data and spec_["types"].get(kind, {}).get("level") == "annotation":
                merged = _merge({"annotation": data["annotation"]}, merged)
            n = len(problems)
            validate(merged, source_schema, root, where, problems)
            if len(problems) > n:
                continue
            sid, fmt = merged["id"], merged["format"]
            tspec = spec_["types"][kind]
            fspec = spec_["formats"][fmt]
            if fmt not in tspec["formats"]:
                problems.append(f"{where}: format '{fmt}' is not valid for type '{kind}' "
                                f"(valid: {', '.join(tspec['formats'])})")
            if fspec["container"] and "selection" not in merged:
                problems.append(f"{where}: format '{fmt}' holds several runs: 'selection.run_id' is required")
            if not fspec["container"] and "selection" in merged:
                problems.append(f"{where}: 'selection' applies only to container formats, not '{fmt}'")
            if "track" in merged and kind != "rnaseq_coverage":
                problems.append(f"{where}: 'track' applies only to type rnaseq_coverage")
            low = sid.lower()
            if low in spec_["reserved_ids"] or any(low.startswith(p) for p in spec_["reserved_id_prefixes"]):
                problems.append(f"{where}: id '{sid}' is reserved")
            if low in seen:
                problems.append(f"{where}: duplicate id '{sid}' (also {seen[low]}; ids are compared case-insensitively)")
            seen[low] = where
            if not merged["path"].strip():
                problems.append(f"{where}: path is empty")
            result.sources.append(DeclaredSource(
                id=sid, type=kind, format=fmt, level=tspec["level"],
                path=resolve_path(merged["path"], manifest_dir), manifest=path.name, record=merged,
                manifest_dir=str(manifest_dir),
            ))

    ids = {s.id for s in result.sources}
    edges = {}
    for s in result.sources:
        parents = s.record.get("derived_from", [])
        for p in parents:
            if p == s.id:
                problems.append(f"{s.manifest}: {s.id}: derived_from refers to itself")
            elif p not in ids:
                problems.append(f"{s.manifest}: {s.id}: derived_from refers to unknown source '{p}'")
        if len(set(parents)) != len(parents):
            problems.append(f"{s.manifest}: {s.id}: derived_from lists a source twice")
        edges[s.id] = [p for p in parents if p in ids and p != s.id]
    for cycle in _cycles(edges):
        problems.append("derived_from cycle: " + " -> ".join(cycle))
    if problems:
        raise ManifestError(problems)
    result.sources.sort(key=lambda s: s.id)
    return result
