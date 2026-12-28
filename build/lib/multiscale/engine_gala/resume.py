"""Verified reuse of the already measured, unchanged no-exclusion fixtures.

This module never treats an old status flag as a numerical validation.  It
checks archived bytes, model/adapter identity and native result metadata; the
suite then re-evaluates the current reference formula and displacement bound.
"""
from __future__ import annotations

from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path
import shutil
import xml.etree.ElementTree as ET


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def canonical(value):
    """Require exact canonical JSON values, preserving numeric representation."""
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def checked_sha(value):
    if not isinstance(value, str) or len(value) != 64 or any(c not in "0123456789abcdef" for c in value):
        raise ValueError("expected_engine_sha256 must be a lowercase SHA256 digest")
    return value


def verified_file(state, relative):
    relative = str(relative)
    rel = Path(relative)
    if rel.is_absolute() or ".." in rel.parts or "\\" in relative:
        raise ValueError("Unsafe path in previous return inventory")
    if relative not in state["inventory"]:
        raise ValueError(f"Previous evidence is absent from return inventory: {relative}")
    path = state["root"] / rel
    if path.is_symlink() or not path.is_file() or not path.resolve().is_relative_to(state["root"]):
        raise ValueError(f"Previous evidence is missing or unsafe: {relative}")
    record = state["inventory"][relative]
    if path.stat().st_size != record["bytes"] or digest(path) != record["sha256"]:
        raise ValueError(f"Previous evidence checksum mismatch: {relative}")
    return path


def load_resume(previous_engine_checks, expected_engine_sha256):
    expected = checked_sha(expected_engine_sha256)
    previous = Path(previous_engine_checks).resolve()
    root = previous.parent
    inventory_path = root / "return_inventory.json"
    if inventory_path.is_symlink() or not inventory_path.is_file():
        raise ValueError("Previous return_inventory.json is required for engine-result reuse")
    state = {"root": root, "previous": previous, "expected_engine_sha256": expected,
             "inventory": json.loads(inventory_path.read_text(encoding="utf-8"))}
    relative = (previous / "summary.json").relative_to(root).as_posix()
    summary = json.loads(verified_file(state, relative).read_text(encoding="utf-8"))
    rows = {}
    directories = set()
    for row in summary["cases"]:
        name, directory = row["name"], row["directory"]
        if name in rows or directory in directories or Path(directory).name != directory or directory in {"", ".", ".."}:
            raise ValueError("Previous engine case names/directories are not unique and safe")
        rows[name] = row
        directories.add(directory)
    state["cases"] = rows
    return state


def _xml_snapshot(path):
    config = ET.parse(path).getroot().find("configuration")
    if config is None:
        raise ValueError("Previous singlepoint XML lacks configuration")
    arrays = {}
    for name in ("position", "velocity", "force", "potential", "image", "charge"):
        element = config.find(name)
        if element is not None:
            arrays[name] = [list(map(float, line.split()))
                            for line in (element.text or "").splitlines() if line.strip()]
    return int(config.attrib["time_step"]), arrays


def load_candidate(state, name, model, directory, plan):
    """Return verified prior data or None for a case requiring native execution.

    A claimed successful eligible case with changed/incomplete evidence raises;
    it is never silently converted to reuse or a new calculation.
    """
    previous_row = state["cases"].get(name)
    if model.get("exclusions") != [] or previous_row is None or previous_row.get("status") not in {"passed", "passed_reused"}:
        return None
    if previous_row.get("status") == "passed_reused":
        raise ValueError("Reuse must reference the original measured run, not a chain of reused summaries")
    source = state["previous"] / previous_row["directory"]
    prefix = source.relative_to(state["root"]).as_posix() + "/"
    paths = {}
    for relative in sorted(state["inventory"]):
        if relative.startswith(prefix):
            paths[relative[len(prefix):]] = verified_file(state, relative)
    required = {"numeric_model.json", "model.xml", "adapter_plan.json", "singlepoint_raw.json",
                "singlepoint_request.json", "singlepoint.log", "singlepoint.xml", "comparison.json"}
    if not required <= set(paths):
        raise ValueError("Previous successful case lacks required hashed numerical evidence")
    prior_model = json.loads(paths["numeric_model.json"].read_text(encoding="utf-8"))
    if canonical(prior_model) != canonical(model):
        raise ValueError("Previous successful case canonical model differs from current model")
    current_xml_hash = digest(Path(directory) / "model.xml")
    if current_xml_hash != digest(paths["model.xml"]):
        raise ValueError("Previous successful case emitted model.xml differs from current XML")
    prior_plan = json.loads(paths["adapter_plan.json"].read_text(encoding="utf-8"))
    semantic_keys = ("atom_count", "backend", "length_unit", "energy_unit", "time_unit",
                     "charge_input_unit", "charge_xml_factor", "coulomb_constant", "dielectric",
                     "cutoff_nm", "electrostatics", "LJ_shift", "pppm_mesh", "pppm_order",
                     "type_parameters", "parameters", "exclusions", "pair_parameters", "counts",
                     "model_xml_sha256", "parameter_coverage_complete", "source_model_blockers")
    for key in semantic_keys:
        if key not in prior_plan or key not in plan or canonical(prior_plan[key]) != canonical(plan[key]):
            raise ValueError(f"Previous successful case adapter semantics changed: {key}")
    if plan["model_xml_sha256"] != current_xml_hash:
        raise ValueError("Current adapter plan model.xml checksum mismatch")
    raw = json.loads(paths["singlepoint_raw.json"].read_text(encoding="utf-8"))
    if raw.get("outputs_collected") is not True or raw.get("mode") != "singlepoint" or raw.get("near_static_dt_ps") != 1e-9:
        raise ValueError("Previous successful case lacks a collected near-static singlepoint result")
    identity = raw.get("engine", {})
    if identity.get("module") != "poetry.cu_gala" or identity.get("sha256") != state["expected_engine_sha256"]:
        raise ValueError("Previous successful case native binary SHA256 differs from the expected engine")
    if raw.get("electrostatics") != plan["electrostatics"]:
        raise ValueError("Previous successful case electrostatics mode differs")
    process = previous_row.get("process", {})
    if process.get("returncode") != 0 or process.get("timed_out") is not False:
        raise ValueError("Previous successful case lacks a successful native process record")
    snapshots = raw.get("snapshots", [])
    if len(snapshots) != 1 or snapshots[0].get("step") != 1 or snapshots[0].get("xml_time_step") != 1:
        raise ValueError("Previous successful case snapshot count/timestep differs")
    snapshot = snapshots[0]
    if Path(snapshot["xml_file"]).name != "singlepoint.xml":
        raise ValueError("Previous singlepoint snapshot names an unexpected XML file")
    step, arrays = _xml_snapshot(paths["singlepoint.xml"])
    if step != 1 or canonical(arrays) != canonical(snapshot["xml_arrays"]):
        raise ValueError("Previous raw snapshot arrays differ from the hashed snapshot XML")
    potential = [row[0] for row in arrays.get("potential", []) if len(row) == 1]
    if len(potential) != len(model["atoms"]) or canonical(potential) != canonical(snapshot["per_atom_potential_kj_mol"]):
        raise ValueError("Previous per-atom potential differs from snapshot XML")
    if not math.isfinite(float(snapshot["potential_kj_mol"])) or math.fsum(potential) != snapshot["potential_kj_mol"]:
        raise ValueError("Previous potential total differs from hashed per-atom values")
    # Preserve every inventoried artifact from this measured case, including
    # the original comparison/log; current comparison.json is written afresh.
    evidence = Path(directory) / "prior_evidence"
    evidence.mkdir()
    copied = {}
    for relative, path in paths.items():
        target = evidence / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
        copied[relative] = {"bytes": target.stat().st_size, "sha256": digest(target)}
    return {"raw": deepcopy(raw), "source_directory": str(source),
            "files": copied, "previous_process": process, "native_process_executed": False,
            "canonical_model_identical": True, "model_xml_identical": True,
            "adapter_semantics_identical": True, "expected_engine_sha256": state["expected_engine_sha256"],
            "meaning": "Prior measured data rechecked with the current formula and bounds; no new native process for this case."}
