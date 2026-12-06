"""Verify a retained full AA checkpoint before continuing native dynamics."""
from __future__ import annotations

import json
import math
from pathlib import Path, PurePosixPath
import shutil

import numpy as np

from multiscale.core.records import file_hash, write_json
from .full_system import topology_signature, check_particle_parameters, geometry, KB
from .worker import _read_xml


def verified(root, inventory, relative):
    relative = str(relative)
    rel = Path(relative)
    path = (root / rel).resolve()
    if rel.is_absolute() or ".." in rel.parts or "\\" in relative or not path.is_relative_to(root):
        raise ValueError("Unsafe previous full-run evidence path")
    if relative not in inventory or not path.is_file() or (root / rel).is_symlink():
        raise ValueError("Missing inventoried full-run evidence: " + relative)
    record = inventory[relative]
    if path.stat().st_size != record["bytes"] or file_hash(path) != record["sha256"]:
        raise ValueError("Previous full-run evidence checksum mismatch: " + relative)
    return path


def load_previous(previous):
    root = Path(previous).resolve()
    inventory = json.loads((root / "return_inventory.json").read_text(encoding="utf-8"))
    if not inventory:
        raise ValueError("Previous full-run inventory is empty")
    for relative in inventory:
        verified(root, inventory, relative)
    for name in ("status.json", "preparation.json", "package_check.json", "accepted_11_review.json", "input_hashes.json"):
        verified(root, inventory, name)
    package = json.loads((root / "package_check.json").read_text())
    accepted = json.loads((root / "accepted_11_review.json").read_text(encoding="utf-8"))
    status = json.loads((root / "status.json").read_text())
    if (package.get("package_integrity") is not True or not accepted.get("energy_force_validated")
            or not accepted.get("short_restart_validated") or status.get("preparation_completed") is not True):
        raise ValueError("Previous full run lacks accepted preparation and small-engine evidence")
    return {"root": root, "inventory": inventory, "accepted": accepted,
            "inventory_sha256": file_hash(root / "return_inventory.json"), "status": status}


def prepare_checkpoint(previous, case, model, directory, request):
    root, inventory = previous["root"], previous["inventory"]
    prefix = "full_cases/" + case + "/"
    candidates = [name for name in ("result.json", "collected_result.json", "progress.json") if prefix + name in inventory]
    if not candidates:
        raise ValueError("Previous case has no native checkpoint record")
    result = json.loads(verified(root, inventory, prefix + candidates[0]).read_text(encoding="utf-8"))
    checkpoint = result.get("last_checkpoint")
    if not checkpoint or result.get("engine", {}).get("sha256") != request["expected_engine_sha256"]:
        raise ValueError("Previous checkpoint is absent or uses a different native binary")
    if "restart_audit" in result and result["restart_audit"].get("ok") is not True:
        raise ValueError("Previous native restart audit failed; its new checkpoint cannot replace the accepted source")
    directory = Path(directory)
    old_plan = json.loads(verified(root, inventory, prefix + "adapter_plan.json").read_text())
    new_plan = json.loads((directory / "adapter_plan.json").read_text())
    if file_hash(directory / "model.xml") != new_plan["model_xml_sha256"]:
        raise ValueError("New original-model XML does not match its adapter plan")
    if old_plan != new_plan:
        raise ValueError("Cannot continue: the full numerical adapter plan changed")
    name = PurePosixPath(checkpoint["xml"].replace("\\", "/")).name
    xml = verified(root, inventory, prefix + name)
    coords = verified(root, inventory, prefix + "latest_coordinates.npz")
    if file_hash(xml) != checkpoint["sha256"] or file_hash(coords) != checkpoint["coordinates_sha256"]:
        raise ValueError("Checkpoint XML/NPZ differs from its native measurement record")
    if topology_signature(directory / "model.xml") != topology_signature(xml):
        raise ValueError("Checkpoint topology/order differs from the complete numerical model")
    check_particle_parameters(directory / "model.xml", xml)
    raw = _read_xml(xml)
    if raw["time_step"] != checkpoint["step"] or raw["time_step"] % 500:
        raise ValueError("Unexpected native checkpoint timestep")
    with np.load(coords, allow_pickle=False) as data:
        if data["uid"].tolist() != [a["uid"] for a in model["atoms"]] or int(data["step"]) != checkpoint["step"]:
            raise ValueError("Checkpoint atom UID/step mismatch")
        for xml_key, key in (("position", "xyz_nm"), ("velocity", "velocities_nm_ps"),
                             ("force", "forces_kj_mol_nm"), ("potential", "potential_kj_mol"), ("image", "images")):
            if not np.array_equal(np.asarray(raw["arrays"][xml_key]), data[key]):
                raise ValueError("Checkpoint XML/NPZ arrays disagree: " + key)
        xyz, force, velocity = data["xyz_nm"].copy(), data["forces_kj_mol_nm"].copy(), data["velocities_nm_ps"].copy()
    measured = {"geometry": geometry(model, xyz), "force_max_kj_mol_nm": float(np.linalg.norm(force, axis=1).max()),
                "potential_xml_sum_kj_mol": math.fsum(r[0] for r in raw["arrays"]["potential"]),
                "kinetic_temperature_K_3N_dof": float(np.sum(np.array([a["mass"] for a in model["atoms"]])[:, None] * velocity**2)
                                                       / (3 * len(model["atoms"]) * KB))}
    for key in ("force_max_kj_mol_nm", "kinetic_temperature_K_3N_dof"):
        if not math.isclose(measured[key], checkpoint[key], rel_tol=1e-9, abs_tol=1e-9):
            raise ValueError("Previous checkpoint diagnostics disagree: " + key)
    if not math.isclose(measured["potential_xml_sum_kj_mol"], checkpoint["potential_kj_mol"], rel_tol=2e-5, abs_tol=.02):
        raise ValueError("Checkpoint total energy differs from its per-atom sum")
    for key, value in measured["geometry"].items():
        if not math.isclose(value, checkpoint["geometry"][key], rel_tol=1e-7, abs_tol=1e-9):
            raise ValueError("Checkpoint geometry diagnostics disagree: " + key)
    # Release 12 only marked this flag after reaching its 300 K endpoint.
    # Release 13 records the checkpoint integrator/target explicitly.
    target = checkpoint.get("target_temperature_K")
    warm = checkpoint.get("kind") == "langevin"
    at_300K = (warm and target == 300) or (result.get("nvt_smoke_completed") is True and target is None)
    mode = "nvt" if at_300K else "warm" if warm else "quench"
    if mode != "quench":
        temperature = target if warm else 300
        restart_dt = checkpoint.get("dt_ps")
        if restart_dt is None:
            matching = [r for r in result.get("protocol", []) if r.get("kind") == "langevin"
                        and r.get("temperature_K") == temperature and r.get("name") == Path(name).stem]
            if len(matching) != 1:
                raise ValueError("Saved Langevin checkpoint lacks a unique temperature/timestep record")
            restart_dt = matching[0]["dt_ps"]
        if temperature not in {10, 100, 300} or restart_dt not in {.0001, .0002}:
            raise ValueError("Unsupported saved native Langevin protocol")
    else:
        restart_dt = checkpoint.get("dt_ps", .0002)
    shutil.copyfile(xml, directory / "resume.xml")
    shutil.copyfile(coords, directory / "resume_coordinates.npz")
    updated = {**request, "restart_xml": str((directory / "resume.xml").resolve()),
               "restart_xml_sha256": file_hash(xml), "restart_coordinates_sha256": file_hash(coords),
               "restart_step": checkpoint["step"], "restart_mode": mode,
               "restart_dt_ps": restart_dt,
               "restart_force_state": "native_readback_to_recheck_without_force_writes",
               "restart_temperature_K": target if warm else 300 if at_300K else None,
               "previous_checkpoint": checkpoint}
    report = {"previous_run": str(root), "inventory_sha256": previous["inventory_sha256"],
              "inventory_files_verified": len(inventory), "checkpoint": checkpoint, "recomputed": measured,
              "resume_mode": mode, "topology_atom_parameters_and_arrays_verified": True,
              "forcefield_parameters_unchanged": True, "old_completed_status": result.get("completed"),
              "old_status_reclassified_as_passed": False}
    write_json(directory / "restart_review.json", report)
    write_json(directory / "request.json", updated)
    return updated, report
