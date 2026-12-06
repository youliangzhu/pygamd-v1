"""Re-evaluate completed full-case evidence before reusing its native run."""
from __future__ import annotations

import json
import math
from pathlib import Path
import shutil

import numpy as np

from multiscale.core.records import file_hash, write_json
from multiscale.aa2cg.coordinates import project_coordinates as project
from .continuation import KB, assess_sampling, thermal_screen
from .full_resume import verified, load_previous


def case_result(previous, case):
    prefix = "full_cases/" + case + "/"
    for name in ("result.json", "collected_result.json", "progress.json"):
        if prefix + name in previous["inventory"]:
            path = verified(previous["root"], previous["inventory"], prefix + name)
            return json.loads(path.read_text(encoding="utf-8"))
    raise ValueError("Previous case lacks a native result record: " + case)


def checkpoint_source(previous, case):
    """Follow only a verified zero-step failed attempt to its intact source."""
    current, trail, visited = previous, [], set()
    for _ in range(8):
        root = current["root"]
        if root in visited: raise ValueError("Cycle in previous full-run checkpoint ancestry")
        visited.add(root)
        result = case_result(current, case)
        if result.get("last_checkpoint"):
            return current, trail
        prefix = "full_cases/" + case + "/"
        review_path = verified(root, current["inventory"], prefix + "restart_review.json")
        history_path = verified(root, current["inventory"], prefix + "history.jsonl")
        record = json.loads(review_path.read_text(encoding="utf-8"))
        source_step = record["checkpoint"]["step"]
        history = [json.loads(line) for line in history_path.read_text().splitlines() if line.strip()]
        preintegration_stages = {"same_state_native_restart_check", "restart_audit_finished",
                                 "restoring_saved_native_langevin_force"}
        if (result.get("stage") not in preintegration_stages
                or result.get("nvt_ps_executed_here", 0) != 0 or not history
                or any(row["step"] != source_step or row.get("nvt_ps_in_this_run", 0) != 0 for row in history)):
            raise ValueError("Cannot automatically fall back after an attempt with new integration steps")
        parent = load_previous(record["previous_run"])
        if parent["inventory_sha256"] != record["inventory_sha256"]:
            raise ValueError("Parent full-run inventory differs from the failed attempt's restart review")
        parent_result = case_result(parent, case)
        if parent_result.get("last_checkpoint", {}).get("sha256") != record["checkpoint"]["sha256"]:
            raise ValueError("Failed attempt does not identify its parent's exact native checkpoint")
        trail.append({"failed_attempt": str(root), "native_error": result.get("error"),
                      "integration_steps_executed": 0, "recovered_source": str(parent["root"]),
                      "source_checkpoint_sha256": record["checkpoint"]["sha256"]})
        current = parent
    raise ValueError("Too many checkpoint ancestry links")


def completed_source(previous, case):
    """A reused success still points to its original measured native run."""
    current, visited = previous, set()
    for _ in range(8):
        if current["root"] in visited: raise ValueError("Cycle in completed-case provenance")
        visited.add(current["root"])
        result = case_result(current, case)
        if result.get("native_process_executed_here") is not False:
            return current
        source = load_previous(result["reused_from"])
        if source["inventory_sha256"] != result["reuse_review"]["source_inventory_sha256"]:
            raise ValueError("Original completed-case inventory changed after reuse")
        current = source
    raise ValueError("Too many completed-case provenance links")


def recheck_completed(previous, case, model):
    root, inventory = previous["root"], previous["inventory"]
    prefix = "full_cases/" + case + "/"
    result = case_result(previous, case)
    if result.get("completed") is not True or result.get("nvt_smoke_completed") is not True:
        raise ValueError("Incomplete native result cannot be reused as completed")
    process = json.loads(verified(root, inventory, prefix + "process.json").read_text())
    if process.get("returncode") != 0 or process.get("timed_out") is not False:
        raise ValueError("Completed-case reuse requires a successful original native process")
    if result.get("engine", {}).get("sha256") != previous["accepted"]["expected_engine_sha256"]:
        raise ValueError("Completed case uses a different native binary")
    if result.get("restart_audit", {}).get("ok") is not True:
        raise ValueError("Completed case lacks a passed native restart audit")
    history = [json.loads(line) for line in verified(root, inventory, prefix + "history.jsonl").read_text().splitlines() if line.strip()]
    nvt = [row for row in history if row.get("phase") == "nvt_300K"]
    if not nvt: raise ValueError("Completed result has no NVT observations")
    minimum_r0 = min(r["parameters"][0] for r in model["interactions"]["bonds"])
    for index, row in enumerate(nvt):
        if (row["target_temperature_K"] != 300 or row["dt_ps"] != .0002
                or (index and row["step"] - nvt[index-1]["step"] != 500)
                or not math.isclose(row["nvt_ps_in_this_run"], (index+1)*.1, abs_tol=1e-8)):
            raise ValueError("Completed case has a changed or discontinuous NVT sampling schedule")
        for key in ("potential_kj_mol", "kinetic_kj_mol", "force_max_kj_mol_nm", "acceleration_displacement_max_nm"):
            if not math.isfinite(row[key]): raise ValueError("Nonfinite archived sampling value")
        expected_temp = 2 * row["kinetic_kj_mol"]/(3 * len(model["atoms"]) * KB)
        if not math.isclose(expected_temp, row["kinetic_temperature_K_3N_dof"], abs_tol=1e-8):
            raise ValueError("Archived kinetic energy and temperature disagree")
        screen = thermal_screen(row, minimum_r0)
        if screen != row["thermal_screen"] or not screen["ok"]:
            raise ValueError("Archived thermal screening does not pass re-evaluation")
    duration = len(nvt) * .1
    if not math.isclose(duration, result["nvt_ps_executed_here"], abs_tol=1e-8) or duration < result["requested_nvt_ps"]:
        raise ValueError("Completed case did not execute its requested NVT duration")
    assessment = assess_sampling(history, len(model["atoms"]))
    if assessment != result["sampling_assessment"] or not assessment["stable_sampling_window"]:
        raise ValueError("Completed case fails unchanged sampling-window criteria")
    checkpoint = result["last_checkpoint"]
    if checkpoint["step"] != nvt[-1]["step"]:
        raise ValueError("Final native checkpoint does not match the sampling endpoint")
    data_path = verified(root, inventory, prefix + "latest_coordinates.npz")
    if file_hash(data_path) != checkpoint["coordinates_sha256"]:
        raise ValueError("Completed case coordinate hash mismatch")
    mapping = json.loads(verified(root, inventory, prefix + "mapping.json").read_text(encoding="utf-8"))
    with np.load(data_path, allow_pickle=False) as data:
        if data["uid"].tolist() != [a["uid"] for a in model["atoms"]]:
            raise ValueError("Completed checkpoint UID order differs from its model")
        final_cg = project(model, data["xyz_nm"], mapping)
    structure = json.loads(verified(root, inventory, prefix + "structure_timeseries.json").read_text())
    with np.load(verified(root, inventory, prefix + "cg_timeseries.npz"), allow_pickle=False) as cg:
        centers, steps = cg["xyz_nm"], cg["steps"]
        if len(centers) != len(structure["frames"]) or steps.tolist() != [r["step"] for r in structure["frames"]]:
            raise ValueError("CG time-series frame count/steps disagree")
        if not len(steps) or steps[-1] != checkpoint["step"] or np.any(np.diff(steps) <= 0):
            raise ValueError("CG time series does not end at the native checkpoint or has repeated steps")
        if not np.isfinite(centers).all() or not np.allclose(centers[-1], final_cg, atol=1e-9, rtol=0):
            raise ValueError("Final CG frame differs from the native AA checkpoint projection")
        box = np.array(model["box_nm"])
        reference = np.asarray(mapping["reference_xyz_nm"])
        if not np.array_equal(cg["source_xyz_nm"], reference):
            raise ValueError("CG time series uses a different source CG")
        for xyz, row in zip(centers, structure["frames"]):
            delta = xyz-reference; delta -= box*np.rint(delta/box)
            distances = np.linalg.norm(delta, axis=1)
            for key, value in (("AA2CG_source_rms_nm", np.sqrt(np.mean(distances**2))),
                               ("AA2CG_source_max_nm", distances.max()),
                               ("AA2CG_source_p95_nm", np.quantile(distances, .95))):
                if not math.isclose(float(value), row[key], rel_tol=1e-9, abs_tol=1e-9):
                    raise ValueError("Archived CG projection statistic changed: " + key)
    return {"case": case, "source_run": str(root), "source_inventory_sha256": previous["inventory_sha256"],
            "completed_case_revalidated": True, "nvt_ps_previously_executed": duration,
            "sampling_assessment": assessment, "structural_frames_checked": len(structure["frames"]),
            "new_native_process_executed": False, "old_result_rewritten": False,
            "forcefield_ready": False, "md_ready": False, "equilibrated": False}


def copy_completed(previous, case, directory, review):
    """Preserve measured artifacts; clearly label derived reuse metadata."""
    directory = Path(directory)
    prefix = "full_cases/" + case + "/"
    renamed = {name: "prior_" + name for name in ("result.json", "collected_result.json", "process.json",
               "progress.json", "request.json", "restart_review.json", "preparation_summary.json")}
    for relative in previous["inventory"]:
        if not relative.startswith(prefix): continue
        name = relative[len(prefix):]
        source = verified(previous["root"], previous["inventory"], relative)
        destination = directory / renamed.get(name, name)
        if destination.exists():
            if name in {"adapter_plan.json", "mapping.json", "initial_structure.json"}:
                if json.loads(destination.read_text(encoding="utf-8")) != json.loads(source.read_text(encoding="utf-8")):
                    raise ValueError("Current completed-case preparation changed: " + name)
                continue
            if name == "resume_coordinates.npz":
                # Current checked resume input is the final 13 state. The old
                # file was its starting 12 state; preserve it under its origin.
                destination = directory / "prior_resume_coordinates.npz"
            else:
                raise ValueError("Unexpected existing completed-case output: " + name)
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, destination)
    original = case_result(previous, case)
    checkpoint = dict(original["last_checkpoint"])
    checkpoint["xml"] = str((directory / Path(checkpoint["xml"].replace("\\", "/")).name).resolve())
    result = {**original, "reused_from": str(previous["root"]), "native_process_executed_here": False,
              "nvt_ps_previously_executed": original["nvt_ps_executed_here"], "nvt_ps_executed_here": 0.,
              "last_checkpoint": checkpoint, "reuse_review": review}
    process = {"executed": False, "returncode": None, "timed_out": False, "termination": "verified_reuse",
               "source_native_process": json.loads((directory / "prior_process.json").read_text())}
    result["process"] = process
    write_json(directory / "result.json", result)
    write_json(directory / "collected_result.json", result)
    write_json(directory / "process.json", process)
    write_json(directory / "reuse_review.json", review)
    return result
