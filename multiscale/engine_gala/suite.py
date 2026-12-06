"""One consolidated, bounded PyGAMD numerical/initialization/restart batch."""
from __future__ import annotations

from copy import deepcopy
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

from multiscale.forcefield.numeric import MODEL_SCHEMA, UNITS
from .adapter import prepare_model
from .reference import evaluate
from .resume import checked_sha, load_resume, load_candidate


def fixtures():
    """Kernel fixtures are mathematical tests, not new PI/EP parameter claims."""
    def base(name, n=4):
        points = [[0.11, 0.09, 0.04], [0.29, 0.12, 0.02],
                  [0.38, 0.29, 0.07], [0.57, 0.34, 0.19]]
        return {"schema": MODEL_SCHEMA, "units": dict(UNITS), "name": name,
                "diagnostic_fixture": True, "parameter_coverage_complete": True,
                "atoms": [{"id": i, "uid": f"test:{i}", "element": "C", "mass": 12.0,
                           "charge": 0.0, "sigma": 0.3, "epsilon": 0.0} for i in range(n)],
                "positions_nm": points[:n], "box_nm": [4.0] * 3,
                "settings": {"combination_rule": "geometric", "fudge_lj": 0.5,
                             "fudge_qq": 0.5, "coulomb_constant": 138.935456,
                             "cutoff_nm": 1.6},
                "interactions": {k: [] for k in ("bonds", "angles", "propers", "impropers")},
                "exclusions": [], "pairs14": [], "blockers": [],
                "forcefield_ready": False, "md_ready": False}

    def term(ids, f, p):
        return {"atoms": ids, "function": f, "parameters": p,
                "parameter_id": "kernel_fixture_only"}
    cases = []
    m = base("harmonic_bond", 2)
    m["interactions"]["bonds"] = [term([0, 1], 1, [0.15, 200000.0])]
    cases.append(m)
    m = base("harmonic_angle", 3)
    m["interactions"]["angles"] = [term([0, 1, 2], 1, [109.5, 400.0])]
    cases.append(m)
    m = base("rb_with_odd_and_fourth_terms")
    m["interactions"]["propers"] = [term([0, 1, 2, 3], 3, [1.2, 2.1, -3.4, 0.7, 0.35, 0.0])]
    cases.append(m)
    m = base("periodic_signed_fourier_sum")
    m["interactions"]["propers"] = [term([0, 1, 2, 3], 9, [0, -1.3, 1]),
                                      term([0, 1, 2, 3], 9, [180, 2.7, 2]),
                                      term([0, 1, 2, 3], 9, [0, 0.8, 3]),
                                      term([0, 1, 2, 3], 9, [180, -0.4, 4])]
    cases.append(m)
    m = base("periodic_star_improper")
    # No sorting/canonicalization of this ordered source quadruple.
    m["interactions"]["impropers"] = [term([1, 0, 3, 2], 4, [180, 3.2, 2])]
    cases.append(m)
    m = base("explicit_zero")
    m["interactions"]["propers"] = [term([0, 1, 2, 3], 3, [0.0] * 6)]
    cases.append(m)
    m = base("ordinary_lj_coulomb", 2)
    m["positions_nm"][1] = [0.53, 0.19, 0.13]
    m["atoms"][0].update(charge=0.27, sigma=0.29, epsilon=0.4)
    m["atoms"][1].update(charge=-0.19, sigma=0.34, epsilon=0.7)
    cases.append(m)
    m = deepcopy(m)
    m["name"] = "explicit_exclusion"
    m["exclusions"] = [[0, 1]]
    cases.append(m)
    m = base("restored_scaled_14")
    for i, atom in enumerate(m["atoms"]):
        atom.update(charge=[0.23, -0.11, 0.17, -0.29][i], epsilon=0.3 + i * 0.1)
    m["exclusions"] = [[i, j] for i in range(4) for j in range(i + 1, 4)]
    m["pairs14"] = [{"atoms": [0, 3], "scale_lj": 0.5, "scale_qq": 0.5}]
    cases.append(m)
    m = deepcopy(m)
    m["name"] = "combined_short_restart"
    m["interactions"]["bonds"] = [term([0, 1], 1, [0.18, 180000.0]),
                                     term([1, 2], 1, [0.19, 190000.0]),
                                     term([2, 3], 1, [0.22, 200000.0])]
    m["interactions"]["angles"] = [term([0, 1, 2], 1, [117.0, 300.0]),
                                      term([1, 2, 3], 1, [118.0, 350.0])]
    m["interactions"]["propers"] = [term([0, 1, 2, 3], 3, [1.0, 2.0, -1.0, 0.5, 0.0, 0.0])]
    cases.append(m)
    m = deepcopy(m)
    m["name"] = "bonded_across_periodic_boundary"
    # One central chain crosses the +L/2 boundary after XML wrapping.
    # The reference evaluates exact engine readback positions with the box.
    m["positions_nm"] = [[p[0] + 1.73, p[1], p[2]] for p in m["positions_nm"]]
    cases.append(m)
    # Neutral periodic Ewald reference with both ordinary and excluded pairs.
    # Explicit special-pair restoration tests reciprocal exclusion correction.
    m = base("periodic_ewald_exclusion_and_14")
    m["positions_nm"] = [[-0.73, -0.31, -0.24], [-0.24, 0.09, 0.15],
                          [0.46, 0.21, -0.11], [1.13, -0.27, 0.42]]
    for i, atom in enumerate(m["atoms"]):
        atom.update(charge=[0.31, -0.19, 0.27, -0.39][i], epsilon=0.1 + i * 0.03)
    m["settings"]["electrostatics"] = "periodic_pppm"
    m["settings"]["pppm_mesh"] = [64, 64, 64]
    m["settings"]["pppm_order"] = 5
    m["exclusions"] = [[0, 1], [1, 2], [0, 3]]
    m["pairs14"] = [{"atoms": [0, 3], "scale_lj": 0.5, "scale_qq": 0.5}]
    cases.append(m)
    return cases


def _json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def _process(directory, *, gpu="0", mode="singlepoint", restart_xml=None, timeout=180,
             expected_engine_sha256=None):
    directory = Path(directory).resolve()
    request_path = directory / (mode + "_request.json")
    response = directory / (mode + "_raw.json")
    request = {"directory": str(directory), "response": str(response), "gpu": str(gpu), "mode": mode}
    if expected_engine_sha256 is not None:
        request["expected_engine_sha256"] = checked_sha(expected_engine_sha256)
    if restart_xml:
        request["restart_xml"] = str(restart_xml)
        request["restart_xml_sha256"] = hashlib.sha256(Path(restart_xml).read_bytes()).hexdigest()
    _json(request_path, request)
    env = os.environ.copy()
    source = str(Path(__file__).resolve().parents[2])
    env["PYTHONPATH"] = source + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    command = [sys.executable, "-B", "-m", "multiscale.engine_gala.worker", str(request_path)]
    timed_out = False
    with (directory / (mode + ".log")).open("wb") as stream:
        try:
            proc = subprocess.run(command, cwd=directory, env=env, stdout=stream,
                                  stderr=subprocess.STDOUT, timeout=timeout)
            code = proc.returncode
        except subprocess.TimeoutExpired:
            timed_out, code = True, None
    raw = json.loads(response.read_text()) if response.exists() else {"outputs_collected": False}
    identity_ok = expected_engine_sha256 is None or raw.get("engine", {}).get("sha256") == expected_engine_sha256
    if raw.get("outputs_collected") is True and not identity_ok:
        raw = {**raw, "error": "Returned native binary SHA256 differs from the requested engine"}
    return {"returncode": code, "timed_out": timed_out, "raw": raw,
            "ok": code == 0 and raw.get("outputs_collected") is True and identity_ok}


def compare_snapshot(model, raw, snapshot):
    positions = np.asarray(snapshot["positions_nm"], dtype=float)
    reference = evaluate(model, positions, ewald_kappa=raw.get("ewald_kappa_nm_inv"))
    expected = np.asarray(reference["forces_kj_mol_nm"])
    observed = np.asarray(snapshot["forces_kj_mol_nm"])
    if expected.shape != observed.shape or not np.isfinite(observed).all():
        raise ValueError("Incomplete/nonfinite engine force readback")
    e_ref, e_obs = reference["potential_kj_mol"], float(snapshot["potential_kj_mol"])
    periodic = model.get("settings", {}).get("electrostatics") == "periodic_pppm"
    # Fixed beforehand. The mesh check permits its expected interpolation error.
    e_atol, e_rtol = (0.005, 2e-4) if periodic else (0.002, 2e-5)
    f_atol, f_rtol = (0.025, 3e-4) if periodic else (0.02, 2e-4)
    energy_tolerance = e_atol + e_rtol * abs(e_ref)
    force_tolerance = f_atol + f_rtol * np.abs(expected)
    difference = observed - expected
    failed = np.argwhere(np.abs(difference) > force_tolerance)
    energy_ok = abs(e_obs - e_ref) <= energy_tolerance
    # Separate XML and BasicInfo readback must have the same unsorted atom order.
    xml_pos = np.asarray(snapshot["xml_arrays"].get("position", []), dtype=float)
    xml_force = np.asarray(snapshot["xml_arrays"].get("force", []), dtype=float)
    order_ok = xml_pos.shape == positions.shape and xml_force.shape == observed.shape
    if order_ok:
        order_ok = bool(np.allclose(xml_pos, positions, atol=1e-9, rtol=1e-9)
                        and np.allclose(xml_force, observed, atol=1e-7, rtol=1e-8))
    result = {
        "ok": bool(energy_ok and len(failed) == 0 and order_ok),
        "energy_ok": bool(energy_ok), "force_ok": len(failed) == 0,
        "readback_order_consistent": order_ok,
        "potential_observed_kj_mol": e_obs, "potential_reference_kj_mol": e_ref,
        "potential_difference_kj_mol": e_obs - e_ref,
        "energy_tolerance_kj_mol": energy_tolerance,
        "force_max_abs_error_kj_mol_nm": float(np.max(np.abs(difference))),
        "force_rms_error_kj_mol_nm": float(np.sqrt(np.mean(difference * difference))),
        "force_failed_components": len(failed), "force_components_checked": int(expected.size),
        "first_failed_components": [{"atom_0based": int(i), "axis": int(a),
                                     "observed": observed[i, a], "expected": expected[i, a],
                                     "tolerance": force_tolerance[i, a]} for i, a in failed[:40]],
        "fixed_tolerances": {"energy_atol": e_atol, "energy_rtol": e_rtol,
                             "force_atol": f_atol, "force_rtol": f_rtol},
        "reference": reference,
        "formula_scope": "periodic Ewald with exclusions and explicit 1-4" if periodic else "diagnostic direct Coulomb; no production long-range approval",
    }
    return result


def compare_singlepoint(model, raw):
    """Re-evaluate numerical values AND near-static displacement for either path."""
    if raw.get("mode") != "singlepoint" or raw.get("near_static_dt_ps") != 1e-9 or len(raw.get("snapshots", [])) != 1:
        raise ValueError("Expected one collected near-static singlepoint snapshot")
    snapshot = raw["snapshots"][0]
    comparison = compare_snapshot(model, raw, snapshot)
    delta = np.asarray(snapshot["positions_nm"]) - np.asarray(model["positions_nm"])
    box = np.asarray(model["box_nm"])
    delta -= box * np.floor(delta / box + 0.5)
    max_move = float(np.max(np.abs(delta)))
    # Identical predeclared bound for fresh and previously measured results.
    displacement_limit = 2e-6
    displacement_ok = max_move <= displacement_limit
    comparison["near_static_max_coordinate_change_nm"] = max_move
    comparison["near_static_change_limit_nm"] = displacement_limit
    comparison["near_static_change_ok"] = displacement_ok
    comparison["ok"] = comparison["ok"] and displacement_ok
    return comparison


def run_suite(output, *, gpu="0", extra_models=None, execute_engine=True, timeout=180,
              resume_from=None, expected_engine_sha256=None):
    """Prepare all fixtures and run them serially, retaining each failure.

    extra_models is a sequence of canonical model dictionaries or JSON paths.
    execute_engine=False is only a local preparation check and can never pass
    engine_energy_force_validated. Existing output is never overwritten.
    resume_from points to the original run's engine_checks directory. Only
    unchanged no-exclusion successes with verified source bytes can be reused.
    """
    out = Path(output).resolve()
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("Validation output must be new/empty")
    out.mkdir(parents=True, exist_ok=True)
    if expected_engine_sha256 is not None:
        checked_sha(expected_engine_sha256)
    resume = load_resume(resume_from, expected_engine_sha256) if resume_from is not None and execute_engine else None
    models = fixtures()
    for entry in extra_models or []:
        m = json.loads(Path(entry).read_text()) if isinstance(entry, (str, Path)) else deepcopy(entry)
        models.append(m)
    summary = {"schema": "multiscale.gala_acceptance_batch.v1", "cases": [],
               "engine_energy_force_validated": False, "short_restart_validated": False,
               "forcefield_ready": False, "md_ready": False,
               "production_run_performed": False, "gromacs_required": False,
               "engine_execution_requested": bool(execute_engine), "engine_executed": False,
               "reused_case_count": 0, "executed_case_count": 0, "native_process_count": 0,
               "resume_from": str(Path(resume_from).resolve()) if resume_from is not None else None,
               "expected_engine_sha256": expected_engine_sha256,
               "resume_disabled_in_prepare_only": bool(resume_from is not None and not execute_engine)}
    for index, model in enumerate(models):
        name = str(model.get("name", model.get("reference_model", f"model_{index}")))
        safe_name = "".join(c if c.isalnum() or c in "_-" else "_" for c in name)
        directory = out / (f"{index:02d}_" + safe_name)
        directory.mkdir()
        _json(directory / "numeric_model.json", model)
        row = {"name": name, "directory": directory.name, "ok": False, "preparation_ok": False}
        summary["cases"].append(row)
        print(f"PyGAMD batch: {index + 1}/{len(models)} {name}", flush=True)
        try:
            plan = prepare_model(model, directory, allow_diagnostic_fixture=True)
            row["prepared"] = True
            row["atom_count"] = plan["atom_count"]
            if model.get("settings", {}).get("electrostatics") != "periodic_pppm":
                _json(directory / "reference_at_input.json", evaluate(model))
            row["preparation_ok"] = True
            if not execute_engine:
                row["status"] = "prepared_only_engine_not_executed"
                continue
            prior = load_candidate(resume, name, model, directory, plan) if resume is not None else None
            if prior is not None:
                raw = prior.pop("raw")
                _json(directory / "reuse_evidence.json", prior)
                row["process"] = {"executed": False, "returncode": None, "timed_out": False,
                                  "ok": True, "meaning": "Verified prior result; no new native process"}
                row["native_process_executed"] = False
                row["reused_from"] = prior["source_directory"]
            else:
                summary["executed_case_count"] += 1
                summary["native_process_count"] += 1
                summary["engine_executed"] = True
                row["native_process_executed"] = True
                process = _process(directory, gpu=gpu, timeout=timeout,
                                   expected_engine_sha256=expected_engine_sha256)
                row["process"] = {k: process[k] for k in ("returncode", "timed_out", "ok")}
                row["process"]["executed"] = True
                if not process["ok"]:
                    row["error"] = process["raw"].get("error", "Worker failed or timed out")
                    row["status"] = "failed"
                    continue
                raw = process["raw"]
            comparison = compare_singlepoint(model, raw)
            _json(directory / "comparison.json", comparison)
            row["ok"] = comparison["ok"]
            row["energy_ok"] = comparison["energy_ok"]
            row["force_ok"] = comparison["force_ok"]
            row["engine"] = raw["engine"]
            row["status"] = ("passed_reused" if prior is not None else "passed") if row["ok"] else "numerical_mismatch"
            if prior is not None and row["ok"]:
                summary["reused_case_count"] += 1
            if name == "combined_short_restart" and row["ok"]:
                summary["native_process_count"] += 1
                short = _process(directory, gpu=gpu, mode="short", timeout=timeout,
                                 expected_engine_sha256=expected_engine_sha256)
                row["short_process_ok"] = short["ok"]
                if short["ok"]:
                    first, end = short["raw"]["snapshots"]
                    summary["native_process_count"] += 1
                    restart = _process(directory, gpu=gpu, mode="restart", restart_xml=first["xml_file"], timeout=timeout,
                                       expected_engine_sha256=expected_engine_sha256)
                    row["restart_process_ok"] = restart["ok"]
                    if restart["ok"]:
                        resumed = restart["raw"]["snapshots"][0]
                        checks = [compare_snapshot(model, short["raw"], first),
                                  compare_snapshot(model, short["raw"], end),
                                  compare_snapshot(model, restart["raw"], resumed)]
                        pos_err = float(np.max(np.abs(np.asarray(end["positions_nm"]) - np.asarray(resumed["positions_nm"]))))
                        force_err = float(np.max(np.abs(np.asarray(end["forces_kj_mol_nm"]) - np.asarray(resumed["forces_kj_mol_nm"]))))
                        # Kinetic energy uses exact stored mass and XML velocity,
                        # avoiding any undocumented per-particle ComputeInfo normalization.
                        def total_energy(snap):
                            velocity = np.asarray(snap["xml_arrays"]["velocity"])
                            masses = np.array([a["mass"] for a in model["atoms"]])
                            return snap["potential_kj_mol"] + float(np.sum(masses[:, None] * velocity ** 2) / 2)
                        e0 = evaluate(model)["potential_kj_mol"]
                        e16, e32 = total_energy(first), total_energy(end)
                        drift = max(abs(e16 - e0), abs(e32 - e0))
                        drift_limit = 0.002 + 0.0005 * abs(e0)
                        restart_ok = all(c["ok"] for c in checks) and pos_err <= 2e-6 and force_err <= 0.05 and drift <= drift_limit
                        report = {"ok": bool(restart_ok), "comparisons": checks,
                                  "continuous_vs_restart_position_max_nm": pos_err,
                                  "continuous_vs_restart_force_max_kj_mol_nm": force_err,
                                  "total_energy_initial_kj_mol": e0,
                                  "total_energy_16_kj_mol": e16, "total_energy_32_kj_mol": e32,
                                  "max_energy_drift_kj_mol": drift, "energy_drift_limit_kj_mol": drift_limit,
                                  "steps": 32, "dt_ps": 1e-5,
                                  "meaning": "Small-system initialization/integration/XML restart only; not bulk equilibration."}
                        _json(directory / "short_restart_comparison.json", report)
                        summary["short_restart_validated"] = bool(restart_ok)
        except Exception as exc:
            row["status"] = "failed"
            row["error"] = f"{type(exc).__name__}: {exc}"
        finally:
            _json(out / "summary.json", summary)
    summary["engine_energy_force_validated"] = bool(execute_engine and summary["cases"] and all(r["ok"] for r in summary["cases"]))
    summary["preparation_ok"] = bool(summary["cases"] and all(r["preparation_ok"] for r in summary["cases"]))
    summary["batch_passed"] = summary["engine_energy_force_validated"] and summary["short_restart_validated"]
    summary["meaning"] = "Target validation of these explicit models and kernels only; forcefield/full-case physical validation remains separate."
    _json(out / "summary.json", summary)
    return summary
