"""Continue retained full AA states with the existing native integrators."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import shutil
import sys
import traceback
import xml.etree.ElementTree as ET

import numpy as np

from .full_system import (KB, load_model, geometry, heating_gate, native_forces,
                          topology_signature, check_particle_parameters)
from .worker import _durable_json, _read_xml


def geometry_bounds(stats):
    g = stats["geometry"]
    return g["minimum_bond_nm"] >= .065 and g["bond_error_max_nm"] <= .06 and g["bond_error_p99_nm"] <= .025


def thermal_screen(stats, minimum_r0):
    """Finite-T numerical screening, separate from the zero-velocity force gate.

    Forces fluctuate at finite temperature. Screen the acceleration displacement
    relative to a bond length, rather than requiring a minimization force norm.
    This is a bounded integration check, not a force-field validity claim.
    """
    reasons = []
    if not geometry_bounds(stats): reasons.append("bond_geometry_outside_declared_bounds")
    if not 0 <= stats["kinetic_temperature_K_3N_dof"] <= 1500: reasons.append("temperature_outside_sanity_bounds")
    if not 0 <= stats["acceleration_displacement_max_nm"] <= .01 * minimum_r0:
        reasons.append("force_acceleration_displacement_exceeds_1_percent_minimum_bond_r0")
    return {"ok": not reasons, "reasons": reasons,
            "acceleration_displacement_limit_nm": .01 * minimum_r0,
            "force_max_is_diagnostic_not_minimization_gate": True}


def assess_sampling(samples, atom_count, temperature=300.0):
    rows = [r for r in samples if r.get("phase") == "nvt_300K"]
    tail = rows[len(rows)//2:]
    half = len(tail)//2
    report = {"stable_sampling_window": False, "samples": len(rows), "assessment_samples": len(tail),
              "equilibrated": False, "physical_equivalence_established": False,
              "policy": "Two halves of the final half of this run; temperature mean within 10%, energy mean change per atom <= 0.1 kBT"}
    if half < 10:
        report["reason"] = "too_few_monitoring_samples"
        return report
    blocks = []
    for block in (tail[:half], tail[half:]):
        t = np.array([r["kinetic_temperature_K_3N_dof"] for r in block])
        e = np.array([r["potential_kj_mol"] for r in block])
        blocks.append({"step_first": block[0]["step"], "step_last": block[-1]["step"], "samples": len(block),
                       "temperature_mean_K": float(t.mean()), "temperature_std_K": float(t.std()),
                       "potential_mean_kj_mol": float(e.mean()), "potential_std_kj_mol": float(e.std()),
                       "force_max_kj_mol_nm": max(r["force_max_kj_mol_nm"] for r in block),
                       "all_thermal_screens_passed": all(r["thermal_screen"]["ok"] for r in block)})
    change = abs(blocks[1]["potential_mean_kj_mol"] - blocks[0]["potential_mean_kj_mol"]) / atom_count
    limit = .1 * KB * temperature
    report.update(blocks=blocks, energy_mean_change_per_atom_kj_mol=change,
                  energy_mean_change_limit_per_atom_kj_mol=limit,
                  stable_sampling_window=bool(change <= limit and all(.9 * temperature <= b["temperature_mean_K"] <= 1.1 * temperature
                                                                      and b["all_thermal_screens_passed"] for b in blocks)))
    return report


def restart_audit(previous, current, old_arrays, new_arrays):
    pos = float(np.max(np.abs(np.asarray(old_arrays["xyz_nm"]) - new_arrays["position"])))
    vel = float(np.max(np.abs(np.asarray(old_arrays["velocities_nm_ps"]) - new_arrays["velocity"])))
    old_f = np.asarray(old_arrays["forces_kj_mol_nm"])
    difference = np.abs(old_f - new_arrays["force"])
    # Actual accepted-binary EP readback agrees with fresh run(0) physical
    # forces (maximum difference 0.00159). Do not infer a hidden bath state
    # from a different source snapshot, or write forces into BasicInfo.
    failed = int(np.count_nonzero(difference > .05 + 3e-4 * np.abs(old_f)))
    e = abs(previous["potential_kj_mol"] - current["potential_kj_mol"])
    tolerance = .05 + 2e-5 * abs(previous["potential_kj_mol"])
    return {"ok": bool(pos <= 2e-6 and vel <= 2e-6 and failed == 0 and e <= tolerance),
            "positions_max_difference_nm": pos, "velocities_max_difference_nm_ps": vel,
            "force_max_difference_kj_mol_nm": float(difference.max()), "failed_force_components": failed,
            "energy_difference_kj_mol": e, "energy_tolerance_kj_mol": tolerance,
            "force_comparison_policy": "saved native readback compared with freshly initialized native force; no force writes",
            "saved_native_total_force_restored": False, "force_restoration_calls": 0,
            "bitwise_stochastic_trajectory_equivalence_claimed": False,
            "new_integration_steps": 0, "meaning": "Same-state native force/energy compatibility check; positions and velocities preserved"}


def execute(request):
    out = Path(request["directory"])
    nvt_steps = int(round(request["nvt_ps"] / .0002))
    if (request["restart_mode"] not in {"quench", "warm", "nvt"} or nvt_steps < 500 or nvt_steps % 500
            or not math.isclose(nvt_steps * .0002, request["nvt_ps"], abs_tol=1e-9)
            or request["max_relax_steps"] < 1500 or request["max_relax_steps"] % 500):
        raise ValueError("Invalid continuation duration, relaxation budget or restart mode")
    state = {"schema": "multiscale.full_aa_continuation.v1", "case": request["case"], "completed": False,
             "forcefield_ready": False, "md_ready": False, "equilibrated": False, "snapshots": [],
             "full_case_relaxation_executed": False, "heating_gate_passed": request["restart_mode"] != "quench",
             "nvt_smoke_completed": False, "continued_from_step": request["restart_step"],
             "requested_nvt_ps": request["nvt_ps"], "nvt_ps_executed_here": 0.0}

    def progress(stage, **details):
        state.update(stage=stage, details=details)
        _durable_json(out / "progress.json", state)

    source, xml, original = Path(request["source_model"]), Path(request["restart_xml"]), out / "model.xml"
    for path, expected in ((source, request["source_model_sha256"]), (xml, request["restart_xml_sha256"]),
                           (out / "adapter_plan.json", request["plan_sha256"]),
                           (out / "resume_coordinates.npz", request["restart_coordinates_sha256"])):
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("Continuation input checksum changed: " + path.name)
    model = load_model(source)
    plan = json.loads((out / "adapter_plan.json").read_text())
    if topology_signature(original) != topology_signature(xml):
        raise ValueError("Restart topology/order differs from full original model")
    check_particle_parameters(original, xml)
    progress("before_engine_import")
    saved_argv = sys.argv[:]
    try:
        sys.argv = ["multiscale-full-continue", "--gpu", request["gpu"]]
        from poetry import cu_gala as gala
    finally:
        sys.argv = saved_argv
    binary = Path(gala.__file__)
    identity = {"module": gala.__name__, "path": str(binary), "bytes": binary.stat().st_size,
                "sha256": hashlib.sha256(binary.read_bytes()).hexdigest()}
    if identity["sha256"] != request["expected_engine_sha256"]:
        raise ValueError("Native engine differs from accepted source checkpoint")
    state["engine"] = identity
    info = gala.AllInfo(gala.XMLReader(str(xml)), gala.PerformConfig(request["gpu"]))
    step = int(info.getInitTimestep())
    if step != request["restart_step"] or step % 500:
        raise ValueError("Native initial timestep differs from the restart record")
    app = gala.Application(info, 1e-4)
    group = gala.ParticleSet(info, "all")
    basic = info.getBasicInfo()
    comp = gala.ComputeInfo(info, group)
    forces, keepalive, pppm, setup = native_forces(gala, info, app, plan, original, progress,
        restart_xml=xml, restart_sha256=request["restart_xml_sha256"])
    state["force_setup"] = setup
    monitor = gala.DumpInfo(info, comp, str(out / "thermo.log"))
    monitor.setPeriod(500); monitor.setPrecision(12); monitor.setHead(48)
    for force in forces:
        monitor.dumpPotential(force); monitor.dumpVirial(force)
    app.add(monitor)
    dump = gala.XMLDump(info, str(out / "checkpoint"))
    dump.setPrecision(12); dump.setHead(48)
    dump.setOutput(["position", "type", "image", "mass", "charge", "velocity", "force", "potential", "bond", "angle", "dihedral"])
    dump.setOutputPair(True)
    signature = topology_signature(original)
    masses, box = np.array([a["mass"] for a in model["atoms"]]), np.array(model["box_nm"])
    minimum_r0 = min(b["parameters"][0] for b in model["interactions"]["bonds"])
    samples, active = [], None

    def set_integrator(kind, dt, target=None):
        nonlocal active
        if active is not None: app.remove(active)
        if kind == "quench":
            active = gala.NVE(info, group)
            active.setLimit(.0005); active.setZeroVel(True, 1)
        else:
            active = gala.LangevinNVT(info, group, KB * target, 120101)
            active.setGamma(10.0)
        app.add(active); app.setDt(dt)

    def measure(phase, dt, target=None):
        comp.computeChare(step)
        xyz = np.asarray(basic.getParticlePos_list(), dtype=float)[:, :3]
        f = np.asarray(basic.getParticleForce_list(), dtype=float)[:, :3]
        potential, kinetic = float(comp.getPotentialEnergy()), float(comp.getKineticEnergy())
        if f.shape != xyz.shape or not np.isfinite(f).all() or not math.isfinite(potential) or not math.isfinite(kinetic):
            raise ValueError("Nonfinite or incomplete native continuation measurement")
        norm = np.linalg.norm(f, axis=1)
        stats = {"step": step, "phase": phase, "dt_ps": dt, "target_temperature_K": target,
                 "nvt_ps_in_this_run": state["nvt_ps_executed_here"],
                 "potential_kj_mol": potential, "kinetic_kj_mol": kinetic,
                 "kinetic_temperature_K_3N_dof": 2 * kinetic / (3 * len(masses) * KB),
                 "force_max_kj_mol_nm": float(norm.max()), "force_rms_kj_mol_nm": float(np.sqrt(np.mean(f*f))),
                 "force_p99_kj_mol_nm": float(np.quantile(norm, .99)), "geometry": geometry(model, xyz),
                 "acceleration_displacement_max_nm": float(np.max(.5 * dt**2 * norm / masses))}
        if target is not None: stats["thermal_screen"] = thermal_screen(stats, minimum_r0)
        if stats["geometry"]["maximum_bond_nm"] >= min(box)/4:
            raise ValueError("Full AA bond geometry exploded")
        samples.append(stats)
        with (out / "history.jsonl").open("a", encoding="utf-8") as stream:
            stream.write(json.dumps(stats, allow_nan=False) + "\n")
        return stats

    def checkpoint(label, stats, kind, target=None):
        path = out / (label + ".xml")
        dump.writeFile(str(path), step)
        parsed = _read_xml(path); arrays = parsed["arrays"]
        if parsed["time_step"] != step or topology_signature(path) != signature:
            raise ValueError("Native checkpoint changed timestep or topology")
        check_particle_parameters(original, path)
        for key, live in (("position", basic.getParticlePos_list()), ("force", basic.getParticleForce_list())):
            a = np.asarray(live, dtype=float)[:, :3]
            if np.shape(arrays[key]) != a.shape or not np.allclose(arrays[key], a, atol=1e-8, rtol=1e-8):
                raise ValueError("Native XML/BasicInfo order mismatch: " + key)
        b = ET.parse(path).getroot().find("configuration/box")
        native_box = np.array([float(b.get(k)) for k in ("lx", "ly", "lz")])
        if not np.allclose(native_box, box, atol=1e-6, rtol=1e-7):
            raise ValueError("Fixed box changed during native continuation")
        energy = math.fsum(r[0] for r in arrays["potential"])
        if not math.isclose(energy, stats["potential_kj_mol"], rel_tol=2e-5, abs_tol=.02):
            raise ValueError("XML potential sum and native reduction disagree")
        velocity = np.array(arrays["velocity"])
        temperature = float(np.sum(masses[:, None] * velocity**2)/(3 * len(masses) * KB))
        if not math.isclose(temperature, stats["kinetic_temperature_K_3N_dof"], rel_tol=2e-5, abs_tol=1e-5):
            raise ValueError("XML kinetic energy and native reduction disagree")
        if target is not None and np.max(np.linalg.norm(velocity, axis=1) * stats["dt_ps"]) > .1 * minimum_r0:
            raise ValueError("Native ballistic displacement exceeds 10 percent minimum bond r0")
        temporary = out / "latest_coordinates.tmp.npz"
        np.savez_compressed(temporary, xyz_nm=np.array(arrays["position"]), box_nm=native_box,
                            images=np.array(arrays["image"], dtype=np.int64), uid=np.array([a["uid"] for a in model["atoms"]]),
                            forces_kj_mol_nm=np.array(arrays["force"]), velocities_nm_ps=velocity,
                            potential_kj_mol=np.array(arrays["potential"]), step=np.array(step))
        temporary.replace(out / "latest_coordinates.npz")
        record = {**stats, "kind": kind, "target_temperature_K": target,
                  "force_state": "native_readback",
                  "kinetic_temperature_K_3N_dof": temperature, "xml": str(path),
                  "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "topology_preserved": True,
                  "coordinates_sha256": hashlib.sha256((out / "latest_coordinates.npz").read_bytes()).hexdigest()}
        frames = out / "frames"; frames.mkdir(exist_ok=True)
        frame = frames / f"frame_{step:010d}.npz"
        shutil.copyfile(out / "latest_coordinates.npz", frame)
        with (out / "latest_AA.gro").open("w", encoding="utf-8") as stream:
            stream.write("Multiscale AA native continuation; step " + str(step) + "\n" + str(len(masses)) + "\n")
            for i, (atom, pos) in enumerate(zip(model["atoms"], np.mod(arrays["position"], native_box))):
                stream.write(f"{1:5d}{'SYS':<5}{atom['element']:>5}{(i+1)%100000:5d}{pos[0]:8.3f}{pos[1]:8.3f}{pos[2]:8.3f}\n")
            stream.write(" ".join(f"{v:.10f}" for v in native_box) + "\n")
        record["frame_npz"] = str(frame)
        state["last_checkpoint"] = record; state["snapshots"].append(record)
        progress("checkpoint_saved", step=step, label=label)
        return record, arrays

    mode = request["restart_mode"]
    current_target = request.get("restart_temperature_K") if mode != "quench" else None
    set_integrator("quench" if mode == "quench" else "langevin", .0001 if mode == "quench" else .0002, current_target)
    progress("same_state_native_restart_check", step=step)
    app.run(0)
    stats = measure("restart", .0001 if mode == "quench" else .0002, current_target)
    physical_xml = out / "restart_physical.xml"
    dump.writeFile(str(physical_xml), step)
    arrays = _read_xml(physical_xml)["arrays"]
    np.savez_compressed(out / "restart_physical_force.npz", forces_kj_mol_nm=np.array(arrays["force"]),
                        step=np.array(step), meaning=np.array("native force after run(0); adapter does not write or replace force arrays"))
    with np.load(out / "resume_coordinates.npz", allow_pickle=False) as stored:
        audit = restart_audit(request["previous_checkpoint"], stats, stored, arrays)
    state["restart_audit"] = audit
    _durable_json(out / "native_restart_audit.json", audit)
    progress("restart_audit_finished", ok=audit["ok"])
    if not audit["ok"]:
        raise ValueError("Full-state native restart audit failed before new integration")
    initial, arrays = checkpoint("restart_initial", stats, "quench" if mode == "quench" else "langevin", current_target)

    if mode == "quench":
        consecutive = 0
        for elapsed in range(500, request["max_relax_steps"] + 1, 500):
            progress("continue_relaxation", step=step, additional_steps=elapsed)
            app.run(500); step += 500
            stats = measure("continue_relaxation", .0001)
            good = heating_gate(stats) and stats["potential_kj_mol"] < initial["potential_kj_mol"]
            consecutive = consecutive + 1 if good else 0
            ready = consecutive >= 3
            if elapsed % 10000 == 0 or ready or elapsed == request["max_relax_steps"]:
                checkpoint(f"relax_{step:010d}", stats, "quench")
            state["full_case_relaxation_executed"] = True
            if ready:
                state["heating_gate_passed"] = True
                break
        if not state["heating_gate_passed"]:
            progress("relaxation_needs_continuation", last_measurement=stats, unchanged_force_limit=5000)
            return state
    if mode != "nvt":
        for target in (10, 100):
            if mode == "warm" and target < current_target: continue
            set_integrator("langevin", .0001, target)
            for elapsed in range(500, 10001, 500):
                progress("heating", target_temperature_K=target, step=step)
                app.run(500); step += 500
                stats = measure(f"heat_{target}K", .0001, target)
                if not stats["thermal_screen"]["ok"]:
                    raise ValueError("Thermal numerical screen failed: " + ", ".join(stats["thermal_screen"]["reasons"]))
            checkpoint(f"heat_{target}K", stats, "langevin", target)
    if mode != "nvt":
        set_integrator("langevin", .0002, 300)
    for elapsed in range(500, nvt_steps + 1, 500):
        progress("nvt_300K", step=step, completed_ps=state["nvt_ps_executed_here"], requested_ps=request["nvt_ps"])
        app.run(500); step += 500
        state["nvt_ps_executed_here"] = elapsed * .0002
        stats = measure("nvt_300K", .0002, 300)
        if not stats["thermal_screen"]["ok"]:
            _durable_json(out / "failed_measurement.json", stats)
            raise ValueError("Thermal numerical screen failed: " + ", ".join(stats["thermal_screen"]["reasons"]))
        if elapsed % 25000 == 0 or elapsed == nvt_steps:
            final, arrays = checkpoint(f"nvt_300K_{step:010d}", stats, "langevin", 300)
    state["nvt_smoke_completed"] = True
    state["sampling_assessment"] = assess_sampling(samples, len(masses))
    state["completed"] = state["sampling_assessment"]["stable_sampling_window"]
    state["final"] = final
    progress("completed" if state["completed"] else "sampling_needs_continuation")
    return state


def main():
    import faulthandler
    faulthandler.enable(all_threads=True)
    request = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    out = Path(request["directory"])
    try:
        result = execute(request)
        code = 0 if result["completed"] else 2
    except Exception as exc:
        p = out / "progress.json"
        result = json.loads(p.read_text()) if p.is_file() else {}
        result.update(completed=False, error=f"{type(exc).__name__}: {exc}", traceback=traceback.format_exc(),
                      forcefield_ready=False, md_ready=False, equilibrated=False)
        code = 1
    _durable_json(out / "result.json", result)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
