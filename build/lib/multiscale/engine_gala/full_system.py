"""Fixed-box AA relaxation using only the installed native engine.

The limited, velocity-quenched NVE stages are preparation, not equilibrium
trajectories. They retain all physical terms. Heating uses native LangevinNVT.
No energy or force is calculated/replaced by the independent CPU reference.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
from pathlib import Path
import sys
import traceback
import xml.etree.ElementTree as ET

import numpy as np

from .worker import (_durable_json, _exclusion_inputs, _initialize_exclusions,
                     _initialize_pair_table, _read_xml)

KB = 0.00831446261815324  # kJ/(mol K)


def load_model(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def protocol():
    return [
        {"name": "unclash", "kind": "quench", "steps": 2000, "dt_ps": 1e-5, "limit_nm": 0.0002},
        {"name": "relax", "kind": "quench", "steps": 8000, "dt_ps": 5e-5, "limit_nm": 0.0005},
        {"name": "settle", "kind": "quench", "steps": 20000, "dt_ps": 2e-4, "limit_nm": 0.001},
        {"name": "heat_10K", "kind": "langevin", "steps": 10000, "dt_ps": 1e-4, "temperature_K": 10},
        {"name": "heat_100K", "kind": "langevin", "steps": 10000, "dt_ps": 1e-4, "temperature_K": 100},
        {"name": "nvt_300K", "kind": "langevin", "steps": 20000, "dt_ps": 2e-4, "temperature_K": 300},
    ]


def geometry(model, positions):
    xyz = np.asarray(positions, dtype=float)
    if xyz.shape != (len(model["atoms"]), 3) or not np.isfinite(xyz).all():
        raise ValueError("Incomplete/nonfinite full-system coordinates")
    pairs = np.array([r["atoms"] for r in model["interactions"]["bonds"]], dtype=int)
    if not len(pairs):
        raise ValueError("Full PI/EP geometry must contain physical bonds")
    targets = np.array([r["parameters"][0] for r in model["interactions"]["bonds"]])
    box = np.array(model["box_nm"])
    delta = xyz[pairs[:, 0]] - xyz[pairs[:, 1]]
    delta -= box * np.rint(delta / box)
    lengths = np.linalg.norm(delta, axis=1)
    error = np.abs(lengths - targets)
    return {"atom_count": len(xyz), "bond_count": len(pairs),
            "minimum_bond_nm": float(lengths.min()), "maximum_bond_nm": float(lengths.max()),
            "bond_error_max_nm": float(error.max()), "bond_error_p99_nm": float(np.quantile(error, .99)),
            "bond_error_rms_nm": float(np.sqrt(np.mean(error**2)))}


def heating_gate(stats):
    """Declared preparation bounds, not an assertion of physical validity."""
    g = stats["geometry"]
    return (math.isfinite(stats["potential_kj_mol"]) and 0 <= stats["force_max_kj_mol_nm"] <= 5000
            and g["minimum_bond_nm"] >= .065 and g["bond_error_max_nm"] <= .06
            and g["bond_error_p99_nm"] <= .025)


def bonded_forces(gala, all_info, plan):
    for key, cls in (("bonds", gala.BondForceHarmonic), ("angles", gala.AngleForceHarmonic),
                     ("dihedrals", gala.DihedralForceOPLSCosine)):
        if plan["parameters"][key]:
            force = cls(all_info)
            for row in plan["parameters"][key]:
                if key == "dihedrals" and row["family"] != "opls_cosine":
                    raise ValueError("Unsupported dihedral family in full model")
                force.setParams(row["name"], *row["parameters"])
            yield force


def native_forces(gala, all_info, app, plan, xml, progress, *, restart_xml=None, restart_sha256=None):
    """Same physical force composition as the accepted worker 11.

    The ordinary neighbor buffer is unchanged. The pair-parameter carrier
    remains detached and all exclusions are the checked explicit set.
    """
    exclusions, bonds, exclusion_report = _exclusion_inputs(
        plan, xml, restart_xml or xml, expected_actual_sha256=restart_sha256)
    cutoff = plan["cutoff_nm"]
    nl = gala.NeighborList(all_info, cutoff, .05)
    _initialize_exclusions(nl, exclusions, bonds, progress,
                           initializer=exclusion_report["initializer"])
    forces = []
    lj = gala.LJForce(all_info, nl, cutoff)
    lj.setDispVirialCorr(False)
    types = plan["type_parameters"]
    for i, a in enumerate(types):
        for b in types[i:]:
            lj.setParams(a["name"], b["name"], math.sqrt(a["epsilon_kj_mol"] * b["epsilon_kj_mol"]),
                         math.sqrt(a["sigma_nm"] * b["sigma_nm"]), 1.0, cutoff)
    forces.append(lj)
    charged = gala.ParticleSet(all_info, "charge")
    if charged.getNumMembers() == 0:
        raise ValueError("The PI/EP physical model unexpectedly has no charged atoms")
    # Preserve the constructor and add order already exercised by worker 11.
    coulomb = gala.EwaldForce(all_info, nl, charged, cutoff)
    pppm = gala.PPPMForce(all_info, nl, charged)
    pppm.setParams(*plan["pppm_mesh"], plan["pppm_order"], cutoff)
    pppm.setChargeCellList(False)
    kappa = float(pppm.getKappa())
    if not math.isfinite(kappa) or kappa <= 0:
        raise ValueError("Invalid actual PPPM splitting parameter")
    forces.append(pppm)
    coulomb.setParams(kappa)
    forces.append(coulomb)
    forces.extend(bonded_forces(gala, all_info, plan))
    carrier, table_report = _initialize_pair_table(gala, all_info, plan, xml)
    if plan["pair_parameters"]:
        pair = gala.LJCoulombPair(all_info)
        for row in plan["pair_parameters"]:
            pair.setDividedFactorVDWELEC(row["name"], row["divisor_lj"], row["divisor_qq"])
        forces.append(pair)
    for force in forces:
        app.add(force)
    return forces, (nl, charged, *carrier), pppm, {"ewald_kappa_nm_inv": kappa,
                "special_pair_table": table_report, "exclusions": exclusion_report}


def topology_signature(path):
    conf = ET.parse(path).getroot().find("configuration")
    if conf is None:
        raise ValueError("Snapshot has no configuration")
    result = {key: sorted(tuple(s.split()) for s in (conf.findtext(key) or "").splitlines() if s.strip())
              for key in ("bond", "angle", "dihedral", "pair")}
    # Atom order is significant; sorting type rows could conceal a permutation.
    result["type"] = (conf.findtext("type") or "").split()
    result["atom_count"] = int(conf.get("natoms", -1))
    return result


def check_particle_parameters(original, snapshot):
    a = ET.parse(original).getroot().find("configuration")
    b = ET.parse(snapshot).getroot().find("configuration")
    for key in ("mass", "charge"):
        left = np.fromstring(a.findtext(key) or "", sep=" ")
        right = np.fromstring(b.findtext(key) or "", sep=" ")
        if (left.shape != right.shape or left.size != int(a.get("natoms"))
                or not np.isfinite(right).all()
                or not np.allclose(left, right, atol=1e-7, rtol=2e-6)):
            raise ValueError("Native snapshot changed particle " + key)


def execute(request):
    out = Path(request["directory"])
    budget = request.get("physical_quench_budget", 0)
    if budget and (not isinstance(budget, int) or budget < 1500 or budget % 500):
        raise ValueError("Physical quench budget must be a multiple of 500 steps and at least 1500")
    model_path = Path(request["source_model"])
    if hashlib.sha256(model_path.read_bytes()).hexdigest() != request["source_model_sha256"]:
        raise ValueError("Retained full model changed before native execution")
    model = load_model(model_path)
    plan = json.loads((out / "adapter_plan.json").read_text())
    xml = out / "model.xml"
    if hashlib.sha256((out / "adapter_plan.json").read_bytes()).hexdigest() != request["plan_sha256"]:
        raise ValueError("Full-system adapter plan changed before execution")
    if plan["electrostatics"] != "periodic_pppm" or plan["atom_count"] != len(model["atoms"]):
        raise ValueError("Full-system plan is not the expected periodic model")
    restored = request.get("soft_endpoint")
    stages = [s for s in protocol() if not restored or s["kind"] != "quench"]
    if restored and not budget:
        raise ValueError("Soft restoration requires a full-force quench before heating")
    state = {"schema": "multiscale.full_aa_run.v1", "case": request["case"], "completed": False,
             "full_case_relaxation_executed": False, "heating_gate_passed": False,
             "nvt_smoke_completed": False, "equilibrated": False, "forcefield_ready": False,
             "md_ready": False, "snapshots": [], "protocol": stages,
             "additional_physical_quench_budget": budget}

    def progress(stage, **details):
        state["stage"] = stage
        state["details"] = details
        _durable_json(out / "progress.json", state)

    progress("before_engine_import")
    argv = sys.argv[:]
    try:
        sys.argv = ["multiscale-full-aa", "--gpu", request["gpu"]]
        from poetry import cu_gala as gala
    finally:
        sys.argv = argv
    binary = Path(gala.__file__)
    identity = {"module": gala.__name__, "path": str(binary), "bytes": binary.stat().st_size,
                "sha256": hashlib.sha256(binary.read_bytes()).hexdigest()}
    if identity["sha256"] != request["expected_engine_sha256"]:
        raise ValueError("Native engine differs from the accepted 11 batch")
    state["engine"] = identity
    # Probe only APIs needed here; no installation or library modification.
    for cls, names in ((gala.NVE, ("setLimit", "setZeroVel")),
                       (gala.LangevinNVT, ("setGamma",)), (gala.Application, ("remove", "setDt"))):
        for name in names:
            if not hasattr(cls, name):
                raise ValueError("Installed native API is missing " + cls.__name__ + "." + name)
    start_xml = Path(restored["xml"]) if restored else xml
    if restored:
        if hashlib.sha256(start_xml.read_bytes()).hexdigest() != restored["sha256"]:
            raise ValueError("Soft endpoint checksum mismatch")
        if topology_signature(start_xml) != topology_signature(xml):
            raise ValueError("Soft endpoint changed particle types or topology")
        check_particle_parameters(xml, start_xml)
    all_info = gala.AllInfo(gala.XMLReader(str(start_xml)), gala.PerformConfig(request["gpu"]))
    app = gala.Application(all_info, 1e-10)
    group = gala.ParticleSet(all_info, "all")
    basic = all_info.getBasicInfo()
    comp = gala.ComputeInfo(all_info, group)
    forces, keepalive, pppm, force_report = native_forces(
        gala, all_info, app, plan, xml, progress, restart_xml=start_xml if restored else None,
        restart_sha256=restored["sha256"] if restored else None)
    state["force_setup"] = force_report
    active = gala.NVE(all_info, group)
    active.setLimit(1e-6)
    active.setZeroVel(True, 1)
    app.add(active)
    # The monitor requests global energy and virial flags without writing a
    # full topology-sized XML on every monitoring step. Native total energy
    # is independently cross-checked against XML sums at every checkpoint.
    monitor = gala.DumpInfo(all_info, comp, str(out / "thermo.log"))
    monitor.setPeriod(500)
    monitor.setPrecision(12)
    monitor.setHead(48)
    for force in forces:
        monitor.dumpPotential(force)
        monitor.dumpVirial(force)
    app.add(monitor)
    dump = gala.XMLDump(all_info, str(out / "checkpoint"))
    dump.setPrecision(12)
    dump.setHead(48)
    dump.setOutput(["position", "type", "image", "mass", "charge", "velocity", "force", "potential",
                    "bond", "angle", "dihedral"])
    dump.setOutputPair(True)
    signature = topology_signature(xml)
    masses = np.array([a["mass"] for a in model["atoms"]])
    box = np.array(model["box_nm"])
    minimum_r0 = min(r["parameters"][0] for r in model["interactions"]["bonds"])

    def measure(step, thermal_dt=None):
        comp.computeChare(step)
        xyz = np.array(basic.getParticlePos_list(), dtype=float)[:, :3]
        force = np.array(basic.getParticleForce_list(), dtype=float)[:, :3]
        energy = float(comp.getPotentialEnergy())
        if force.shape != xyz.shape or not np.isfinite(force).all() or not math.isfinite(energy):
            raise ValueError("Nonfinite/incomplete full-system force or energy")
        stats = {"step": step, "potential_kj_mol": energy,
                 "force_max_kj_mol_nm": float(np.max(np.linalg.norm(force, axis=1))),
                 "force_rms_kj_mol_nm": float(np.sqrt(np.mean(force**2))),
                 "geometry": geometry(model, xyz)}
        if thermal_dt is not None:
            from .continuation import thermal_screen
            accel = np.linalg.norm(force, axis=1) / masses
            stats["acceleration_displacement_max_nm"] = float(.5 * thermal_dt**2 * accel.max())
            stats["kinetic_temperature_K_3N_dof"] = float(2 * comp.getKineticEnergy() / (3 * len(masses) * KB))
            stats["thermal_screen"] = thermal_screen(stats, minimum_r0)
        with (out / "history.jsonl").open("a", encoding="utf-8") as f:
            f.write(json.dumps(stats, allow_nan=False) + "\n")
        if thermal_dt is not None and not stats["thermal_screen"]["ok"]:
            raise ValueError("Thermal numerical screen failed: " + ", ".join(stats["thermal_screen"]["reasons"]))
        return xyz, stats

    def checkpoint(label, step, stats):
        path = out / (label + ".xml")
        dump.writeFile(str(path), step)
        parsed = _read_xml(path)
        arrays = parsed["arrays"]
        if topology_signature(path) != signature:
            raise ValueError("Native snapshot topology differs from the full input")
        check_particle_parameters(xml, path)
        if parsed["time_step"] != step:
            raise ValueError("Native snapshot timestep differs from the requested checkpoint")
        for key, live in (("position", basic.getParticlePos_list()), ("force", basic.getParticleForce_list())):
            actual = np.asarray(live, dtype=float)[:, :3]
            if np.shape(arrays[key]) != actual.shape or not np.allclose(arrays[key], actual, atol=1e-8, rtol=1e-8):
                raise ValueError("Native XML and BasicInfo atom order differ: " + key)
        box_element = ET.parse(path).getroot().find("configuration/box")
        native_box = np.array([float(box_element.get(k)) for k in ("lx", "ly", "lz")])
        if not np.allclose(native_box, box, atol=1e-6, rtol=1e-7):
            raise ValueError("Native fixed box changed during AA preparation")
        xml_energy = math.fsum(v[0] for v in arrays["potential"])
        if not math.isclose(xml_energy, stats["potential_kj_mol"], rel_tol=2e-5, abs_tol=.02):
            raise ValueError("Native total and XML per-atom potential disagree")
        velocity = np.array(arrays["velocity"])
        temp = float(np.sum(masses[:, None] * velocity**2) / (3 * len(masses) * KB))
        stats = {**stats, "xml": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                 "kinetic_temperature_K_3N_dof": temp, "topology_preserved": True}
        xyz = np.array(arrays["position"])
        temporary = out / "latest_coordinates.tmp.npz"
        np.savez_compressed(temporary, xyz_nm=xyz, box_nm=native_box,
                            images=np.array(arrays["image"], dtype=np.int64),
                            uid=np.array([a["uid"] for a in model["atoms"]]),
                            forces_kj_mol_nm=np.array(arrays["force"]),
                            velocities_nm_ps=velocity, potential_kj_mol=np.array(arrays["potential"]),
                            step=np.array(step))
        temporary.replace(out / "latest_coordinates.npz")
        stats["coordinates_sha256"] = hashlib.sha256((out / "latest_coordinates.npz").read_bytes()).hexdigest()
        state["snapshots"].append(stats)
        state["last_checkpoint"] = stats
        # GROMACS is not called; GRO is a convenient structure deliverable.
        with (out / "latest_AA.gro").open("w", encoding="utf-8") as f:
            f.write("Multiscale full AA candidate; native PyGAMD coordinates\n" + str(len(xyz)) + "\n")
            for i, (a, pos) in enumerate(zip(model["atoms"], np.mod(xyz, box))):
                f.write(f"{1:5d}{'SYS':<5}{a['element']:>5}{(i+1)%100000:5d}{pos[0]:8.3f}{pos[1]:8.3f}{pos[2]:8.3f}\n")
            f.write(" ".join(f"{v:.10f}" for v in box) + "\n")
        progress("checkpoint_saved", checkpoint=label, step=step)
        return stats

    progress("initial_full_force_calculation")
    # Application::constrained_dynamics initializes forces and dumps at step 0
    # even for run(0), as verified in the supplied read-only source. No AA
    # coordinates move before the first geometry/energy record.
    app.run(0)
    step = int(all_info.getInitTimestep())
    if step != (restored["step"] if restored else 0):
        raise ValueError("Incorrect initial physical timestep")
    xyz, stats = measure(step)
    initial = checkpoint("restored_physical" if restored else "initial", step, stats)
    state["initial"] = initial
    if restored:
        soft_conf = ET.parse(start_xml).getroot().find("configuration")
        def field(name):
            return np.fromstring(soft_conf.findtext(name), sep=" ").reshape(-1, 3)
        with np.load(out / "latest_coordinates.npz", allow_pickle=False) as physical:
            same_state = (np.allclose(field("position"), xyz, rtol=0, atol=2e-6)
                          and np.allclose(field("velocity"), physical["velocities_nm_ps"], rtol=0, atol=2e-6)
                          and np.array_equal(field("image"), physical["images"])
                          and np.allclose([float(soft_conf.find("box").get(k)) for k in ("lx","ly","lz")],
                                          physical["box_nm"], rtol=0, atol=2e-6))
        if not same_state:
            raise ValueError("Zero-step physical force restoration moved the soft endpoint")
        state["soft_restore"] = {"same_state_verified": True, "physical_steps_added": 0,
                                 "soft_endpoint": restored, "physical_measurement": initial}
        _durable_json(out / "soft_restore.json", state["soft_restore"])

    for stage in stages:
        if stage["kind"] == "langevin":
            if not state["heating_gate_passed"]:
                ready = not restored and heating_gate(stats) and stats["potential_kj_mol"] < initial["potential_kj_mol"]
                if not ready and budget:
                    reference = stats["potential_kj_mol"]
                    active.setZeroVel(True, 1)
                    active.setLimit(.0005)
                    app.setDt(.0001)
                    consecutive = 0
                    for extra in range(500, budget + 1, 500):
                        app.run(500)
                        step += 500
                        _, stats = measure(step)
                        if stats["geometry"]["maximum_bond_nm"] >= min(box) / 4:
                            raise ValueError("Bond geometry exploded in physical quench")
                        good = heating_gate(stats) and stats["potential_kj_mol"] < reference
                        consecutive = consecutive + 1 if good else 0
                        ready = consecutive >= 3
                        if extra % 10000 == 0 or ready or extra == budget:
                            checkpoint(f"quench_{step:010d}", step, stats)
                        if ready:
                            break
                    state["full_case_relaxation_executed"] = True
                    state["additional_physical_quench_steps"] = extra
                state["heating_gate_passed"] = bool(ready)
                if not state["heating_gate_passed"]:
                    progress("relaxation_needs_continuation", last_measurement=stats)
                    return state
            app.remove(active)
            active = gala.LangevinNVT(all_info, group, KB * stage["temperature_K"], 120101)
            active.setGamma(10.0)  # native friction coefficient in amu/ps
            app.add(active)
        else:
            active.setLimit(stage["limit_nm"])
        app.setDt(stage["dt_ps"])
        remaining = stage["steps"]
        while remaining:
            chunk = min(500, remaining)
            # Every endpoint is a multiple of the native monitor's period;
            # PPPM energy is explicitly requested before these force calls.
            progress(stage["name"], step=step, remaining_steps=remaining)
            app.run(chunk)
            step += chunk
            remaining -= chunk
            _, stats = measure(step, stage["dt_ps"] if budget and stage["kind"] == "langevin" else None)
            if stats["geometry"]["maximum_bond_nm"] >= min(box) / 4:
                raise ValueError("Bond geometry exploded during native full-system run")
            if not remaining:
                stats = checkpoint(stage["name"], step, stats)
        if stage["kind"] == "quench":
            state["full_case_relaxation_executed"] = True
    state["nvt_smoke_completed"] = True
    if budget:
        # Use the same finite-temperature screen as 09 after the cold force gate.
        state["thermal_screen"] = stats["thermal_screen"]
        endpoint_ok = stats["thermal_screen"]["ok"]
    else:
        endpoint_ok = heating_gate(stats)
    state["completed"] = bool(endpoint_ok and 150 <= stats["kinetic_temperature_K_3N_dof"] <= 450)
    state["final"] = stats
    state["nvt_smoke_duration_ps"] = 6.0
    progress("completed" if state["completed"] else "final_structure_needs_review")
    return state


def main():
    import faulthandler
    faulthandler.enable(all_threads=True)
    request = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    try:
        result = execute(request)
        code = 0 if result["completed"] else 2
    except Exception as exc:
        progress_path = Path(request["directory"]) / "progress.json"
        result = json.loads(progress_path.read_text()) if progress_path.is_file() else {}
        result.update(completed=False, error=f"{type(exc).__name__}: {exc}",
                      traceback=traceback.format_exc(), forcefield_ready=False, md_ready=False)
        code = 1
    _durable_json(Path(request["directory"]) / "result.json", result)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
