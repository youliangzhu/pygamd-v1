"""Run the temporary fixed-box soft repulsion used between two physical AA quenches."""
import json
import math
from pathlib import Path
import sys
import traceback
import xml.etree.ElementTree as ET

import numpy as np

from multiscale.core.records import file_hash
from .full_system import bonded_forces, check_particle_parameters, geometry, load_model, topology_signature
from .worker import _durable_json, _exclusion_inputs, _initialize_exclusions


def execute(request, out):
    source = Path(request["checkpoint"]["xml"])
    original = Path(request["original_directory"])
    xml = original / "model.xml"
    plan_path = original / "adapter_plan.json"
    for path, digest in ((source, request["checkpoint"]["sha256"]), (plan_path, request["plan_sha256"]),
                         (Path(request["source_model"]), request["source_model_sha256"])):
        if file_hash(path) != digest:
            raise ValueError("Soft preparation input checksum mismatch: " + path.name)
    plan = json.loads(plan_path.read_text(encoding="utf-8"))
    if file_hash(xml) != plan["model_xml_sha256"] or topology_signature(xml) != topology_signature(source):
        raise ValueError("Soft preparation topology or original model changed")
    check_particle_parameters(xml, source)
    model = load_model(request["source_model"])
    settings = request["soft_protocol"]
    argv = sys.argv[:]
    try:
        sys.argv = ["AA-soft-relax", "--gpu", request["gpu"]]
        from poetry import cu_gala as gala
    finally:
        sys.argv = argv
    engine_hash = file_hash(gala.__file__)
    if engine_hash != request["expected_engine_sha256"]:
        raise ValueError("Native engine checksum mismatch")
    # PerformConfig resets the CUDA device on destruction. Its owner must
    # outlive every native array, including the separately held BasicInfo.
    device = gala.PerformConfig(request["gpu"])
    return integrate(gala, device, request, out, xml, source, plan, model, settings, engine_hash)


def integrate(gala, device, request, out, xml, source, plan, model, settings, engine_hash):
    saved = request.get("verify_soft_endpoint")
    start = Path(saved["xml"]) if saved else source
    start_hash = saved["sha256"] if saved else request["checkpoint"]["sha256"]
    if file_hash(start) != start_hash or topology_signature(start) != topology_signature(xml):
        raise ValueError("Soft input snapshot checksum or topology changed")
    check_particle_parameters(xml, start)
    info = gala.AllInfo(gala.XMLReader(str(start)), device)
    first = int(info.getInitTimestep())
    if first != request["checkpoint"]["step"] + (settings["steps"] if saved else 0):
        raise ValueError("Soft preparation checkpoint step changed")
    app = gala.Application(info, settings["dt_ps"])
    types = plan["type_parameters"]
    radii = {t["name"]: t["sigma_nm"] or settings["zero_sigma_nm"] for t in types}
    cutoff = max(radii.values()) + .001
    neighbors = gala.NeighborList(info, cutoff, .05)
    exclusions, bonds, proof = _exclusion_inputs(plan, xml, start, expected_actual_sha256=start_hash)
    _initialize_exclusions(neighbors, exclusions, bonds, lambda *args, **kwargs: None, initializer=proof["initializer"])
    push = gala.HarmonicForce(info, neighbors, cutoff)
    pairs = {}
    for i, left in enumerate(types):
        for right in types[i:]:
            a, b = left["name"], right["name"]
            radius = math.sqrt(radii[a] * radii[b])
            push.setParams(a, b, settings["repulsion"], radius)
            pairs[f"{a}-{b}"] = radius
    forces = [push, *bonded_forces(gala, info, plan)]
    for force in forces:
        app.add(force)
    group = gala.ParticleSet(info, "all")
    comp = gala.ComputeInfo(info, group)
    nve = gala.NVE(info, group)
    nve.setZeroVel(True, settings["zero_velocity_period"])
    nve.setLimit(settings["displacement_limit_nm"])
    app.add(nve)
    monitor = gala.DumpInfo(info, comp, str(out / "thermo.log"))
    monitor.setPeriod(10000)
    for force in forces:
        monitor.dumpPotential(force)
    app.add(monitor)
    dump = gala.XMLDump(info, str(out / "soft"))
    dump.setPrecision(12)
    dump.setHead(48)
    dump.setOutput(["position","type","image","mass","charge","velocity","bond","angle","dihedral"])
    dump.setOutputPair(True)
    box = np.asarray(model["box_nm"])
    basic = info.getBasicInfo()
    steps = settings["steps"]
    state = {"completed": False, "stage": "soft_repulsion", "case": request["case"], "engine": {"sha256": engine_hash},
             "start_step": request["checkpoint"]["step"], "protocol": settings, "pair_radii_nm": pairs}
    app.run(0)
    for elapsed in range(0, 0 if saved else steps, 10000):
        count = min(10000, steps - elapsed)
        app.run(count)
        done = elapsed + count
        comp.computeChare(first + done)
        pos = np.asarray(basic.getParticlePos_list(), dtype=float)[:, :3]
        force = np.asarray(basic.getParticleForce_list(), dtype=float)[:, :3]
        shape = geometry(model, pos)
        if (not np.isfinite(force).all() or not math.isfinite(comp.getPotentialEnergy())
                or shape["maximum_bond_nm"] >= min(box) / 4):
            raise ValueError("Unstable soft preparation")
        state.update(steps_completed=done, max_bond_error_nm=shape["bond_error_max_nm"])
        _durable_json(out / "progress.json", state)
    last = request["checkpoint"]["step"] + steps
    if saved:
        comp.computeChare(last)
        xyz = np.asarray(basic.getParticlePos_list(), dtype=float)[:, :3]
        shape = geometry(model, xyz)
        energy = float(comp.getPotentialEnergy())
        if (not math.isclose(energy,saved["potential_kj_mol"],rel_tol=2e-5,abs_tol=.02)
                or not math.isclose(shape["bond_error_max_nm"],saved["max_bond_error_nm"],abs_tol=2e-6)):
            raise ValueError("Same-state soft energy or geometry differs from the final native log")
        endpoint = start
        state.update(steps_completed=steps, verification_steps_added=0, verified_soft_potential_kj_mol=energy,
                     max_bond_error_nm=shape["bond_error_max_nm"], recovered_from=str(start.parent))
    else:
        endpoint = out / "soft_endpoint.xml"
        dump.writeFile(str(endpoint), last)
    conf = ET.parse(endpoint).getroot().find("configuration")
    if (int(conf.get("time_step")) != last or topology_signature(endpoint) != topology_signature(xml)
            or not np.allclose([float(conf.find("box").get(k)) for k in ("lx","ly","lz")], box, rtol=0, atol=2e-6)):
        raise ValueError("Soft endpoint step, topology or box changed")
    check_particle_parameters(xml, endpoint)
    state.update(completed=True, soft_endpoint={"xml": str(endpoint), "sha256": file_hash(endpoint), "step": last})
    _durable_json(out / "verified_endpoint.json", state)
    return state


if __name__ == "__main__":
    request = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    out = Path(request["directory"])
    try:
        result = execute(request, out)
    except Exception as exc:
        result = {"completed": False, "error": str(exc), "traceback": traceback.format_exc()}
    _durable_json(out / "result.json", result)
    raise SystemExit(0 if result["completed"] else 1)
