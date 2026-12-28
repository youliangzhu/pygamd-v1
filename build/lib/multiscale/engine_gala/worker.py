"""One isolated native-engine job. Invoked by the bounded validation runner."""
from __future__ import annotations

import hashlib
import faulthandler
import json
import math
import os
from pathlib import Path
import re
import sys
import traceback
import xml.etree.ElementTree as ET


def _durable_json(path, value):
    """Leave a complete checkpoint even when a later native call aborts."""
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())
    temporary.replace(path)


def _canonical_pairs(rows, n, label):
    pairs = []
    for row in rows:
        if (not isinstance(row, list) or len(row) != 2
                or any(type(i) is not int or not 0 <= i < n for i in row)
                or row[0] >= row[1]):
            raise ValueError(f"Invalid canonical {label} pair")
        pairs.append(tuple(row))
    if len(set(pairs)) != len(pairs) or pairs != sorted(pairs):
        raise ValueError(f"Duplicate or unsorted {label} pairs")
    return set(pairs)


def _xml_bond_pairs(path, n):
    config = ET.parse(path).getroot().find("configuration")
    if config is None or int(config.get("natoms", -1)) != n:
        raise ValueError("Native input atom count differs from the numerical plan")
    node = config.find("bond")
    if node is None:
        return set()
    lines = [line.split() for line in (node.text or "").splitlines() if line.strip()]
    if int(node.get("num", -1)) != len(lines):
        raise ValueError("Native input bond count is inconsistent")
    pairs = set()
    for row in lines:
        if len(row) != 3:
            raise ValueError("Invalid bond row in native input")
        i, j = map(int, row[1:])
        if not 0 <= i < n or not 0 <= j < n or i == j:
            raise ValueError("Invalid bond atom in native input")
        pairs.add(tuple(sorted((i, j))))
    return pairs


def _require_empty_constraints(path):
    config = ET.parse(path).getroot().find("configuration")
    for name in ("constraint", "constraints"):
        for node in config.findall(name):
            if int(node.get("num", -1)) != 0 or (node.text or "").strip():
                raise ValueError("Diagnostic exclusion initialization requires an empty constraint topology")


def _exclusion_inputs(plan, original_xml, actual_xml, expected_actual_sha256=None):
    """Verify exact sets before the initializing API can add any exclusions."""
    n = int(plan["atom_count"])
    original_xml, actual_xml = Path(original_xml), Path(actual_xml)
    original_hash = hashlib.sha256(original_xml.read_bytes()).hexdigest()
    if original_hash != plan["model_xml_sha256"]:
        raise ValueError("model.xml hash differs from the adapter plan")
    actual_hash = hashlib.sha256(actual_xml.read_bytes()).hexdigest()
    if actual_xml != original_xml:
        if expected_actual_sha256 is None or actual_hash != expected_actual_sha256:
            raise ValueError("Restart XML hash differs from the submitted restart")
    exclusions = _canonical_pairs(plan["exclusions"], n, "exclusion")
    declared_bonds = _canonical_pairs(plan["xml_bond_pairs"], n, "XML bond")
    original_bonds = _xml_bond_pairs(original_xml, n)
    actual_bonds = _xml_bond_pairs(actual_xml, n)
    if declared_bonds != original_bonds or actual_bonds != original_bonds:
        raise ValueError("Native input bond pairs differ from the checked plan")
    if not exclusions:
        initializer, initial_pairs = "none", set()
    elif actual_bonds.issubset(exclusions):
        initializer, initial_pairs = "bonds", actual_bonds
    elif plan.get("diagnostic_fixture") is True:
        _require_empty_constraints(original_xml)
        _require_empty_constraints(actual_xml)
        initializer, initial_pairs = "empty_constraints", set()
    else:
        raise ValueError("Native exclusion initialization would exclude an unrequested bond pair")
    expected_setup = {"initializer": initializer, "requested_pairs": len(exclusions),
                      "initialized_pairs": len(initial_pairs),
                      "remaining_explicit_pairs": len(exclusions - initial_pairs),
                      "physical_interactions_added": 0}
    if plan.get("exclusion_initialization") != expected_setup:
        raise ValueError("Native exclusion initialization plan differs from the verified XML")
    report = {
        **expected_setup,
        "physical_bond_pairs": len(actual_bonds),
        "empty_constraint_topology_verified": initializer == "empty_constraints",
        "model_xml_sha256": original_hash,
        "input_xml_sha256": actual_hash,
        "exact_requested_union_verified": True,
    }
    return exclusions, actual_bonds, report


def _initialize_exclusions(nl, exclusions, bond_pairs, progress, *, initializer="bonds"):
    if not exclusions:
        # Preserve the already accepted no-exclusion engine path.
        return
    if initializer == "bonds":
        if not bond_pairs.issubset(exclusions):
            raise ValueError("Bond exclusion initialization would alter the requested set")
        initial_pairs = bond_pairs
    elif initializer == "empty_constraints":
        # Only _exclusion_inputs may authorize this route, after checking
        # diagnostic eligibility and absence of all XML constraints.
        initial_pairs = set()
    else:
        raise ValueError("Unsupported native exclusion initializer")
    progress("before_exclusion_storage_initialization", initializer=initializer)
    # addExclusion alone does not allocate native exclusion arrays. The
    # documented bond API does so even for an empty bond topology. No dummy
    # bonds, altered numerical force field or inferred angle exclusions.
    if initializer == "bonds":
        nl.addExclusionsFromBonds()
    else:
        nl.addExclusionsFromConstraints()
    progress("exclusion_storage_initialized", initializer=initializer, initialized_pairs=len(initial_pairs))
    remaining = sorted(exclusions - initial_pairs)
    for number, (i, j) in enumerate(remaining):
        # Commit bounded chunks so a later full network does not issue a disk
        # fsync for every pair. A native signal still leaves the Python line
        # and a durable range of at most 128 attempted additions.
        if number % 128 == 0:
            progress("adding_explicit_exclusion", index_range=[number, min(number + 127, len(remaining) - 1)],
                     first_atoms=[i, j])
        nl.addExclusion(i, j)
    progress("exclusion_set_installed", requested_pairs=len(exclusions),
             remaining_explicit_pairs=len(remaining))


def _numeric_row(line, columns, *, precision=12):
    """Read whitespace rows, or legacy XMLDump's adjoining fixed decimals.

    Recovery uses the known dump precision and consumes the entire row. A
    generic number regex would misread adjoining *positive* columns. New
    snapshots use setHead(48); recovery is for retained pre-11 evidence.
    """
    fields = line.split()
    try:
        values = list(map(float, fields)) if len(fields) == columns else []
    except ValueError:
        values = []
    if not values:
        pattern = re.compile(r"\s*([+-]?\d+\.\d{" + str(precision) + r"})")
        values, end = [], 0
        for _ in range(columns):
            match = pattern.match(line, end)
            if match is None:
                raise ValueError("Malformed numeric XML row: " + line[:100])
            values.append(float(match.group(1)))
            end = match.end()
        if line[end:].strip():
            raise ValueError("Extra data in numeric XML row: " + line[:100])
    if not all(map(math.isfinite, values)):
        raise ValueError("Nonfinite numeric XML row")
    return values


def _read_xml(path):
    config = ET.parse(path).getroot().find("configuration")
    if config is None:
        raise ValueError("Missing configuration in engine snapshot")
    arrays = {}
    columns = {"position": 3, "velocity": 3, "force": 3, "potential": 1,
               "image": 3, "charge": 1}
    # XMLDump local force rows contain Fx, Fy, Fz and per-particle energy.
    columns.update({el.tag: 4 for el in config if el.tag.endswith(".force")})
    for name, width in columns.items():
        el = config.find(name)
        if el is not None:
            arrays[name] = [_numeric_row(line, width)
                            for line in (el.text or "").splitlines() if line.strip()]
            if len(arrays[name]) != int(el.get("num", -1)):
                raise ValueError("Inconsistent row count in XML " + name)
            if len(arrays[name]) != int(config.get("natoms", -1)):
                raise ValueError("Inconsistent atom count in XML " + name)
    return {"time_step": int(config.attrib["time_step"]), "arrays": arrays}


def _initialize_pair_table(gala, all_info, plan, xml_input):
    """Populate the native table read by LJCoulombPair using public APIs.

    This parameter carrier and its list must stay alive but must never be
    added to Application: LJForce + EwaldForce already supply ordinary
    nonbonded interactions. No C++/CUDA source change or energy correction.
    """
    if not plan["pair_parameters"]:
        return (), {"required": False}
    table = plan["special_pair_table"]
    if table["initializer"] != "detached_LJEwaldForce.setParams" or table["added_to_application"] is not False:
        raise ValueError("Unsupported special-pair parameter initializer")
    box_node = ET.parse(xml_input).getroot().find("configuration/box")
    box = [float(box_node.get(axis)) for axis in ("lx", "ly", "lz")]
    expected_box = table["box_nm"]
    if len(expected_box) != 3 or any(not math.isclose(a, b, rel_tol=2e-7, abs_tol=1e-9)
                                    for a, b in zip(box, expected_box)):
        raise ValueError("Special-pair table requires the checked fixed box")
    radius = float(table["cutoff_nm"])
    if not math.isfinite(radius) or radius <= 0.5 * math.sqrt(sum(v * v for v in box)):
        raise ValueError("Special-pair cutoff does not cover all minimum-image distances")
    pair_list = gala.NeighborList(all_info, radius, 0.0)
    carrier = gala.LJEwaldForce(all_info, pair_list, radius)
    types = plan["type_parameters"]
    for i, a in enumerate(types):
        for b in types[i:]:
            carrier.setParams(a["name"], b["name"],
                              math.sqrt(a["epsilon_kj_mol"] * b["epsilon_kj_mol"]),
                              math.sqrt(a["sigma_nm"] * b["sigma_nm"]), 1.0, radius)
    return (pair_list, carrier), {"required": True, **table,
                                "type_pairs_initialized": len(types) * (len(types) + 1) // 2,
                                "ordinary_cutoff_nm": plan["cutoff_nm"]}


def _configure_dump(dump, forces, period):
    dump.setPrecision(12)
    # Enough sign/integer space for any finite float32, including the large
    # forces in the returned DDS_N21 fixture. Increasing precision alone
    # does not separate overflowing fixed-width fields.
    dump.setHead(48)
    dump.setOutput(["position", "type", "image", "mass", "charge", "velocity", "force", "potential",
                    "bond", "angle", "dihedral"])
    dump.setOutputPair(True)
    # setOutputPotential writes an array but does not enable the native
    # potential log flag. Local-force output does; PPPM needs that flag to
    # compute reciprocal/self energy. Register before the first app.run.
    for force in forces:
        dump.setOutputLocalForce(force)
    dump.setPeriod(period)


def execute(request):
    out = Path(request["directory"]).resolve()
    mode = request.get("mode", "singlepoint")
    if mode not in ("singlepoint", "short", "restart"):
        raise ValueError("Unsupported worker mode")
    checkpoint = {"schema": "multiscale.gala_worker_progress.v1", "mode": mode,
                  "engine_energy_force_validated": False, "md_ready": False}

    def progress(stage, **details):
        checkpoint["stage"] = stage
        checkpoint["stage_details"] = details
        _durable_json(out / (mode + "_progress.json"), checkpoint)

    progress("reading_checked_input")
    plan = json.loads((out / "adapter_plan.json").read_text())
    restart = request.get("restart_xml")
    xml_input = Path(restart).resolve() if restart else out / "model.xml"
    exclusions, bond_pairs, exclusion_report = _exclusion_inputs(
        plan, out / "model.xml", xml_input, request.get("restart_xml_sha256"))
    checkpoint["exclusion_setup"] = exclusion_report
    progress("before_engine_import")
    original_argv = sys.argv[:]
    try:
        # poetry's public package parses command-line options during import.
        sys.argv = ["multiscale-gala-validation", "--gpu", str(request.get("gpu", "0"))]
        from poetry import cu_gala as gala
    finally:
        sys.argv = original_argv
    binary = Path(gala.__file__)
    identity = {"module": gala.__name__, "path": str(binary),
                "sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
                "bytes": binary.stat().st_size}
    checkpoint["engine"] = identity
    expected_engine = request.get("expected_engine_sha256")
    same_engine = expected_engine is None or identity["sha256"] == expected_engine
    _durable_json(out / (mode + "_preflight.json"), {
        "schema": "multiscale.gala_worker_preflight.v1", "engine": identity,
        "expected_engine_sha256": expected_engine, "engine_identity_ok": same_engine,
        "exclusion_setup": exclusion_report, "engine_objects_created": False,
        "engine_energy_force_validated": False, "md_ready": False,
    })
    progress("engine_identity_checked", engine_identity_ok=same_engine)
    if not same_engine:
        raise ValueError("Installed native engine SHA256 differs from the accepted previous run")
    progress("before_system_creation")
    reader = gala.XMLReader(str(xml_input))
    conf = gala.PerformConfig(str(request.get("gpu", "0")))
    all_info = gala.AllInfo(reader, conf)
    expected_initial_step = 16 if restart else 0
    if int(all_info.getInitTimestep()) != expected_initial_step:
        raise ValueError("Restart/input timestep does not match the requested stage")
    # A near-static Verlet step avoids depending on undocumented run(0)
    # initialization. Reference values are evaluated at ACTUAL readback
    # coordinates, and displacement is independently bounded by the parent.
    app = gala.Application(all_info, 1e-9 if mode == "singlepoint" else 1e-5)
    group = gala.ParticleSet(all_info, "all")
    comp = gala.ComputeInfo(all_info, group)
    objects = []
    cutoff = plan["cutoff_nm"]
    progress("before_neighbor_list_creation")
    nl = gala.NeighborList(all_info, cutoff, 0.05)
    progress("neighbor_list_created")
    _initialize_exclusions(nl, exclusions, bond_pairs, progress,
                           initializer=exclusion_report["initializer"])
    # The neighbor exclusion list comes from shortest paths, not from the
    # number/order of proper or improper records.
    progress("before_force_creation")
    lj = gala.LJForce(all_info, nl, cutoff)
    lj.setDispVirialCorr(False)
    types = plan["type_parameters"]
    for i, a in enumerate(types):
        for b in types[i:]:
            lj.setParams(a["name"], b["name"],
                         math.sqrt(a["epsilon_kj_mol"] * b["epsilon_kj_mol"]),
                         math.sqrt(a["sigma_nm"] * b["sigma_nm"]), 1.0, cutoff)
    app.add(lj)
    objects.append(lj)
    charged = gala.ParticleSet(all_info, "charge")
    kappa = 0.0
    if charged.getNumMembers() > 0:
        electrostatic = gala.EwaldForce(all_info, nl, charged, cutoff)
        if plan["electrostatics"] == "periodic_pppm":
            pppm = gala.PPPMForce(all_info, nl, charged)
            pppm.setParams(*plan["pppm_mesh"], plan["pppm_order"], cutoff)
            pppm.setChargeCellList(False)
            kappa = float(pppm.getKappa())
            if not math.isfinite(kappa) or kappa <= 0:
                raise ValueError("Invalid PPPM Ewald splitting parameter")
            app.add(pppm)
            objects.append(pppm)
        electrostatic.setParams(kappa)  # 0: erfc(0*r)/r = bare diagnostic Coulomb.
        app.add(electrostatic)
        objects.append(electrostatic)
    params = plan["parameters"]
    if params["bonds"]:
        force = gala.BondForceHarmonic(all_info)
        for row in params["bonds"]:
            force.setParams(row["name"], *row["parameters"])
        app.add(force)
        objects.append(force)
    if params["angles"]:
        force = gala.AngleForceHarmonic(all_info)
        for row in params["angles"]:
            force.setParams(row["name"], *row["parameters"])
        app.add(force)
        objects.append(force)
    if params["dihedrals"]:
        opls = gala.DihedralForceOPLSCosine(all_info)
        for row in params["dihedrals"]:
            if row["family"] != "opls_cosine":
                raise ValueError("Unsupported dihedral family in numeric adapter plan")
            opls.setParams(row["name"], *row["parameters"])
        app.add(opls)
        objects.append(opls)
    if plan["pair_parameters"]:
        pair_table_objects, pair_table_report = _initialize_pair_table(gala, all_info, plan, xml_input)
        pair = gala.LJCoulombPair(all_info)
        for row in plan["pair_parameters"]:
            pair.setDividedFactorVDWELEC(row["name"], row["divisor_lj"], row["divisor_qq"])
        app.add(pair)
        objects.append(pair)
    else:
        pair_table_objects, pair_table_report = (), {"required": False}
    progress("forces_created", special_pair_table=pair_table_report)
    nve = gala.NVE(all_info, group)
    app.add(nve)
    app.add(comp)
    dump = gala.XMLDump(all_info, str(out / ("restart_trace" if restart else "trace")))
    _configure_dump(dump, objects, 16 if mode != "singlepoint" else 1)
    app.add(dump)
    basic = all_info.getBasicInfo()

    def snapshot(label, step):
        comp.computeChare(step)
        file = out / (label + ".xml")
        dump.writeFile(str(file), step)
        if not file.exists():
            matches = list(out.glob(label + "*.xml"))
            if len(matches) != 1:
                raise RuntimeError("Engine XML write did not produce a unique expected file")
            file = matches[0]
        xml = _read_xml(file)
        n = plan["atom_count"]
        pos = basic.getParticlePos_list()
        forces = basic.getParticleForce_list()
        if len(pos) != n or len(forces) != n or any(len(r) < 3 for r in pos + forces):
            raise ValueError("Incomplete native coordinate/force readback")
        potential = xml["arrays"].get("potential")
        if potential is None or len(potential) != n or any(len(r) != 1 for r in potential):
            raise ValueError("Per-atom potential readback missing; an exit code is not energy validation")
        result = {
            "xml_file": str(file), "step": step, "xml_time_step": xml["time_step"],
            "positions_nm": [list(map(float, r[:3])) for r in pos],
            "forces_kj_mol_nm": [list(map(float, r[:3])) for r in forces],
            "per_atom_potential_kj_mol": [r[0] for r in potential],
            "potential_kj_mol": math.fsum(r[0] for r in potential),
            "compute_info_potential_raw": float(comp.getPotentialEnergy()),
            "compute_info_kinetic_raw": float(comp.getKineticEnergy()),
            "xml_arrays": xml["arrays"],
            "native_component_potentials_kj_mol": {
                name: math.fsum(row[3] for row in rows)
                for name, rows in xml["arrays"].items() if name.endswith(".force")},
        }
        if any(not math.isfinite(v) for k in ("positions_nm", "forces_kj_mol_nm") for r in result[k] for v in r):
            raise ValueError("Nonfinite native coordinate/force")
        if not math.isfinite(result["potential_kj_mol"]):
            raise ValueError("Nonfinite native potential")
        return result

    result = {"schema": "multiscale.gala_raw_result.v1", "engine": identity,
              "mode": mode, "near_static_dt_ps": 1e-9 if mode == "singlepoint" else None,
              "electrostatics": plan["electrostatics"], "ewald_kappa_nm_inv": kappa,
              "engine_energy_force_validated": False, "forcefield_ready": False, "md_ready": False,
              "snapshots": [], "exclusion_setup": exclusion_report,
              "adapter_revision": 11, "special_pair_table_setup": pair_table_report,
              "potential_logging": "XMLDump.setOutputLocalForce for every active force",
              "xml_fixed_precision": 12, "xml_head": 48}
    progress("before_application_run")
    if mode == "singlepoint":
        app.run(1)
        progress("before_readback", step=1)
        result["snapshots"].append(snapshot("singlepoint", 1))
    elif mode == "short":
        app.run(16)
        progress("before_readback", step=16)
        result["snapshots"].append(snapshot("short_16", 16))
        progress("before_application_run", from_step=16, steps=16)
        app.run(16)
        progress("before_readback", step=32)
        result["snapshots"].append(snapshot("short_32", 32))
    elif mode == "restart":
        app.run(16)
        progress("before_readback", step=32)
        result["snapshots"].append(snapshot("restart_32", 32))
    else:
        raise ValueError("Unsupported worker mode")
    result["outputs_collected"] = True
    progress("outputs_collected")
    return result


def main():
    faulthandler.enable(all_threads=True)
    request_path = Path(sys.argv[1])
    request = json.loads(request_path.read_text())
    response = Path(request["response"])
    code = 0
    try:
        result = execute(request)
    except Exception as exc:
        code = 1
        result = {"outputs_collected": False, "error_type": type(exc).__name__,
                  "error": str(exc), "traceback": traceback.format_exc(),
                  "engine_energy_force_validated": False, "forcefield_ready": False, "md_ready": False}
    response.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
