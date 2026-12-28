"""Numerical and topology translation for poetry.cu_gala.

The adapter does not assign a force field. It requires explicit per-atom and
per-interaction values from multiscale.forcefield. All emitted files are
validation candidates until an actual target-engine result has passed.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET


def rb_to_opls(coefficients):
    """Exact RB(cos(phi-pi)) -> Gala OPLSCosine, retaining its energy offset.

    Gala takes k0 + k1(1+cos phi) + k2(1-cos 2phi) +
    k3(1+cos 3phi) + k4(1-cos 4phi). This route has no implicit 1-4
    interaction. C5 != 0 is explicitly unsupported, never truncated.
    """
    c = tuple(float(x) for x in coefficients)
    if len(c) != 6 or not all(map(math.isfinite, c)):
        raise ValueError("Six finite RB coefficients are required")
    if c[5] != 0.0:
        raise ValueError("RB C5 != 0 needs a separately validated fifth-harmonic kernel")
    a0 = c[0] + c[2] / 2.0 + 3.0 * c[4] / 8.0
    k1 = -c[1] - 3.0 * c[3] / 4.0
    k2 = -c[2] / 2.0 - c[4] / 2.0
    k3 = -c[3] / 4.0
    k4 = -c[4] / 8.0
    return (a0 - k1 - k2 - k3 - k4, k1, k2, k3, k4, 0.0)


def periodic_to_opls(parameters):
    """Exact periodic phase 0/180, n=1..4 conversion, including signed k."""
    if len(parameters) != 3:
        raise ValueError("Periodic term requires phase, k and multiplicity")
    phase, k, raw_n = map(float, parameters)
    if not all(map(math.isfinite, (phase, k, raw_n))):
        raise ValueError("Nonfinite periodic term")
    n = int(raw_n)
    if n != raw_n or not 1 <= n <= 4:
        raise ValueError("This validated OPLSCosine translation requires periodic n=1..4")
    p = math.remainder(phase, 360.0)
    if abs(p) <= 1e-12:
        sign = 1.0
    elif abs(abs(p) - 180.0) <= 1e-12:
        sign = -1.0
    else:
        raise ValueError("General periodic phases require separate AmberCosine validation")
    coeff = [0.0] * 6
    coeff[n] = sign * k * (1.0 if n % 2 else -1.0)
    coeff[0] = k - coeff[n]
    return tuple(coeff)


def _finite(x, label):
    f = float(x)
    if not math.isfinite(f):
        raise ValueError(f"Nonfinite {label}")
    return f


def _indices(row, n, count):
    ids = list(row["atoms"] if isinstance(row, dict) else row)
    if len(ids) != count or any(type(i) is not int or i < 0 or i >= n for i in ids):
        raise ValueError("Invalid 0-based interaction indices")
    if len(set(ids)) != count:
        raise ValueError("Repeated atoms in interaction")
    return ids


def prepare_model(model, directory, *, allow_diagnostic_fixture=False):
    """Write an explicit XML and adapter plan, without loading any MD engine.

    A model's unresolved scientific validation status is retained. Missing or
    unsupported numerical values stop preparation; they are never filled by
    zero. This public function is a preparation/validation function, not a
    production-approval shortcut.
    """
    from multiscale.forcefield.numeric import MODEL_SCHEMA, UNITS
    if model.get("schema") != MODEL_SCHEMA or model.get("units") != UNITS:
        raise ValueError("Model schema/units do not match multiscale.numeric_ff.v1")
    if not (allow_diagnostic_fixture and model.get("diagnostic_fixture") is True):
        if model.get("parameter_coverage_complete") is not True:
            raise ValueError("Incomplete numerical parameter coverage")
        unsafe = {"assigned_charge_disagrees_with_expected_total", "expected_total_charge_unspecified",
                  "charge_provenance_unspecified", "improper_assignment_policy_unspecified",
                  "missing_numeric_parameters", "ambiguous_numeric_parameters", "coordinates_not_supplied"}
        if unsafe.intersection(model.get("blockers", [])):
            raise ValueError("Unresolved numerical model blockers: " + ", ".join(sorted(unsafe.intersection(model["blockers"]))))
    out = Path(directory)
    out.mkdir(parents=True, exist_ok=True)
    if (out / "model.xml").exists() or (out / "adapter_plan.json").exists():
        raise FileExistsError("Adapter output already exists")
    atoms = model["atoms"]
    n = len(atoms)
    if n < 1:
        raise ValueError("Empty atom model")
    xyz = model["positions_nm"]
    if len(xyz) != n or any(len(p) != 3 for p in xyz):
        raise ValueError("Coordinate count/shape differs from atom count")
    xyz = [[_finite(v, "coordinate") for v in p] for p in xyz]
    if model.get("box_nm") is None:
        raise ValueError("Explicit orthorhombic box_nm is required")
    box = [_finite(v, "box") for v in model["box_nm"]]
    if len(box) != 3 or min(box) <= 0:
        raise ValueError("An orthorhombic positive box is required")
    settings = model.get("settings", {})
    if settings.get("combination_rule", "geometric") != "geometric":
        raise ValueError("This adapter supports geometric sigma/epsilon only")
    coulomb = _finite(settings.get("coulomb_constant", 138.935456), "Coulomb constant")
    dielectric = _finite(settings.get("dielectric", 1.0), "dielectric")
    cutoff = _finite(settings.get("cutoff_nm", min(10.0, min(box) * 0.4)), "cutoff")
    electrostatics = settings.get("electrostatics", "diagnostic_direct_coulomb")
    if electrostatics not in ("diagnostic_direct_coulomb", "periodic_pppm"):
        raise ValueError("Unsupported electrostatic method")
    if coulomb <= 0 or dielectric <= 0 or not 0 < cutoff < min(box) / 2:
        raise ValueError("Invalid Coulomb constant/dielectric/cutoff")
    atom_types, type_params, type_lookup, charge, mass = [], [], {}, [], []
    for i, atom in enumerate(atoms):
        if atom.get("id", i) != i:
            raise ValueError("Atoms must be in 0-based id order")
        m = _finite(atom["mass"], "mass")
        q = _finite(atom["charge"], "charge")
        sigma = _finite(atom["sigma"], "sigma")
        epsilon = _finite(atom["epsilon"], "epsilon")
        if m <= 0 or min(sigma, epsilon) < 0 or (epsilon > 0 and sigma <= 0):
            raise ValueError("Invalid mass/LJ atom parameters")
        key = (sigma, epsilon)
        if key not in type_lookup:
            name = "nb" + str(len(type_lookup))
            type_lookup[key] = name
            type_params.append({"name": name, "sigma_nm": sigma, "epsilon_kj_mol": epsilon})
        atom_types.append(type_lookup[key])
        charge.append(q * math.sqrt(coulomb / dielectric))
        mass.append(m)
    sections = {"bond": [], "angle": [], "dihedral": [], "pair": []}
    banks = {"bonds": {}, "angles": {}, "dihedrals": {}}
    params = {"bonds": [], "angles": [], "dihedrals": []}
    prefixes = {"bonds": "b", "angles": "a", "dihedrals": "d"}
    for kind in ("bonds", "angles", "propers", "impropers"):
        for row in model.get("interactions", {}).get(kind, []):
            category = kind if kind in ("bonds", "angles") else "dihedrals"
            count = 2 if kind == "bonds" else 3 if kind == "angles" else 4
            ids = _indices(row, n, count)
            f = int(row["function"])
            values = tuple(_finite(v, "interaction parameter") for v in row["parameters"])
            if kind in ("bonds", "angles"):
                if f != 1 or len(values) != 2 or values[1] < 0:
                    raise ValueError("Unsupported/invalid harmonic parameter record")
                family = "harmonic"
                converted = (values[1], values[0])
            elif f == 3:
                family = "opls_cosine"
                converted = rb_to_opls(values)
            elif f in (1, 4, 9):
                family = "opls_cosine"
                converted = periodic_to_opls(values)
            elif kind == "impropers" and f == 2:
                raise ValueError("Harmonic improper function 2 is outside this PI/EP validation contract")
            else:
                raise ValueError(f"Unsupported {kind} function {f}")
            key = (family, converted)
            if key not in banks[category]:
                name = prefixes[category] + str(len(banks[category]))
                banks[category][key] = name
                params[category].append({"name": name, "family": family,
                                         "parameters": list(converted)})
            sections["bond" if kind == "bonds" else "angle" if kind == "angles" else "dihedral"].append(
                [banks[category][key], *ids])
    exclusions = set()
    for row in model.get("exclusions", []):
        pair = tuple(sorted(_indices(row, n, 2)))
        if pair in exclusions:
            raise ValueError("Duplicate exclusion pair")
        exclusions.add(pair)
    bond_pairs = {tuple(sorted(row[1:])) for row in sections["bond"]}
    # The documented bond-exclusion API initializes native storage. Its
    # generated pairs must be a subset of the explicit numerical model.
    # A mathematical stencil can deliberately contain unexcluded bonds. For
    # explicit diagnostic fixtures only, the empty constraint topology offers
    # an initialization path which adds no pair. The worker rechecks the XML.
    diagnostic = allow_diagnostic_fixture and model.get("diagnostic_fixture") is True
    if not exclusions:
        exclusion_initializer, initial_pairs = "none", set()
    elif bond_pairs.issubset(exclusions):
        exclusion_initializer, initial_pairs = "bonds", bond_pairs
    elif diagnostic:
        exclusion_initializer, initial_pairs = "empty_constraints", set()
    else:
        raise ValueError("Native exclusion initialization would exclude an unrequested bond pair")
    seen_special, pair_scales = set(), {}
    for row in model.get("pairs14", []):
        ids = tuple(sorted(_indices(row, n, 2)))
        if ids in seen_special or ids not in exclusions:
            raise ValueError("Special pair duplicate or absent from exclusions")
        seen_special.add(ids)
        if not isinstance(row, dict):
            raise ValueError("Special pairs require explicit scale_lj and scale_qq")
        scales = (_finite(row.get("scale_lj", settings.get("fudge_lj", 0.5)), "1-4 LJ scale"),
                  _finite(row.get("scale_qq", settings.get("fudge_qq", 0.5)), "1-4 Coulomb scale"))
        if min(scales) <= 0:
            raise ValueError("Zero/negative special-pair scales need a separate validated path")
        if scales not in pair_scales:
            pair_scales[scales] = "p" + str(len(pair_scales))
        sections["pair"].append([pair_scales[scales], *ids])
    root = ET.Element("galamost_xml", version="1.3")
    config = ET.SubElement(root, "configuration", time_step="0", dimensions="3", natoms=str(n))
    ET.SubElement(config, "box", **dict(zip(("lx", "ly", "lz"), [format(v, ".17g") for v in box])))

    def node(name, rows):
        el = ET.SubElement(config, name, num=str(len(rows)))
        el.text = "\n" + "\n".join(" ".join(format(v, ".17g") if isinstance(v, float) else str(v)
                                               for v in (r if isinstance(r, (list, tuple)) else [r]))
                                   for r in rows) + "\n"
    # Center-wrap coordinates. The image retains the exact unwrapped identity.
    images = [[math.floor(p[k] / box[k] + 0.5) for k in range(3)] for p in xyz]
    wrapped = [[p[k] - box[k] * image[k] for k in range(3)] for p, image in zip(xyz, images)]
    node("position", wrapped)
    node("image", images)
    node("type", atom_types)
    node("mass", mass)
    node("charge", charge)
    node("velocity", model.get("velocities_nm_ps", [[0.0, 0.0, 0.0] for _ in range(n)]))
    for name, rows in sections.items():
        if rows:
            node(name, rows)
    xml_path = out / "model.xml"
    # Keep emitted XML bytes identical on Windows and Linux; text-mode
    # ElementTree.write(path) otherwise translates LF to CRLF on Windows.
    xml_path.write_bytes(ET.tostring(root, encoding="utf-8", xml_declaration=True))
    plan = {
        "schema": "multiscale.gala_explicit_plan.v1", "atom_count": n,
        "backend": "poetry.cu_gala", "length_unit": "nm", "energy_unit": "kJ/mol",
        "time_unit": "ps", "charge_input_unit": "e", "charge_xml_factor": math.sqrt(coulomb / dielectric),
        "coulomb_constant": coulomb, "dielectric": dielectric, "cutoff_nm": cutoff,
        "electrostatics": electrostatics, "LJ_shift": False,
        "pppm_mesh": settings.get("pppm_mesh", [64, 64, 64]),
        "pppm_order": settings.get("pppm_order", 5),
        "type_parameters": type_params, "parameters": params,
        "exclusions": [list(p) for p in sorted(exclusions)],
        "diagnostic_fixture": diagnostic,
        "xml_bond_pairs": [list(p) for p in sorted(bond_pairs)],
        "exclusion_initialization": {
            "initializer": exclusion_initializer,
            "requested_pairs": len(exclusions),
            "initialized_pairs": len(initial_pairs),
            "remaining_explicit_pairs": len(exclusions - initial_pairs),
            "physical_interactions_added": 0,
        },
        "pair_parameters": [{"name": name, "divisor_lj": 1.0 / scales[0], "divisor_qq": 1.0 / scales[1]}
                            for scales, name in pair_scales.items()],
        "special_pair_table": {
            "initializer": "detached_LJEwaldForce.setParams",
            "box_nm": box,
            # LJCoulombPair reads BasicInfo's table, not LJForce's private
            # table, and applies its table cutoff even to explicit 1-4s.
            # In this fixed orthorhombic box every minimum-image distance
            # is <= half its diagonal. A margin avoids float32 rounding at
            # the bound; ordinary neighbor/force cutoffs remain unchanged.
            "cutoff_nm": 0.51 * math.sqrt(sum(v * v for v in box)),
            "scope": "fixed_box_minimum_image_no_14_truncation",
            "added_to_application": False,
        } if pair_scales else None,
        "counts": {k: len(v) for k, v in sections.items()},
        "model_xml_sha256": hashlib.sha256(xml_path.read_bytes()).hexdigest(),
        "parameter_coverage_complete": model.get("parameter_coverage_complete", False),
        "forcefield_ready": False, "md_ready": False,
        "source_model_blockers": model.get("blockers", []),
        "meaning": "Explicit candidate for target numerical validation; not production acceptance.",
    }
    (out / "adapter_plan.json").write_text(json.dumps(plan, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return plan
