"""Explicit local-environment numerical parameter provider.

All numeric values, allowed chemistry and transfer provenance are supplied by
the case input. Missing environments fail; there is no force-field fallback.
"""
from collections import Counter
from itertools import combinations
import math
import json
from pathlib import Path
from multiscale.core.records import file_hash as digest
from multiscale.forcefield.numeric import ParameterLibrary, assemble_model
ORDER = {"1": 1.0, "2": 2.0, "3": 3.0, "ar": 1.5}
def environments(atoms, bonds, *, contract=None, validate=True):
    """Return explicit local keys, preserving aromatic bonds and 3-ring status."""
    n = len(atoms)
    adjacency = [dict() for _ in atoms]
    for b in bonds:
        i, j, order = int(b["i"]), int(b["j"]), str(b["order"])
        if not 0 <= i < n or not 0 <= j < n or i == j or j in adjacency[i]:
            raise ValueError("Molecular bond endpoints are invalid or duplicated")
        if order not in ORDER:
            raise ValueError(f"Unsupported Molecular bond order {order}")
        adjacency[i][j] = adjacency[j][i] = order
    aromatic = [any(o == "ar" for o in adj.values()) for adj in adjacency]
    keys = []
    for i, atom in enumerate(atoms):
        element = atom["element"]
        adj = adjacency[i]
        contract = contract or {}
        if contract.get('neutral_formal_charge', True) and atom.get('formal_charge', 0) != 0:
            raise ValueError('Formal charge is outside the supplied environment contract')
        if validate:
            valence = sum(ORDER[o] for o in adj.values())
            if element not in contract['valences'] or valence not in contract['valences'][element]:
                raise ValueError(f'Atom {i}: unsupported explicit valence {valence}')
        triangle = any(k in adjacency[j] for j, k in combinations(adj, 2))
        key = [element, aromatic[i],
               sorted((atoms[j]["element"], aromatic[j], o) for j, o in adj.items()), triangle]
        keys.append(json.dumps(key, separators=(",", ":")))
    return keys, adjacency, aromatic


def bond_charge_assignment(keys, adjacency, charge_model):
    """Add opposite signed increments on bonds; never redistribute total charge."""
    rows = charge_model["bond_increments"]
    table = {(x["types"][0], x["types"][1], x["order"]): x for x in rows}
    charges = [0.0] * len(keys)
    contributions = [[] for _ in keys]
    missing = []
    gauge = [0.0] * len(keys)
    for i, adj in enumerate(adjacency):
        for j, order in adj.items():
            if i >= j or keys[i] == keys[j]:
                continue
            left, right = sorted((keys[i], keys[j]))
            row = table.get((left, right, order))
            if row is None:
                missing.append({"atoms": [i, j], "order": order, "environments": [left, right]})
                continue
            sign = 1 if keys[i] == left else -1
            value = sign * float(row["increment_e"])
            contributions[i].append(value)
            contributions[j].append(-value)
            g = sign * float(row.get("null_direction", 0.0))
            gauge[i] += g
            gauge[j] -= g
    if missing:
        raise ValueError("Uncovered bond-charge environments: " + json.dumps(missing[:8]))
    for i, values in enumerate(contributions):
        charges[i] = math.fsum(values)
    max_gauge = max(map(abs, gauge), default=0.0)
    # The single null-space gauge of the fit must not affect charges on a new
    # graph. Otherwise a minimum-norm coefficient vector alone is insufficient.
    if max_gauge > 1e-9:
        raise ValueError(f"Local-environment charge fit has an unresolved transfer direction on this graph: {max_gauge}")
    return charges, {"total_e": math.fsum(charges),
                     "maximum_null_direction_charge_e": max_gauge,
                     "minimum_e": min(charges, default=0.0), "maximum_e": max(charges, default=0.0),
                     "global_charge_adjustment_applied": False}


def assemble_local(graph, asset_path, *, provenance=None):
    """Instantiate the internal Local-environment candidate on an existing chemical graph."""
    asset_path = Path(asset_path).resolve()
    asset = json.loads(asset_path.read_text(encoding='utf-8'))
    original_atoms, bonds = graph["atoms"], graph["bonds"]
    keys, adjacency, aromatic = environments(original_atoms, bonds, contract=asset["chemical_contract"])
    unknown = Counter(k for k in keys if k not in asset["environments"])
    if unknown:
        raise ValueError("Unknown Local-environment atom environments: " + json.dumps(dict(unknown)))
    charges, charge_check = bond_charge_assignment(keys, adjacency, asset["charge_model"])
    atoms = []
    for i, (atom, key) in enumerate(zip(original_atoms, keys)):
        data = asset["environments"][key]
        atoms.append({"id": i, "uid": atom["uid"], "element": atom["element"],
                      "mass": data["mass"], "sigma": data["sigma"], "epsilon": data["epsilon"],
                      "charge": charges[i], "bonded_type": data["type"],
                      "source_bonded_class": data["native_bonded_class"],
                      "chemical_environment": data["type"]})
    # Center is second. Choose the non-ring substituent first; the two aromatic
    # neighbors follow in stable UID order. This policy is independent of BOSS
    # Z-matrix traversal and adds exactly one aromatic planarity term per center.
    impropers, overrides = [], []
    for center, is_aromatic in enumerate(aromatic):
        if not is_aromatic:
            continue
        ring = [j for j, o in adjacency[center].items() if o == "ar"]
        substituent = [j for j, o in adjacency[center].items() if o != "ar"]
        if len(ring) != 2 or len(substituent) != 1:
            raise ValueError("Unexpected Local-environment aromatic improper center")
        ring.sort(key=lambda j: atoms[j]["uid"])
        ids = [substituent[0], center, *ring]
        impropers.append({"atoms": ids, "function": 4})
        overrides.append({"atoms": ids, "function": 4,
                          "parameters": list(asset["improper_model"]["parameters"]),
                          "provenance": {"source": asset.get("source_label", str(asset_path)) + ":aromatic_planarity_policy",
                                         "comment": asset["improper_model"]["policy"]}})
    lib = ParameterLibrary.from_dict(asset["numeric_library"])
    model = assemble_model(atoms, bonds, lib, positions_nm=graph.get("positions_nm"),
                           box_nm=graph.get("box_nm"), impropers=impropers,
                           overrides={"impropers": overrides},
                           improper_policy=asset["improper_model"]["policy"],
                           expected_total_charge=0.0, charge_tolerance=1e-8,
                           charge_provenance={"model": asset["charge_model"].get("name", "supplied_bond_increments"),
                                              "source": asset.get("source_label", str(asset_path)),
                                              "training_residuals": asset["charge_model"]["fit_report"],
                                              "new_QM_charge_calculation": False,
                                              "independent_charge_validation": False},
                           provenance={"case": graph.get("case", "material"), "parameter_asset_sha256": digest(asset_path),
                                       **dict(provenance or {})})
    model["charge"]["policy"] = asset.get("charge_policy", "supplied_antisymmetric_bond_increments")
    model["charge"]["transfer_check"] = charge_check
    if any(abs(q) > 1e-8 for q in model["charge"]["component_charges_e"]):
        raise ValueError("Local-environment charge increments did not conserve component neutrality")
    model["candidate_model_changes"] = asset.get("candidate_model_changes", {})
    model["physical_review_required"] = list(asset.get("physical_review_required", []))
    return model


def coverage_summary(model):
    """Small return record; do not duplicate a full network in the review ZIP."""
    c = model["coverage"]
    return {"schema": "multiscale.parameter_coverage.v1", "atoms": len(model["atoms"]),
            "required_terms": c["required"], "emitted_terms": c["emitted_terms"],
            "explicit_zero_terms": c["explicit_zero_terms"],
            "missing_count": len(c["missing"]), "ambiguous_count": len(c["ambiguous"]),
            "missing_examples": c["missing"][:30], "ambiguous_examples": c["ambiguous"][:30],
            "parameter_coverage_complete": model["parameter_coverage_complete"],
            "exclusions": len(model["exclusions"]), "pairs14": len(model["pairs14"]),
            "charge": model["charge"], "blockers": model["blockers"],
            "physical_review_required": model["physical_review_required"],
            "forcefield_ready": False, "md_ready": False}
