"""Explicit-H acyclic alkane/monoalkene OPLS-AA numerical assignment."""

from pathlib import Path
import json
from dataclasses import replace
from .numeric import assemble_model, load_bundled_library, ParameterLibrary, MissingParameter
from multiscale.core.records import file_hash


def assign(graph, source):
    cfg = json.loads(Path(source).read_text("utf8"))
    if cfg["schema"] != "multiscale.opls.hydrocarbon.v1":
        raise ValueError("Unknown hydrocarbon parameter declaration")
    atoms = graph["atoms"]
    bonds = graph["bonds"]
    nbr = [[] for _ in atoms]
    for b in bonds:
        i, j = b["i"], b["j"]
        order = int(b["order"])
        if order not in (1, 2):
            raise ValueError("Unsupported hydrocarbon bond")
        nbr[i].append((j, order))
        nbr[j].append((i, order))
    double = [any(o == 2 for _, o in ns) for ns in nbr]
    library = load_bundled_library()
    rows = []
    for a, ns in zip(atoms, nbr):
        i = a["id"]
        elem = a["element"]
        if elem == "C" and sum(o for _, o in ns) == 4:
            h = sum(atoms[j]["element"] == "H" for j, _ in ns)
            key = "alkene_carbon_by_H" if double[i] else "alkane_carbon_by_H"
            kind = cfg[key][str(h)]
        elif elem == "H" and len(ns) == 1 and atoms[ns[0][0]]["element"] == "C" and ns[0][1] == 1:
            kind = cfg["alkene_H" if double[ns[0][0]] else "alkane_H"]
        else:
            raise ValueError(f"Unsupported hydrocarbon environment at {a['uid']}")
        p = library.atom_type(kind)
        rows.append(
            {
                **a,
                "opls_type": kind,
                "bonded_type": p["bonded_type"],
                "mass": p["mass"],
                "charge": p["template_charge"],
                "sigma": p["sigma"],
                "epsilon": p["epsilon"],
            }
        )
    additions = []
    for rule in cfg.get("proper_transfers", []):
        target = tuple(rule["target"])
        try:
            library.match("propers", target)
        except MissingParameter:
            donors = library.match("propers", rule["donor"])
            for donor in donors:
                additions.append(
                    replace(
                        donor,
                        types=target,
                        comment=f'Transfer from {"-".join(rule["donor"])}. {rule["status"]}',
                    )
                )
    if additions:
        library = ParameterLibrary(
            (*library.records, *additions), library.atomtypes, library.provenance, library.macros
        )
    model = assemble_model(
        rows,
        [(b["i"], b["j"]) for b in bonds],
        library,
        positions_nm=graph["positions_nm"],
        box_nm=graph["box_nm"],
        impropers=[],
        improper_policy="Acyclic alkane/terminal alkene; alkene planarity represented by CM=CM proper torsion terms.",
        expected_total_charge=cfg["expected_charge"],
        charge_provenance="Bundled OPLS-AA atom-type charges",
        provenance={
            **graph["provenance"],
            "parameter_source_sha256": file_hash(source),
            "parameter_method": "opls_hydrocarbon",
            "case": graph["case"],
        },
    )
    model["physical_review_required"] = [r["status"] for r in cfg.get("proper_transfers", [])]
    return model
