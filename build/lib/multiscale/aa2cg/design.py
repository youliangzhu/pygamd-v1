"""Seeded graph label propagation with prescribed bead sizes for known repeat units."""

import json
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.optimize import linear_sum_assignment
from multiscale.core.mol2 import read_mol2, read_heavy_mapping
from multiscale.core.records import file_hash


def propose_groups(atoms, bonds, anchors, sizes):
    graph = nx.Graph()
    ids = [i for i, a in atoms.items() if a["element"] not in {"H", "D", "T"}]
    graph.add_nodes_from(ids)
    weights = {"1": 1.0, "ar": 1.35, "2": 1.75, "3": 2.0}
    for i, j, order in bonds:
        if i in graph and j in graph:
            graph.add_edge(i, j, weight=weights[order])
    if (
        len(anchors) != len(sizes)
        or len(anchors) != len(set(anchors))
        or not set(anchors) <= set(ids)
        or any(type(n) is not int or n < 1 for n in sizes)
        or sum(sizes) != len(ids)
        or not nx.is_connected(graph)
    ):
        raise ValueError(
            "Mapping design needs one distinct heavy anchor per bead and a full allocation of a connected fragment"
        )
    fixed = [ids.index(a) for a in anchors]
    free = [i for i in range(len(ids)) if i not in fixed]
    result = [[a] for a in anchors]
    if free:
        laplacian = nx.laplacian_matrix(graph, nodelist=ids).toarray()
        probabilities = np.linalg.solve(laplacian[np.ix_(free, free)], -laplacian[np.ix_(free, fixed)])
        slots = np.repeat(np.arange(len(anchors)), np.asarray(sizes) - 1)
        costs = -np.log(np.maximum(probabilities[:, slots], 1e-18))
        rows, cols = linear_sum_assignment(costs)
        for i, j in zip(rows, cols):
            result[slots[j]].append(ids[free[i]])
    if not all(nx.is_connected(graph.subgraph(group)) for group in result):
        raise ValueError("Candidate contains a disconnected bead: review the anchors/capacities")
    return [sorted(group) for group in result]


def design(config, constraints, destination=None):
    config = Path(config)
    specs = json.loads(config.read_text("utf-8"))["templates"]
    hints = json.loads(Path(constraints).read_text("utf-8"))
    report = {
        "method": "graph harmonic label propagation + capacity-constrained assignment",
        "constraints_sha256": file_hash(constraints),
        "templates": {},
    }
    source_molecules = {specs[name]["mol2"] for name in hints}
    if source_molecules != {s["mol2"] for s in specs.values()}:
        raise ValueError("A mapping design is required for every distinct atomic template")
    outputs = {}
    for name, rule in hints.items():
        spec = specs[name]
        source = config.parent / spec["mol2"]
        atoms, bonds = read_mol2(source)
        groups = propose_groups(atoms, bonds, rule["anchors"], rule["heavy_atom_counts"])
        reference = config.parent / spec["mapping"]
        reviewed = read_heavy_mapping(reference, atoms) if reference.is_file() else None
        match = groups == [sorted(g) for g in reviewed] if reviewed is not None else None
        report["templates"][name] = {
            "groups": groups,
            "source_sha256": file_hash(source),
            "matches_reviewed_groups": match,
            "reviewed_mapping_sha256": file_hash(reference) if reviewed else None,
        }
        lines = []
        for i, group in enumerate(groups, 1):
            lines.append(f"B{i}")
            lines.extend(f"{a} --- {atoms[a]['element']}" for a in group)
        outputs[name + "_CG_AA.md"] = "\n".join(lines) + "\n"
    report["all_match"] = all(
        row["matches_reviewed_groups"] is True for row in report["templates"].values()
    )
    if destination is not None:
        folder = Path(destination)
        folder.mkdir(parents=True, exist_ok=True)
        outputs["design.json"] = json.dumps(report, ensure_ascii=False, indent=2) + "\n"
        for name, content in outputs.items():
            path = folder / name
            if path.exists() and path.read_text("utf-8") != content:
                raise FileExistsError(
                    f"Mapping proposal changed; keep the previous run in a separate directory: {path}"
                )
            path.write_text(content, encoding="utf-8")
    return report
