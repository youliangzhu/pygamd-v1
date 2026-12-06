"""Recover oriented linear growth from immutable initial bead tags and native flags."""

from collections import Counter
from itertools import combinations
import numpy as np
from scipy.spatial.transform import Rotation
from .cg_xml import read_native_graph
from .geometry import minimum_image_orthorhombic


def trace(initial, final, species, changes):
    old = initial["types"]
    new = final["types"]
    n = len(old)
    if len(new) != n or any(initial["flags"]["cris"]):
        raise ValueError("Growth requires the original zero-reaction frame and identical tag count")
    sites = {i for i, t in enumerate(old) if t in species}
    roots = {i for i, v in enumerate(initial["flags"]["init"]) if v == 1}
    if not roots or roots - sites:
        raise ValueError("Initial active site is not a declared backbone bead")

    def edges(frame):
        return {(min(i, j), max(i, j)): label for label, i, j in frame["bonds"]}

    before, after = edges(initial), edges(final)
    if any(after.get(edge) != label for edge, label in before.items()):
        raise ValueError("An initial monomer bond was lost or relabelled")
    nbr = {i: set() for i in sites}
    for i, j in after.keys() - before.keys():
        if i not in sites or j not in sites:
            raise ValueError("Unexpected reaction at a spectator bead")
        nbr[i].add(j)
        nbr[j].add(i)
    chains = {}
    ordered = {}
    visited = set()
    for root in sorted(roots):
        path = []
        prev = None
        cur = root
        while True:
            if cur in visited:
                raise ValueError("Cycle or two initiators on the same backbone")
            visited.add(cur)
            path.append(cur)
            onward = nbr[cur] - {prev}
            if not onward:
                break
            if len(onward) != 1:
                raise ValueError("Branched linear-growth backbone")
            (nxt,) = onward
            ordered[min(cur, nxt), max(cur, nxt)] = (cur, nxt)
            prev, cur = cur, nxt
        chains[root] = path
    degree = [len(nbr.get(i, ())) for i in range(n)]
    if sum(degree) != 2 * len(ordered) or final["flags"]["cris"] != degree:
        raise ValueError("Unrooted reaction or reaction counters disagree with the backbone")
    tips = {p[-1] for p in chains.values()}
    if final["flags"]["init"] != [int(i in tips) for i in range(n)]:
        raise ValueError("Final active flags disagree with oriented chain ends")
    for i, t in enumerate(old):
        if new[i] != (changes.get(t, t) if degree[i] else t):
            raise ValueError(f"Unexpected type or state for bead {i}")
    return chains, ordered


def frame_history(start, product, field, spec):
    from multiscale.forcefield.cg_export import _read_file

    source = read_native_graph(start)
    final = read_native_graph(product)
    species = spec["site_species"]
    chains, events = trace(source, final, species, spec["type_changes"])
    params = _read_file(field)
    adjacency = [set() for _ in final["types"]]
    for label, i, j in final["bonds"]:
        if label not in params["bond_params"]:
            raise ValueError("Missing CG bond parameter " + label)
        adjacency[i].add(j)
        adjacency[j].add(i)
    expected = {
        (min(i, k), j, max(i, k)) for j, ns in enumerate(adjacency) for i, k in combinations(ns, 2)
    }
    angles = set()
    for label, i, j, k in final["angles"]:
        if label not in params["angle_params"]:
            raise ValueError("Missing CG angle parameter " + label)
        angles.add((min(i, k), j, max(i, k)))
    if angles != expected or len(angles) != len(final["angles"]):
        raise ValueError("Incomplete or duplicate generated angle graph")
    sequences = [[species[source["types"][tag]] for tag in p] for p in chains.values()]
    return {
        "new_backbone_bonds": len(events),
        "active_chains": len(chains),
        "chain_lengths": [len(p) for p in sequences],
        "mixed_chains": sum(len(set(p)) > 1 for p in sequences),
        "directed_dyads": dict(Counter(a + "->" + b for p in sequences for a, b in zip(p, p[1:]))),
        "side_reactions": 0,
        "angle_count": len(angles),
        "parameter_coverage_complete": True,
    }


def orient_fragment(placed, template, cg, start, bead, ends, previous, following):
    """Orient an underdetermined template about its mapped center or two-site axis."""
    if previous is None and following is None:
        return placed
    anchor = cg["xyz"][start + bead]
    tangent = np.zeros(3)
    for tag, sign in ((previous, -1), (following, 1)):
        if tag is not None:
            d = minimum_image_orthorhombic(cg["xyz"][tag] - anchor, cg["box"])
            tangent += sign * d / max(np.linalg.norm(d), 1e-12)
    a, b = ends
    direction = placed[b] - placed[a]
    if len(template["groups"]) == 2:
        axis = minimum_image_orthorhombic(cg["xyz"][start + 1 - bead] - anchor, cg["box"])
        axis /= max(np.linalg.norm(axis), 1e-12)
        x = direction - axis * np.dot(axis, direction)
        y = tangent - axis * np.dot(axis, tangent)
        if min(np.linalg.norm(x), np.linalg.norm(y)) < 1e-9:
            return placed
        angle = np.arctan2(np.dot(axis, np.cross(x, y)), np.dot(x, y))
        rot = Rotation.from_rotvec(angle * axis)
    else:
        if np.linalg.norm(tangent) < 1e-9:
            return placed
        rot, _ = Rotation.align_vectors(
            [tangent / np.linalg.norm(tangent)], [direction / np.linalg.norm(direction)]
        )
    center = np.mean([placed[i] for i in template["groups"][bead]], axis=0)
    return {i: rot.apply(p - center) + center for i, p in placed.items()}
