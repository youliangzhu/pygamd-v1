"""Material-independent constrained network geometry for CG2AA.

Source geometry, product geometry classes, stereo centers and edited-atom
placement constraints are explicit graph/configuration inputs. The objective
is a geometric penalty, not a substitute for PyGAMD dynamics or a force field.
"""
from __future__ import annotations
import csv
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import time
for _variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_variable] = "1"
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from .ring_audit import audit_ring_bond_intersections
from .geometry import kabsch_fit as kabsch
from multiscale.core.records import file_hash as sha256, write_json
SCHEMA = "multiscale.network_geometry.v1"
VERSION = "1.0.0"
def mi(delta, box):
    """Orthorhombic minimum image; never globally unwrap a periodic network."""
    return delta - box * np.rint(delta / box)


def norm(value, axis=-1):
    return np.sqrt(np.sum(value * value, axis=axis))


def unit(value):
    return value / np.maximum(norm(value), 1e-12)[..., None]


def scatter(indices, values, n):
    """Faster than np.add.at for repeated atom indices."""
    return np.stack([np.bincount(indices, weights=values[:, dim], minlength=n) for dim in range(3)], axis=1)


def summary(values):
    values = np.asarray(values)
    if not values.size:
        return {"count": 0}
    return {"count": int(values.size), "minimum": float(np.min(values)),
            "median": float(np.median(values)), "p95": float(np.quantile(values, .95)),
            "p99": float(np.quantile(values, .99)), "maximum": float(np.max(values)),
            "rms": float(np.sqrt(np.mean(values * values)))}


class Graph:
    def __init__(self, directory):
        self.path=Path(directory).resolve()
        path=self.path/'graph.json'
        model=json.loads(path.read_text(encoding='utf-8'))
        if model.get('schema') != 'multiscale.template_graph.v1' or not model['status']['graph_ok']:
            raise ValueError('A successful multiscale template graph is required')
        self.model=model; self.input_hashes={'graph.json':sha256(path)}
        self.atoms=model['atoms']; self.monomers=model['monomers']; self.templates=model['templates']
        self.events=model['geometry_events']; self.config=model['geometry_config']
        self.mapping=[{'heavy_atom_indices':g} for g in model['bead_membership']]
        self.n=len(self.atoms)
        self.bonds=np.array([[b['i'],b['j']] for b in model['bonds']],dtype=np.int32).reshape(-1,2)
        self.bond_orders=np.array([b['order'] for b in model['bonds']])
        self.new_bonds=np.array([b['origin']!='source_template' for b in model['bonds']])
        self.box=np.asarray(model['box_nm'],dtype=float)
        self.cg=np.array(model['cg_reference_positions_nm'])
        self.elements=np.array([a['element'] for a in self.atoms]); self.uids=np.array([a['uid'] for a in self.atoms])
        self.monomer_ids=np.array([a['source_monomer_id'] for a in self.atoms],dtype=np.int32)
        self.component_ids=np.array([a['aa_component_id'] for a in self.atoms],dtype=np.int32)
        self.source_ids=np.array([a['source_atom_id'] for a in self.atoms],dtype=np.int32)
        self.source_cg=np.array([a['source_cg_index'] for a in self.atoms],dtype=np.int32)
        self.final_cg=np.array([a['final_attachment_cg_index'] for a in self.atoms],dtype=np.int32)
        self.heavy=np.flatnonzero(~np.isin(self.elements,['H','D','T']))
        self.adjacency=[[] for _ in self.atoms]
        for i,j in self.bonds:
            self.adjacency[i].append(int(j)); self.adjacency[j].append(int(i))
        self.h_parent=np.full(self.n,-1,dtype=np.int32)
        for i in np.flatnonzero(np.isin(self.elements,['H','D','T'])):
            if len(self.adjacency[i]) != 1: raise ValueError('Invalid hydrogen connectivity')
            self.h_parent[i]=self.adjacency[i][0]
        self.source_xyz=np.array(model['source_positions_nm'])
        self.heavy_cg=self.final_cg[self.heavy]
        self.heavy_counts=np.bincount(self.heavy_cg,minlength=len(self.cg))
        if np.any(self.heavy_counts==0): raise ValueError('Empty mapping group')
        def event_atoms(kind):
            width=3 if kind=='angle_gates' else 2
            return np.array([row['atoms'] for e in self.events for row in e.get(kind,[])],dtype=np.int32).reshape(-1,width)
        self.primary_bonds=event_atoms('primary_bonds')
        self.secondary_bonds=event_atoms('secondary_bonds')
        self.edited_wedges=event_atoms('angle_gates')
        self.build_constraints()

    def build_constraints(self):
        classes=[]
        for i,a in enumerate(self.atoms):
            label=a.get('geometry_class')
            if label is None:
                rule=self.config['atom_classes'][a['element']]
                label=rule.get('aromatic') if a['aromatic'] else None
                if label is None and self.h_parent[i]>=0:
                    parent=self.atoms[self.h_parent[i]].get('geometry_class')
                    label=rule.get('parent_classes',{}).get(parent)
                label=label or rule['default']
            classes.append(label)
        def match(actual,pattern):
            return all(p=='*' or p==a for a,p in zip(actual,pattern)) or all(p=='*' or p==a for a,p in zip(actual[::-1],pattern))
        lengths=norm(self.source_xyz[self.bonds[:,0]]-self.source_xyz[self.bonds[:,1]])
        for k,(i,j) in enumerate(self.bonds):
            for rule in self.config['bond_targets']:
                if rule.get('new_only',False) and not self.new_bonds[k]: continue
                if match([classes[i],classes[j]],rule['classes']):
                    lengths[k]=rule['nm']; break
            else:
                if self.monomer_ids[i]!=self.monomer_ids[j]:
                    raise ValueError('No declared geometry prior for an inter-template bond')
        self.bond_targets=lengths
        lookup_length={tuple(sorted((int(i),int(j)))):r for (i,j),r in zip(self.bonds,lengths)}
        angles,targets,priors,specials=[],[],[],[]
        for center,neighbors in enumerate(self.adjacency):
            for left,right in itertools.combinations(sorted(neighbors),2):
                angles.append((left,center,right)); special=self.atoms[center].get('geometry_class') is not None
                specials.append(special); target=None
                if special:
                    for rule in self.config['angle_targets']:
                        if match([classes[left],classes[center],classes[right]],rule['classes']):
                            target=math.cos(math.radians(rule['degrees'])); priors.append(rule.get('source','declared_geometry')); break
                    if target is None: raise ValueError('Missing declared product angle geometry')
                else:
                    if not self.monomer_ids[left]==self.monomer_ids[center]==self.monomer_ids[right]:
                        raise ValueError('No declared inter-template angle geometry')
                    a=self.source_xyz[left]-self.source_xyz[center]; b=self.source_xyz[right]-self.source_xyz[center]
                    target=float(np.clip(np.dot(a,b)/(norm(a)*norm(b)),-1,1)); priors.append('source_template_angle')
                targets.append(target)
        self.angles=np.asarray(angles,dtype=np.int32).reshape(-1,3)
        self.angle_targets=np.asarray(targets); self.angle_priors=np.asarray(priors); self.product_angles=np.asarray(specials)
        # Aromaticity comes only from the immutable source ar bond graph.
        ar_adj = {}
        for (i, j), order in zip(self.bonds, self.bond_orders):
            if order == "ar":
                ar_adj.setdefault(int(i), []).append(int(j)); ar_adj.setdefault(int(j), []).append(int(i))
        rings, seen = [], set()
        for root in sorted(ar_adj):
            if root in seen:
                continue
            queue, component = [root], []
            seen.add(root)
            while queue:
                node = queue.pop(); component.append(node)
                for other in ar_adj[node]:
                    if other not in seen:
                        seen.add(other); queue.append(other)
            if len(component) != 6 or any(len(ar_adj[i]) != 2 for i in component):
                raise ValueError("This restricted geometry model requires source six-membered aromatic rings")
            rings.append(sorted(component))
        self.rings = np.asarray(rings, dtype=np.int32).reshape(-1, 6)
        ring_pairs = np.array([pair for ring in rings for pair in itertools.combinations(ring, 2)], dtype=np.int32).reshape(-1, 2)
        self.ring_pairs = ring_pairs
        self.ring_targets = norm(self.source_xyz[ring_pairs[:, 0]] - self.source_xyz[ring_pairs[:, 1]])
        # Explicit source-ID stereo tuples, independent of material names.
        chirals=[]
        for m in self.monomers:
            ids={a['source_atom_id']:a['aa_index'] for a in self.atoms[m['aa_start']:m['aa_start']+m['aa_count']]}
            chirals.extend(tuple(ids[v] for v in q) for q in self.templates[m['template']].get('chirals',[]))
        self.chirals = np.array(chirals, dtype=np.int32).reshape(-1, 4)
        vectors = self.source_xyz[self.chirals[:, 1:]] - self.source_xyz[self.chirals[:, :1]]
        self.chiral_sign = np.sign(np.einsum("ij,ij->i", vectors[:, 0], np.cross(vectors[:, 1], vectors[:, 2])))
        self.chiral_denom = np.array([np.prod([lookup_length[tuple(sorted((int(c), int(v))))] for v in (a, b, d)]) for c, a, b, d in self.chirals])
        self.chiral_floor = .35
        # Exclude precisely final-graph 1-2 and 1-3 pairs from the severe
        # overlap penalty. Intramonomer nonlocal clashes remain included.
        excluded = np.concatenate([self.bonds, self.angles[:, [0, 2]]])
        excluded.sort(axis=1)
        self.excluded_codes = np.unique(excluded[:, 0].astype(np.int64) * self.n + excluded[:, 1])
        self.constraint_counts = {"bonds": len(self.bonds), "angles": len(self.angles),
                                  "aromatic_rings": len(self.rings), "ring_pair_distances": len(ring_pairs),
                                  "preserved_substituted_carbons": len(chirals),
                                  "final_graph_1_2_and_1_3_exclusions": len(self.excluded_codes)}
        # A deterministic spanning forest is used only to measure integer
        # cycle windings, never to force the periodic network into one image.
        edge_adj = [[] for _ in self.atoms]
        for edge, (i, j) in enumerate(self.bonds):
            edge_adj[i].append((int(j), edge, 1))
            edge_adj[j].append((int(i), edge, -1))
        visited, tree = set(), []
        for root in range(self.n):
            if root in visited:
                continue
            visited.add(root)
            queue = [root]
            for parent in queue:
                for child, edge, sign in edge_adj[parent]:
                    if child not in visited:
                        visited.add(child); queue.append(child)
                        tree.append((child, parent, edge, sign))
        self.winding_tree = tree
        reference_xyz = self.cg[self.final_cg]
        reference_images = -np.rint((reference_xyz[self.bonds[:, 1]] - reference_xyz[self.bonds[:, 0]]) / self.box).astype(np.int32)
        self.reference_cycle_images = self.cycle_images(reference_images)

    def cycle_images(self, edge_images):
        labels = np.zeros((self.n, 3), dtype=np.int32)
        for child, parent, edge, sign in self.winding_tree:
            labels[child] = labels[parent] + sign * edge_images[edge]
        return labels[self.bonds[:, 0]] + edge_images - labels[self.bonds[:, 1]]

    def periodic_embedding_audit(self, xyz):
        wrapped = np.mod(xyz, self.box)
        images = -np.rint((wrapped[self.bonds[:, 1]] - wrapped[self.bonds[:, 0]]) / self.box).astype(np.int32)
        cycles = self.cycle_images(images)
        mismatch = np.any(cycles != self.reference_cycle_images, axis=1)
        ranks = []
        for component in range(int(self.component_ids.max()) + 1):
            mask = self.component_ids[self.bonds[:, 0]] == component
            selected, ref = cycles[mask], self.reference_cycle_images[mask]
            ranks.append({"component_id": component,
                          "AA_winding_rank": int(np.linalg.matrix_rank(selected.astype(float))),
                          "CG_attachment_reference_winding_rank": int(np.linalg.matrix_rank(ref.astype(float))),
                          "nonzero_fundamental_cycles": int(np.any(selected != 0, axis=1).sum())})
        return {"AA_cycle_images_equal_CG_attachment_reference": bool(not mismatch.any()),
                "mismatched_fundamental_cycle_count": int(mismatch.sum()),
                "AA_cycle_images_sha256": hashlib.sha256(cycles.astype("<i4").tobytes()).hexdigest(),
                "CG_reference_cycle_images_sha256": hashlib.sha256(self.reference_cycle_images.astype("<i4").tobytes()).hexdigest(),
                "component_winding_ranks": ranks,
                "reference_convention": "Each AA vertex is located at its final heavy-attachment CG coordinate; AA edges use CG minimum-image differences. Canonical AA spanning-forest cycle lattice vectors are compared exactly.",
                "does_not_prove": "No claim of preserved knotting, entanglement, or absence of chain/ring intersections"}

    def neighbor_pairs(self, xyz, radius=.30):
        pairs = cKDTree(np.mod(xyz, self.box), boxsize=self.box).query_pairs(radius, output_type="ndarray")
        if not len(pairs):
            return pairs.astype(np.int32)
        codes = pairs[:, 0].astype(np.int64) * self.n + pairs[:, 1]
        where = np.searchsorted(self.excluded_codes, codes)
        excluded = (where < len(self.excluded_codes)) & (self.excluded_codes[np.minimum(where, len(self.excluded_codes) - 1)] == codes)
        return pairs[~excluded].astype(np.int32)

    def steric_floor(self, pairs, scale=1.):
        nh = (self.elements[pairs[:, 0]] == "H").astype(int) + (self.elements[pairs[:, 1]] == "H").astype(int)
        # Conservative overlap diagnostics, not LJ sigma or atomic radii.
        return np.choose(nh, [.20, .15, .10]) * scale


def initialize(graph):
    """Local rigid aromatic fragments + flexible bead fragments; no global unwrap."""
    xyz, rigid = np.empty((graph.n, 3)), np.empty((graph.n, 3))
    rotations = np.empty((graph.n, 3, 3))
    maximum_unwrap_residual = 0.
    for m in graph.monomers:
        start, count = m["aa_start"], m["aa_count"]
        gs, gc = m["cg_start"], m["cg_count"]
        template = graph.templates[m["template"]]
        source = graph.source_xyz[start:start + count]
        groups = [np.array(r["heavy_atom_indices"]) - start for r in graph.mapping[gs:gs + gc]]
        centers = np.array([source[group].mean(axis=0) for group in groups])
        cg_local = graph.cg[gs:gs + gc]
        aa_to_group = {}
        for k, group in enumerate(groups):
            for index in group:
                aa_to_group[int(index)] = k
        adj = [set() for _ in groups]
        source_adj = [[] for _ in range(count)]
        for bond in template["bonds"]:
            i, j = [v - 1 for v in bond["source_atom_ids"]]
            source_adj[i].append(j); source_adj[j].append(i)
            if i in aa_to_group and j in aa_to_group:
                a, b = aa_to_group[i], aa_to_group[j]
                if a != b:
                    adj[a].add(b); adj[b].add(a)
        unwrapped = np.full_like(cg_local, np.nan)
        unwrapped[0] = cg_local[0]
        queue, visited = [0], {0}
        while queue:
            node = queue.pop()
            for other in sorted(adj[node]):
                desired = unwrapped[node] + mi(cg_local[other] - cg_local[node], graph.box)
                if other not in visited:
                    visited.add(other); queue.append(other); unwrapped[other] = desired
                else:
                    maximum_unwrap_residual = max(maximum_unwrap_residual, float(norm(desired - unwrapped[other])))
        if len(visited) != gc:
            raise ValueError("Disconnected source monomer heavy-CG graph")
        rotation, translation = kabsch(centers, unwrapped)
        rigid[start:start + count] = source @ rotation + translation
        # Each nonaromatic bead can rotate independently based on its two-hop
        # neighborhood, while its own mapped heavy center starts on its CG bead.
        for k, group in enumerate(groups):
            local = {k} | adj[k]
            for neighbor in tuple(local):
                local.update(adj[neighbor])
            local = sorted(local)
            r, _ = kabsch(centers[local], unwrapped[local])
            xyz[start + group] = (source[group] - centers[k]) @ r + unwrapped[k]
            rotations[start + group] = r
        # Keep each source benzene ring intact at initialization.
        for ring in graph.rings[(graph.rings[:, 0] >= start) & (graph.rings[:, 0] < start + count)]:
            local_ring = ring - start
            touched = sorted({aa_to_group[int(i)] for i in local_ring})
            r, t = kabsch(centers[touched], unwrapped[touched])
            xyz[ring] = source[local_ring] @ r + t
            rotations[ring] = r
        for i, atom in enumerate(template["atoms"]):
            if atom["element"] == "H":
                parent = source_adj[i][0]
                xyz[start + i] = xyz[start + parent] + (source[i] - source[parent]) @ rotations[start + parent]
                rotations[start + i] = rotations[start + parent]
    # Correct any initial source-C stereochemistry inverted by independent
    # neighboring bead frames. This changes coordinates only, never identities.
    seed_reflections = 0
    for quad, sign in zip(graph.chirals, graph.chiral_sign):
        center, back, terminal, oxygen = quad
        va, vb, vc = mi(xyz[[back, terminal, oxygen]] - xyz[center], graph.box)
        plane_normal = unit(np.cross(va, vb))
        if np.dot(plane_normal, vc) * sign < 0:
            for atom in [int(oxygen)] + [i for i in graph.adjacency[center] if graph.elements[i] == "H"]:
                delta = mi(xyz[atom] - xyz[center], graph.box)
                xyz[atom] = xyz[center] + delta - 2 * np.dot(delta, plane_normal) * plane_normal
            seed_reflections += 1
    # Place declared edited atoms from their final local attachment geometry.
    for event in graph.events:
        for placement in event.get('placements',[]):
            anchor, atom, neighbor, reference=placement['atoms']
            axis=unit(mi(xyz[neighbor]-xyz[anchor],graph.box))
            other=mi(xyz[reference]-xyz[anchor],graph.box)
            tangent=-(other-np.dot(other,axis)*axis)
            if norm(tangent)<1e-8: tangent=np.cross(axis,np.eye(3)[int(np.argmin(np.abs(axis)))])
            theta=math.radians(placement['degrees'])
            xyz[atom]=xyz[anchor]+placement['nm']*(math.cos(theta)*axis+math.sin(theta)*unit(tangent))
    if maximum_unwrap_residual > 1e-5:
        raise ValueError("An original monomer is not single-image-unwrappable under its internal graph")
    return xyz, {"algorithm": "two-hop local heavy-COG frames plus rigid source-aromatic rings",
                 "source_monomer_unwrap_max_cycle_residual_nm": maximum_unwrap_residual,
                 "initial_chirality_coordinate_reflections": seed_reflections,
                 "whole_template_rigid_primary_bonds_nm": summary(norm(mi(rigid[graph.primary_bonds[:, 0]] - rigid[graph.primary_bonds[:, 1]], graph.box))),
                 "mapping_convention": "unweighted center of geometry of source-mapped heavy atoms; H is not in the CG anchor",
                 "CG_mass_or_COM_used": False, "edited_atom_placements": len(graph.events)}


class Objective:
    """Analytic gradient of local, explicitly nonphysical geometry penalties."""
    def __init__(self, graph, weights, pairs=None, steric_scale=1.):
        self.graph, self.weights = graph, weights
        self.pairs = np.empty((0, 2), dtype=np.int32) if pairs is None else pairs
        self.floor = graph.steric_floor(self.pairs, steric_scale)
        self.steric_scale = steric_scale
        self.neighbor_reference = None
        self.neighbor_rebuilds = 0
        self.last_terms = {}
        self.evaluations = 0

    def __call__(self, flat):
        g = self.graph
        x = flat.reshape(g.n, 3)
        # Every objective evaluation, including line-search trial points, must
        # contain all nonzero compact-support repulsions. List radius .30 nm,
        # maximum floor .20 nm, and <.045 nm displacement per atom leave
        # >.01 nm safety even if both members move toward one another.
        if self.weights["repulsion"] and (self.neighbor_reference is None or
                np.max(norm(mi(x - self.neighbor_reference, g.box))) > .045):
            self.pairs = g.neighbor_pairs(x, .30)
            self.floor = g.steric_floor(self.pairs, self.steric_scale)
            self.neighbor_reference = x.copy()
            self.neighbor_rebuilds += 1
        gradient = np.zeros_like(x)
        terms = {}
        def pair_term(name, pairs, target, weight, hinge=False):
            if not np.any(weight) or not len(pairs):
                terms[name] = 0.; return
            delta = mi(x[pairs[:, 0]] - x[pairs[:, 1]], g.box)
            distance = np.maximum(norm(delta), 1e-12)
            error = distance - target
            if hinge:
                error = np.minimum(error, 0.)
            terms[name] = .5 * float(np.dot(error, weight * error))
            vector = (weight * error / distance)[:, None] * delta
            gradient[:] += scatter(pairs[:, 0], vector, g.n) - scatter(pairs[:, 1], vector, g.n)
        bond_weights = self.weights["bond"] * np.where(g.new_bonds, self.weights.get("new_bond_fraction", 1.), 1.)
        pair_term("bond", g.bonds, g.bond_targets, bond_weights)
        pair_term("ring_distance", g.ring_pairs, g.ring_targets, self.weights["ring"])
        pair_term("repulsion", self.pairs, self.floor, self.weights["repulsion"], True)
        a, c, b = g.angles.T
        u, v = mi(x[a] - x[c], g.box), mi(x[b] - x[c], g.box)
        ru, rv = np.maximum(norm(u), 1e-12), np.maximum(norm(v), 1e-12)
        cosine = np.einsum("ij,ij->i", u, v) / (ru * rv)
        error = cosine - g.angle_targets
        coefficient = self.weights["angle"] * error
        ga = coefficient[:, None] * (v / (ru * rv)[:, None] - cosine[:, None] * u / (ru * ru)[:, None])
        gb = coefficient[:, None] * (u / (ru * rv)[:, None] - cosine[:, None] * v / (rv * rv)[:, None])
        gradient += scatter(a, ga, g.n) + scatter(b, gb, g.n) - scatter(c, ga + gb, g.n)
        terms["angle"] = .5 * self.weights["angle"] * float(np.dot(error, error))
        # Least-squares ring plane: the eigenvalue derivative is simply the
        # projected coordinate residual; no frozen external normal is imposed.
        local = mi(x[g.rings] - x[g.rings[:, :1]], g.box)
        centered = local - local.mean(axis=1, keepdims=True)
        covariance = np.einsum("nki,nkj->nij", centered, centered)
        _, vectors = np.linalg.eigh(covariance)
        normal = vectors[:, :, 0]
        heights = np.einsum("nki,ni->nk", centered, normal)
        terms["ring_plane"] = .5 * self.weights["plane"] * float(np.sum(heights * heights))
        gp = self.weights["plane"] * heights[:, :, None] * normal[:, None, :]
        gradient += scatter(g.rings.ravel(), gp.reshape(-1, 3), g.n)
        c, a, b, d = g.chirals.T
        va, vb, vd = mi(x[a] - x[c], g.box), mi(x[b] - x[c], g.box), mi(x[d] - x[c], g.box)
        value = np.einsum("ij,ij->i", va, np.cross(vb, vd)) / g.chiral_denom
        error = np.minimum(value * g.chiral_sign - g.chiral_floor, 0.)
        coeff = (self.weights["chiral"] * error * g.chiral_sign / g.chiral_denom)[:, None]
        ga, gb, gd = coeff * np.cross(vb, vd), coeff * np.cross(vd, va), coeff * np.cross(va, vb)
        gradient += scatter(a, ga, g.n) + scatter(b, gb, g.n) + scatter(d, gd, g.n) - scatter(c, ga + gb + gd, g.n)
        terms["chirality"] = .5 * self.weights["chiral"] * float(np.dot(error, error))
        offsets = mi(x[g.heavy] - g.cg[g.heavy_cg], g.box)
        cog = scatter(g.heavy_cg, offsets, len(g.cg)) / g.heavy_counts[:, None]
        terms["cg_anchor"] = .5 * self.weights["anchor"] * float(np.sum(cog * cog))
        gradient[g.heavy] += self.weights["anchor"] * cog[g.heavy_cg] / g.heavy_counts[g.heavy_cg, None]
        self.last_terms = terms
        self.evaluations += 1
        return float(sum(terms.values())), gradient.ravel()


def angle_degrees(xyz, triplets, box):
    a, c, b = triplets.T
    u, v = unit(mi(xyz[a] - xyz[c], box)), unit(mi(xyz[b] - xyz[c], box))
    return np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", u, v), -1, 1)))


def audit(graph, xyz):
    if xyz.shape != (graph.n, 3) or not np.isfinite(xyz).all():
        raise ValueError("Invalid coordinate shape or nonfinite coordinate")
    bond_distance = norm(mi(xyz[graph.bonds[:, 0]] - xyz[graph.bonds[:, 1]], graph.box))
    bond_error = np.abs(bond_distance - graph.bond_targets)
    angles = angle_degrees(xyz, graph.angles, graph.box)
    angle_errors = np.abs(angles - np.degrees(np.arccos(graph.angle_targets)))
    opened = angle_degrees(xyz, graph.edited_wedges, graph.box)
    local = mi(xyz[graph.rings] - xyz[graph.rings[:, :1]], graph.box)
    local -= local.mean(axis=1, keepdims=True)
    _, vectors = np.linalg.eigh(np.einsum("nki,nkj->nij", local, local))
    ring_heights = np.abs(np.einsum("nki,ni->nk", local, vectors[:, :, 0]))
    vectors = mi(xyz[graph.chirals[:, 1:]] - xyz[graph.chirals[:, :1]], graph.box)
    volume = np.einsum("ij,ij->i", vectors[:, 0], np.cross(vectors[:, 1], vectors[:, 2])) / graph.chiral_denom
    signed_volume = volume * graph.chiral_sign
    offsets = mi(xyz[graph.heavy] - graph.cg[graph.heavy_cg], graph.box)
    cog_offsets = scatter(graph.heavy_cg, offsets, len(graph.cg)) / graph.heavy_counts[:, None]
    pairs = graph.neighbor_pairs(xyz, .30)
    distances = norm(mi(xyz[pairs[:, 0]] - xyz[pairs[:, 1]], graph.box))
    floor = graph.steric_floor(pairs)
    ratios = distances / floor
    heavy = (graph.elements[pairs[:, 0]] != "H") & (graph.elements[pairs[:, 1]] != "H")
    selected = np.argsort(ratios)[:20]
    worst = [{"aa_indices": [int(pairs[k, 0]), int(pairs[k, 1])],
              "uids": [str(graph.uids[pairs[k, 0]]), str(graph.uids[pairs[k, 1]])],
              "distance_nm": float(distances[k]), "diagnostic_floor_nm": float(floor[k]),
              "same_source_monomer": bool(graph.monomer_ids[pairs[k, 0]] == graph.monomer_ids[pairs[k, 1]])} for k in selected]
    cn = norm(mi(xyz[graph.primary_bonds[:, 0]] - xyz[graph.primary_bonds[:, 1]], graph.box))
    oh = norm(mi(xyz[graph.secondary_bonds[:, 0]] - xyz[graph.secondary_bonds[:, 1]], graph.box))
    ring_pair_error = np.abs(norm(mi(xyz[graph.ring_pairs[:, 0]] - xyz[graph.ring_pairs[:, 1]], graph.box)) - graph.ring_targets)
    # Explicit operational gates for inspecting a seed, not MD validation.
    gates = {"max_bond_error_le_0.025_nm": bool(bond_error.max() <= .025),
             "p99_angle_error_le_25_degree": bool(np.quantile(angle_errors, .99) <= 25),
             "max_aromatic_out_of_plane_le_0.01_nm": bool(np.max(ring_heights, initial=0.) <= .01),
             "max_ring_pair_error_le_0.02_nm": bool(np.max(ring_pair_error, initial=0.) <= .02),
             "all_source_substituted_C_signs_preserved": bool(np.all(signed_volume > 0)),
             "edited_angles_meet_declared_minimum": bool(np.all(opened >= graph.config.get('edited_angle_min_degrees', 85))),
             "zero_severe_overlap_pairs_below_0.7_floor": bool(np.all(ratios >= .7))}
    periodicity = graph.periodic_embedding_audit(xyz)
    gates["periodic_cycle_images_match_CG_attachment_reference"] = periodicity["AA_cycle_images_equal_CG_attachment_reference"]
    intersections = audit_ring_bond_intersections(graph, xyz)
    gates["zero_strict_aromatic_ring_bond_intersections"] = intersections["strict_intersection_events"] == 0
    gates["zero_near_perimeter_ring_bond_intersections"] = intersections["near_perimeter_intersection_events"] == 0
    sulfur_mask = graph.elements[graph.angles[:, 1]] == "S"
    return {"coordinate_units": "nm", "finite_coordinates": True,
            "atom_count": graph.n, "bond_count": len(graph.bonds),
            "component_sizes": np.bincount(graph.component_ids).tolist(),
            "bond_length_nm": summary(bond_distance), "absolute_bond_target_error_nm": summary(bond_error),
            "bond_error_over_0.025_nm": int(np.sum(bond_error > .025)),
            "primary_product_bonds_nm": summary(cn), "secondary_product_bonds_nm": summary(oh),
            "angle_absolute_target_error_degree": summary(angle_errors),
            "product_center_angle_absolute_error_degree": summary(angle_errors[graph.product_angles]),
            "source_S_center_angle_absolute_error_degree": summary(angle_errors[sulfur_mask]),
            "edited_angle_degree": summary(opened),
            "edited_angles_below_minimum": int(np.sum(opened < graph.config.get('edited_angle_min_degrees', 85))),
            "aromatic_abs_height_from_best_plane_nm": summary(ring_heights.ravel()),
            "aromatic_pair_absolute_error_nm": summary(ring_pair_error),
            "source_substituted_C_chirality": {"count": len(signed_volume),
                "inverted_or_degenerate": int(np.sum(signed_volume <= 0)),
                "signed_normalized_volume": summary(signed_volume),
                "source_neighbor_order": "Ordered source atom IDs from the template stereo declarations; source sign retained"},
            "heavy_COG_to_CG_displacement_nm": summary(norm(cog_offsets)),
            "periodic_embedding": periodicity,
            "aromatic_ring_bond_intersections": intersections,
            "nonbonded_close_pairs": {"candidate_radius_nm": .30, "candidate_pairs": len(pairs),
                "excluded_pairs": "final-graph 1-2 and 1-3 only",
                "diagnostic_floors_nm": {"heavy-heavy": .20, "heavy-H": .15, "H-H": .10},
                "floor_is_a_declared_severe_overlap_heuristic_not_LJ_sigma": True,
                "pairs_below_floor": int(np.sum(ratios < 1)), "pairs_below_0.7_floor": int(np.sum(ratios < .7)),
                "minimum_distance_nm": float(distances.min()) if len(distances) else None,
                "heavy_heavy_minimum_nm": float(distances[heavy].min()) if np.any(heavy) else None,
                "worst_pairs_by_floor_ratio": worst},
            "restricted_geometry_gates": gates, "restricted_geometry_gates_pass": all(gates.values()),
            "md_ready": False, "forcefield_ready": False}


def save_npz(path, graph, xyz):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp.npz")
    wrapped = np.mod(xyz, graph.box)
    bond_images = -np.rint((wrapped[graph.bonds[:, 1]] - wrapped[graph.bonds[:, 0]]) / graph.box).astype(np.int32)
    np.savez_compressed(tmp, xyz_nm=wrapped, box_nm=graph.box, aa_index=np.arange(graph.n, dtype=np.int32),
                        uid=graph.uids, element=graph.elements, source_monomer_id=graph.monomer_ids,
                        source_atom_id=graph.source_ids, aa_component_id=graph.component_ids,
                        final_attachment_cg_index=graph.final_cg, bonds=graph.bonds, bond_orders=graph.bond_orders,
                        bond_image_j_minus_i=bond_images,
                        schema=np.array(SCHEMA), md_ready=np.array(False), forcefield_ready=np.array(False),
                        velocities_present=np.array(False))
    tmp.replace(path)


def load_coordinates(path, graph):
    with np.load(path, allow_pickle=False) as data:
        for key, expected in (("uid", graph.uids), ("aa_index", np.arange(graph.n)),
                              ("element", graph.elements), ("bonds", graph.bonds),
                              ("bond_orders", graph.bond_orders),
                              ("source_atom_id", graph.source_ids),
                              ("source_monomer_id", graph.monomer_ids),
                              ("final_attachment_cg_index", graph.final_cg),
                              ("aa_component_id", graph.component_ids), ("box_nm", graph.box),
                              ("schema", np.array(SCHEMA)),
                              ("md_ready", np.array(False)),
                              ("forcefield_ready", np.array(False)),
                              ("velocities_present", np.array(False))):
            if key not in data or not np.array_equal(data[key], expected):
                raise ValueError("Resume coordinate identity/graph mismatch: " + key)
        xyz = data["xyz_nm"].copy()
    if xyz.shape != (graph.n, 3) or not np.isfinite(xyz).all():
        raise ValueError("Invalid resume coordinates")
    return xyz


def write_gro(path, graph, xyz):
    if graph.n > 99999 or graph.monomer_ids.max() + 1 > 99999:
        raise ValueError("GRO 5-digit indices would overflow; use the NPZ")
    xyz = np.mod(xyz, graph.box)
    with open(path, "w", encoding="ascii") as handle:
        handle.write("Multiscale constrained geometric reconstruction; nm; no velocities; NOT MD READY\n")
        handle.write(f"{graph.n:5d}\n")
        for i, (atom, point) in enumerate(zip(graph.atoms, xyz)):
            residue = str(atom["template"])[:5]
            name = atom["element"] + str(atom["source_atom_id"])
            handle.write(f"{atom['source_monomer_id'] + 1:5d}{residue:<5}{name:>5}{i + 1:5d}{point[0]:10.5f}{point[1]:10.5f}{point[2]:10.5f}\n")
        handle.write("".join(f"{v:12.8f}" for v in graph.box) + "\n")


SCHEDULE = [
    {"name": "bonded", "weights": {"bond": 10000., "new_bond_fraction": .1, "angle": 30., "ring": 5000., "plane": 10000., "chiral": 200., "anchor": 20., "repulsion": 15000.}, "steric_scale": 1.},
    {"name": "soft", "weights": {"bond": 30000., "new_bond_fraction": .3, "angle": 100., "ring": 10000., "plane": 20000., "chiral": 500., "anchor": 10., "repulsion": 15000.}, "steric_scale": 1.},
    {"name": "clash", "weights": {"bond": 50000., "new_bond_fraction": 1., "angle": 150., "ring": 20000., "plane": 30000., "chiral": 1000., "anchor": 5., "repulsion": 15000.}, "steric_scale": 1.},
    {"name": "polish", "weights": {"bond": 100000., "new_bond_fraction": 1., "angle": 300., "ring": 40000., "plane": 60000., "chiral": 2000., "anchor": 5., "repulsion": 15000.}, "steric_scale": 1.},
]


class TimeBudget(Exception):
    pass


def relax(graph, xyz, output, stage_iterations=(150, 150, 210, 210), time_limit=900, chunk_iterations=30, stage_names=None):
    output = Path(output)
    started = time.monotonic()
    records, current = [], xyz.copy()
    log_path = output / "progress.jsonl"
    stop_reason = "schedule_exhausted"
    requested_stages = set(stage_names or [stage["name"] for stage in SCHEDULE])
    for stage, limit in zip(SCHEDULE, stage_iterations):
        if stage["name"] not in requested_stages or limit == 0:
            continue
        done = 0
        while done < limit:
            if time.monotonic() - started >= time_limit:
                stop_reason = "wall_time_budget"; break
            count = min(chunk_iterations, limit - done)
            pairs = graph.neighbor_pairs(current, .30) if stage["weights"]["repulsion"] else None
            objective = Objective(graph, stage["weights"], pairs, stage["steric_scale"])
            accepted = current.copy()
            accepted_count = 0
            t0 = time.monotonic()
            def callback(flat):
                nonlocal accepted, accepted_count
                accepted = flat.reshape(graph.n, 3).copy()
                accepted_count += 1
                if time.monotonic() - started >= time_limit:
                    raise TimeBudget()
            try:
                result = minimize(objective, current.ravel(), jac=True, method="L-BFGS-B", callback=callback,
                                  options={"maxiter": count, "maxls": 30, "maxcor": 10, "ftol": 1e-12, "gtol": 1e-5})
                current = result.x.reshape(graph.n, 3).copy()
                message = str(result.message)
                success = bool(result.success)
            except TimeBudget:
                current = accepted
                message, success = "Wall time budget reached after an accepted step", False
                stop_reason = "wall_time_budget"
            done += accepted_count
            energy, grad = objective(current.ravel())
            record = {"stage": stage["name"], "stage_iterations_completed": done,
                      "chunk_iterations": accepted_count, "evaluations": objective.evaluations,
                      "chunk_seconds": time.monotonic() - t0, "elapsed_seconds": time.monotonic() - started,
                      "penalty_not_physical_energy": energy, "terms": objective.last_terms,
                      "max_abs_gradient": float(np.max(np.abs(grad))), "optimizer_success": success,
                      "optimizer_message": message, "neighbor_pairs": len(objective.pairs),
                      "evaluation_level_neighbor_rebuilds": objective.neighbor_rebuilds}
            records.append(record)
            with open(log_path, "a", encoding="utf-8") as handle:
                handle.write(json.dumps(record) + "\n")
            save_npz(output / "checkpoint.npz", graph, current)
            write_json(output / "checkpoint.json", {"schema": SCHEMA, "record": record,
                        "next_action": "resume into a new output directory with --resume checkpoint.npz",
                        "md_ready": False, "forcefield_ready": False})
            print(json.dumps({k: record[k] for k in ("stage", "stage_iterations_completed", "elapsed_seconds", "penalty_not_physical_energy", "max_abs_gradient")}), flush=True)
            if accepted_count == 0 or success:
                break
            if stop_reason == "wall_time_budget":
                break
        save_npz(output / ("after_" + stage["name"] + ".npz"), graph, current)
        write_json(output / ("after_" + stage["name"] + "_ring_audit.json"), audit_ring_bond_intersections(graph, current))
        if stop_reason == "wall_time_budget":
            break
    return current, {"stop_reason": stop_reason, "elapsed_seconds": time.monotonic() - started,
                     "total_accepted_iterations": sum(r["chunk_iterations"] for r in records),
                     "stage_schedule": SCHEDULE, "requested_stage_iterations": list(stage_iterations),
                     "requested_stages": sorted(requested_stages), "chunks": records,
                     "algorithm": "bounded L-BFGS chunks; displacement-checked neighbor rebuild before every trial-point evaluation; analytic gradients",
                     "neighbor_skin_policy": {"list_radius_nm": .30, "max_support_nm": .20,
                         "rebuild_atom_displacement_nm": .045, "guard_applies_to_line_search_trial_points": True},
                     "objective_has_no_physical_energy_units": True}
