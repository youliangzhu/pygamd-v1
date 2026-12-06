#!/usr/bin/env python3
"""Periodic line-segment / aromatic-ring-disk intersection audit, with no MD.

The disk is the six triangles joining the ring's arithmetic center to its
ordered vertices. Strict interior piercings are separated from edge contacts.
This checks geometric segments, not just atom-atom distances or box winding.
"""
import time

import numpy as np
from scipy.spatial import cKDTree


def _mi(d, box):
    return d-box*np.rint(d/box)


def audit_ring_bond_intersections(graph, xyz):
    """Return complete JSON-compatible ring/bond piercing records and counts.

    All final bonds are considered, including H bonds. Bonds sharing a ring
    vertex are excluded. A strict piercing must be >0.002 nm from the ring's
    perimeter; nearer hits are reported separately. Segment endpoints are
    excluded only within a 1e-8 fractional parameter numerical tolerance.
    """
    started = time.monotonic()
    xyz=np.asarray(xyz, dtype=float); box=np.asarray(graph.box, dtype=float)
    if xyz.shape != (graph.n, 3) or not np.isfinite(xyz).all():
        raise ValueError("Invalid coordinate array")
    bonds=np.asarray(graph.bonds, dtype=np.int64)
    bond_lookup={tuple(sorted((int(a),int(b)))):k for k,(a,b) in enumerate(bonds)}
    ar_adj={}
    for (a,b),order in zip(bonds,graph.bond_orders):
        if order == "ar":
            ar_adj.setdefault(int(a),[]).append(int(b)); ar_adj.setdefault(int(b),[]).append(int(a))
    rings=[]; ring_for_bond={}; ring_bond_orientation={}
    for r,ring in enumerate(graph.rings):
        first=int(min(ring)); second=min(ar_adj[first]); ordered=[first,second]
        while len(ordered)<len(ring):
            nxt=[v for v in ar_adj[ordered[-1]] if v != ordered[-2]][0]
            if nxt == first:raise ValueError("Aromatic ring order closed prematurely")
            ordered.append(nxt)
        assert first in ar_adj[ordered[-1]] and set(ordered)==set(map(int,ring))
        rings.append(ordered)
        for a,b in zip(ordered,ordered[1:]+ordered[:1]):
            k=bond_lookup[tuple(sorted((a,b)))];ring_for_bond[k]=r
            ring_bond_orientation[k]=1 if tuple(bonds[k])==(a,b) else -1
    rings=np.asarray(rings,dtype=np.int64)
    local=_mi(xyz[rings]-xyz[rings[:,:1]],box)
    centers=np.mod(xyz[rings[:,0]]+local.mean(axis=1),box)
    local-=local.mean(axis=1,keepdims=True)
    radius=np.max(np.linalg.norm(local,axis=2),axis=1)
    bond_vector=_mi(xyz[bonds[:,1]]-xyz[bonds[:,0]],box)
    half_length=.5*np.linalg.norm(bond_vector,axis=1)
    midpoints=np.mod(xyz[bonds[:,0]]+.5*bond_vector,box)
    tree=cKDTree(midpoints,boxsize=box)
    broad=tree.query_ball_point(centers, radius+half_length.max()+1e-8)
    strict=[]; near=[]; candidate_count=0; coplanar_count=0; multiple_count=0
    for r,candidates in enumerate(broad):
        kk=np.asarray(candidates,dtype=np.int64)
        if not len(kk):continue
        delta=_mi(midpoints[kk]-centers[r],box)
        keep=np.linalg.norm(delta,axis=1) <= radius[r]+half_length[kk]+1e-8
        keep &= ~np.isin(bonds[kk,0],rings[r]) & ~np.isin(bonds[kk,1],rings[r])
        kk,delta=kk[keep],delta[keep]
        if not len(kk):continue
        candidate_count+=len(kk)
        start=delta-.5*bond_vector[kk]; direction=bond_vector[kk]
        e1=local[r];e2=np.roll(local[r],-1,axis=0)
        h=np.cross(direction[:,None,:],e2[None,:,:])
        det=np.einsum('ki,nki->nk',e1,h)
        valid=np.abs(det)>1e-12
        inv=np.divide(1.,det,out=np.zeros_like(det),where=valid)
        u=np.einsum('ni,nki->nk',start,h)*inv
        q=np.cross(start[:,None,:],e1[None,:,:])
        v=np.einsum('ni,nki->nk',direction,q)*inv
        t=np.einsum('ki,nki->nk',e2,q)*inv
        hit=valid & (u>=-1e-9) & (v>=-1e-9) & (u+v<=1+1e-9) & (t>1e-8) & (t<1-1e-8)
        _,_,vh=np.linalg.svd(local[r],full_matrices=False)
        normal=vh[-1]
        coplanar_count+=int(np.sum((np.abs(start@normal)<1e-6)&(np.abs((start+direction)@normal)<1e-6)))
        perimeter_delta=np.roll(local[r],-1,axis=0)-local[r]
        perimeter_sq=np.sum(perimeter_delta**2,axis=1)
        for row in np.flatnonzero(hit.any(axis=1)):
            k=int(kk[row]); triangles=np.flatnonzero(hit[row]); unique=[]
            for triangle in triangles:
                fraction=float(t[row,triangle]);point=start[row]+fraction*direction[row]
                if any(np.linalg.norm(point-z[1])<1e-6 for z in unique):continue
                unique.append((int(triangle),point,fraction))
            if len(unique)>1:multiple_count+=1
            for triangle,point,fraction in unique:
                a,b=map(int,bonds[k])
                proj=np.clip(np.sum((point-local[r])*perimeter_delta,axis=1)/perimeter_sq,0,1)
                margin=float(np.min(np.linalg.norm(point-(local[r]+proj[:,None]*perimeter_delta),axis=1)))
                orient=1 if np.dot(direction[row],np.cross(e1[triangle],e2[triangle]))>0 else -1
                other=ring_for_bond.get(k)
                contains_h=bool(graph.elements[a]=='H' or graph.elements[b]=='H')
                record={"ring_index":r,"ring_uids":[str(graph.uids[z]) for z in rings[r]],
                    "ring_source_monomer_id":int(graph.monomer_ids[rings[r,0]]),
                    "bond_index":k,"bond_aa_indices":[a,b],"bond_uids":[str(graph.uids[a]),str(graph.uids[b])],
                    "bond_elements":[str(graph.elements[a]),str(graph.elements[b])],
                    "bond_length_nm":float(2*half_length[k]),"contains_H":contains_h,
                    "same_source_monomer_as_ring":bool(graph.monomer_ids[a]==graph.monomer_ids[b]==graph.monomer_ids[rings[r,0]]),
                    "segment_fraction":fraction,"triangle_index":triangle,
                    "minimum_distance_to_ring_perimeter_nm":margin,
                    "minimum_distance_to_segment_endpoint_nm":float(min(fraction,1-fraction)*2*half_length[k]),
                    "crossing_orientation_for_stored_bond":orient,
                    "crossing_aromatic_ring_index":other,
                    "crossing_orientation_for_ordered_aromatic_ring":orient*ring_bond_orientation[k] if other is not None else None,
                    "intersection_position_nm":np.mod(centers[r]+point,box).tolist()}
                (strict if margin>.002 else near).append(record)
    ring_pair_counts={}
    for record in strict:
        other=record['crossing_aromatic_ring_index']
        if other is None:continue
        key=(record['ring_index'],other)
        v=ring_pair_counts.setdefault(key,dict(count=0,signed=0,minimum_margin_nm=1e9))
        v['count']+=1;v['signed']+=record['crossing_orientation_for_ordered_aromatic_ring']
        v['minimum_margin_nm']=min(v['minimum_margin_nm'],record['minimum_distance_to_ring_perimeter_nm'])
    links=[]
    for a,b in sorted({tuple(sorted(k)) for k in ring_pair_counts}):
        ab=ring_pair_counts.get((a,b),dict(count=0,signed=0));ba=ring_pair_counts.get((b,a),dict(count=0,signed=0))
        boundary_ambiguous=any(z['ring_index'] in (a,b) and z['crossing_aromatic_ring_index'] in (a,b) for z in near)
        links.append(dict(ring_indices=[a,b],ring_source_monomer_ids=[int(graph.monomer_ids[rings[a,0]]),int(graph.monomer_ids[rings[b,0]])],
            ring_uids=[[str(graph.uids[z]) for z in rings[a]],[str(graph.uids[z]) for z in rings[b]]],
            directed_a_disk_b_curve=ab,directed_b_disk_a_curve=ba,boundary_ambiguous=boundary_ambiguous,
            consistent_nonzero_signed_intersection=bool(ab['signed']==ba['signed'] and ab['signed']!=0 and not boundary_ambiguous)))
    return {"schema":"ep.ring_bond_intersections.v1","coordinate_units":"nm",
        "method":"Periodic midpoint/ring-center KDTree broad phase; exact Moller-Trumbore segment intersections with six center-fan triangles",
        "rings":len(rings),"bonds":len(bonds),"narrow_phase_ring_bond_candidates":candidate_count,
        "strict_interior_margin_nm":.002,"shared_ring_vertex_bonds_excluded":True,
        "strict_intersection_events":len(strict),"strict_unique_ring_bond_pairs":len({(r['ring_index'],r['bond_index']) for r in strict}),
        "strict_heavy_bond_events":sum(not z['contains_H'] for z in strict),"strict_H_bond_events":sum(z['contains_H'] for z in strict),
        "strict_intermolecular_source_events":sum(not z['same_source_monomer_as_ring'] for z in strict),
        "near_perimeter_intersection_events":len(near),"coplanar_candidate_pairs_not_classified_as_piercing":coplanar_count,
        "candidate_pairs_with_multiple_distinct_triangle_hits":multiple_count,
        "aromatic_ring_pair_intersections":links,
        "consistent_nonzero_linked_aromatic_ring_pairs":sum(z['consistent_nonzero_signed_intersection'] for z in links),
        "strict_intersections":strict,"near_perimeter_intersections":near,
        "qualification":"A geometric audit, not a force field. Nonzero signed closed-ring disk intersections indicate linking for disjoint closed polygons. Degenerate/coplanar cases and knotting of the full network are not certified.",
        "elapsed_seconds":time.monotonic()-started}


