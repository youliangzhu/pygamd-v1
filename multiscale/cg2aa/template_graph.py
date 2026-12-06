"""Declared multi-site templates and graph edits for CG backmapping.

Material names have no semantics here. All ports, edit rules, end groups,
placement fragments, and geometric priors are supplied by the configuration.
Source atom identifiers survive graph editing and are shared with AA2CG.
"""
from collections import Counter
from copy import deepcopy
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np

from multiscale.aa2cg.coordinates import mapping_from_graph, map_frame
from multiscale.core.records import file_hash, write_json
from .geometry import minimum_image_orthorhombic, place_mapped_template as _place
from .templates import load_mol2_graph_template as read_template
from .cg_xml import read_native_graph as read_xml
from .reactions import apply_port_edits

ORDER = {'1': 1., '2': 2., '3': 3., 'ar': 1.5}


def build_graph(config, base, cg_path):
    spec = config['assembly']; cg = read_xml(cg_path)
    templates = {k: read_template(k,v,base) for k,v in spec['templates'].items()}
    growth=spec.get('directed_growth')
    directions={}; predecessor={}; successor={}
    initial=cg
    if growth:
        from .chain_growth import trace, orient_fragment
        initial=read_xml(base/growth['initial_xml'])
        _,directions=trace(initial,cg,growth['site_species'],growth['type_changes'])
        for a,b in directions.values():
            successor[a]=b; predecessor[b]=a
    instances, bead_owner, cursor = [], [], 0
    for row in spec['placement']:
        name, count = row['template'], row['count']
        if type(count) is not int or count < 1:
            raise ValueError('Positive placement count required')
        template = templates[name]; size = len(template['groups'])
        for local in range(count):
            observed=initial['types'][cursor:cursor+size]
            expected=template['cg']['types']
            valid=observed==expected
            if growth and len(observed)==len(expected):
                valid=all(t==u or (growth['type_changes'].get(t)==u and initial['flags']['init'][cursor+b]==1)
                          for b,(t,u) in enumerate(zip(expected,observed)))
            if not valid:
                raise ValueError('CG block does not match template type order')
            inst = {'id': len(instances), 'template': name, 'template_instance': local, 'cg_start': cursor, 'cg_count': size}
            instances.append(inst); bead_owner.extend((inst['id'], b) for b in range(size)); cursor += size
    if cursor != len(cg['types']):
        raise ValueError('Placement does not consume exactly all CG beads')
    ports = {}; by_bead={}; by_instance=[[] for _ in instances]
    for inst in instances:
        for name, port in templates[inst['template']]['config'].get('ports', {}).items():
            bead = inst['cg_start'] + port['bead']
            if bead in by_bead and not growth:
                raise ValueError('Shared reaction bead needs a declared chain orientation')
            key=(bead,name)
            ports[key]={'instance': inst['id'], 'name': name, 'config': port, 'degree': 0, 'bead': bead}
            by_bead.setdefault(bead,[]).append(key); by_instance[inst['id']].append(ports[key])
    internal = [set() for _ in instances]; events = []
    for label,i,j in cg['bonds']:
        mi,li = bead_owner[i]; mj,lj = bead_owner[j]
        if mi == mj:
            internal[mi].add((label, *sorted((li,lj)))); continue
        matches = []
        orientations=[directions[min(i,j),max(i,j)]] if growth else [(i,j),(j,i)]
        for a,b in orientations:
            for ka in by_bead.get(a,[]):
                for kb in by_bead.get(b,[]):
                    pa,pb=ports[ka],ports[kb]
                    if growth and (pa['name'],pb['name'])!=(growth['outgoing'],growth['incoming']):
                        continue
                    actual=[[instances[p['instance']]['template'],p['name']] for p in (pa,pb)]
                    for rule in spec.get('reactions',[]):
                        if actual==rule['ports'] and label in rule['bond_types']:
                            matches.append((rule,ka,kb))
        if len(matches)!=1:
            raise ValueError(f'CG crosslink has {len(matches)} declared interpretations: {(label,i,j)}')
        rule,ka,kb=matches[0]
        for key in (ka,kb):
            p=ports[key]; p['degree']+=1
            if p['degree']>p['config']['capacity']:
                raise ValueError('Reaction port capacity exceeded')
        events.append({'rule':rule,'left':ka[0],'right':kb[0],'left_port':ka,'right_port':kb})
    for inst, observed in zip(instances, internal):
        expected = {(label,*sorted((i,j))) for label,i,j in templates[inst['template']]['cg']['bonds']}
        if observed != expected:
            raise ValueError('Template internal CG topology changed')
    angle_audit = audit_cg_angles(cg, templates, instances, events, spec.get('angle_contract'))
    for name, policy in spec.get('flags', {}).items():
        actual = cg['flags'].get(name)
        if policy == 'port_degree':
            expected = [sum(ports[k]['degree'] for k in by_bead.get(i,())) for i in range(cursor)]
        else:
            expected = [int(t in policy['types']) for t in cg['types']]
        if actual != expected:
            raise ValueError('CG flag disagrees with declared reaction graph: ' + name)
    # Optional linear-chain contract also supplies keys for full-molecule
    # reference parameter assignment; it is independent of the template name.
    chains, chain_of = [], {}
    if spec.get('linear_chains'):
        incoming, outgoing = {}, {}
        for event in events:
            a,b = (ports[event[k]]['instance'] for k in ('left_port','right_port'))
            if a in outgoing or b in incoming or a == b:
                raise ValueError('Linear chain port branching/cycle')
            outgoing[a] = b; incoming[b] = a
        for start in sorted(set(range(len(instances))) - set(incoming)):
            chain=[]; cur=start
            while cur is not None:
                if cur in chain_of:
                    raise ValueError('Repeated/cyclic linear chain member')
                chain_of[cur] = (len(chains),len(chain)); chain.append(cur); cur=outgoing.get(cur)
            chains.append(chain)
        if len(chain_of) != len(instances):
            raise ValueError('Cyclic topology violates declared linear-chain contract')
    atoms, xyz, source_xyz, bonds, index, mapping = [], [], [], {}, {}, [[] for _ in range(cursor)]
    monomers=[]
    def add_bond(i,j,order,origin):
        key=tuple(sorted((i,j)))
        if i == j or key in bonds or order not in ORDER:
            raise ValueError('Invalid/duplicate AA bond')
        bonds[key]={'i':key[0], 'j':key[1], 'order':order, 'origin':origin}
    for inst in instances:
        iid=inst['id']; template=templates[inst['template']]; tc=template['config']; placed=_place(template,cg,inst['cg_start'])
        local_ports=by_instance[iid]
        free=[p for p in local_ports if not p['degree']]
        incorporated=growth and any(p['degree'] for p in local_ports)
        if incorporated:
            site=local_ports[0]['bead']
            placed=orient_fragment(placed,template,cg,inst['cg_start'],site-inst['cg_start'],
                                   tc['growth_bond'],predecessor.get(site),successor.get(site))
        overrides={int(k):v for p in free for k,v in p['config'].get('unbound',{}).get('elements',{}).items()}
        removed=set(tc.get('remove_atoms', [])); start=len(atoms)
        aromatic={v for a,b,o in template['bonds'] if o=='ar' for v in (a,b)}
        def add(source_id, element, pos, name=None, bead=None, source_pos=None):
            ai=len(atoms); name=name or 'A'+str(source_id)
            uid=tc.get('uid', '{template}:{template_instance}:{source_id}').format(template=inst['template'],instance=iid,template_instance=inst['template_instance'],source_id=source_id,name=name)
            owner=inst['cg_start']+(template['owner'][source_id] if bead is None else bead)
            atom={'id':ai,'index':ai,'aa_index':ai,'uid':uid,'element':element,'formal_charge':0,
                  'source_atom_id':source_id,'source_monomer_id':iid,'template':inst['template'],
                  'template_instance':inst['template_instance'],'source_cg_index':owner,
                  'aromatic':source_id in aromatic,'local_name':name,'geometry_class':None}
            if chains:
                ci,cp=chain_of[iid]; atom.update(chain_index=ci,repeat_in_chain=cp,repeat_index=iid,reference_key=f'{cp}:{name}')
            atoms.append(atom); xyz.append(pos); source_xyz.append(template['atoms'][source_id]['xyz'] if source_pos is None else source_pos)
            if element not in {'H','D','T'}:
                mapping[owner].append(ai)
            return ai
        for aid,source in template['atoms'].items():
            if aid not in removed:
                index[iid,str(aid)]=add(aid,overrides.get(aid,source['element']),placed[aid])
        growth_edge=tuple(sorted(tc['growth_bond'])) if incorporated else None
        if incorporated and not any(tuple(sorted((i,j)))==growth_edge and order=='2' for i,j,order in template['bonds']):
            raise ValueError('Declared vinyl atoms must carry an explicit source double bond')
        for a,b,order in template['bonds']:
            origin='source_template'
            if tuple(sorted((a,b)))==growth_edge:
                order='1'
                origin='vinyl_double_to_single'
            if a not in removed and b not in removed:
                add_bond(index[iid,str(a)],index[iid,str(b)],order,origin)
        for port in free:
            if incorporated:
                # H/H termination of the open valence at the unoccupied chemical end.
                u=port['config']['roles']['carbon']
                ns=[b if a==u else a for a,b,_ in template['bonds'] if u in (a,b)]
                def cap_offset(coords):
                    normal=np.cross(coords[ns[0]]-coords[u],coords[ns[1]]-coords[u])
                    norm=np.linalg.norm(normal)
                    if norm<1e-10: raise ValueError('Degenerate terminal carbon frame')
                    return .109*normal/norm
                source={k:v['xyz'] for k,v in template['atoms'].items()}
                name='Hcap_'+port['name']
                sid=max(source)+1+tc['growth_bond'].index(u)
                cap=add(sid,'H',placed[u]+cap_offset(placed),name,port['config']['bead'],source[u]+cap_offset(source))
                add_bond(index[iid,str(u)],cap,'1','terminal_completion')
            end=port['config'].get('unbound',{})
            if not end.get('atoms'):
                continue
            frame=end['frame']; anchor=frame['anchor']; d0,d1=frame['direction']; p0,p1,p2=frame['plane']
            def basis(coords):
                u=coords[d1]-coords[d0]; u=u/np.linalg.norm(u)
                w=np.cross(coords[p1]-coords[p0],coords[p2]-coords[p0]); w=w/np.linalg.norm(w)
                v=np.cross(w,u); v=v/np.linalg.norm(v)
                return np.array([u,v,w])
            axes=basis(placed); src={a:v['xyz'] for a,v in template['atoms'].items()}; src_axes=basis(src)
            for extra in end['atoms']:
                offset=np.asarray(extra['offset_nm'])
                key=extra['name']; index[iid,key]=add(extra['source_id'],extra['element'],placed[anchor]+offset@axes,key,port['config']['bead'],src[anchor]+offset@src_axes)
            for a,b,order in end['bonds']:
                add_bond(index[iid,str(a)],index[iid,str(b)],order,'terminal_completion')
        monomers.append({**inst,'monomer_id':iid,'aa_start':start,'aa_count':len(atoms)-start})
    ledger, geometry_events = apply_port_edits(atoms, bonds, index, ports, events, add_bond)
    ordered=[bonds[k] for k in sorted(bonds)]; adjacency=[[] for _ in atoms]; valence=np.zeros(len(atoms))
    for b in ordered:
        i,j=b['i'],b['j']; adjacency[i].append(j); adjacency[j].append(i); valence[[i,j]]+=ORDER[b['order']]
    allowed=spec['valences']
    for i,atom in enumerate(atoms):
        if atom['element'] not in allowed or valence[i] not in allowed[atom['element']]:
            raise ValueError(f"Explicit valence violation: {atom['uid']} {valence[i]}")
        if atom['element'] in {'H','D','T'}:
            if len(adjacency[i]) != 1 or atoms[adjacency[i][0]]['element'] in {'H','D','T'}:
                raise ValueError('Hydrogen must have one heavy parent')
            atom['final_attachment_cg_index']=atoms[adjacency[i][0]]['source_cg_index']
        else:
            atom['final_attachment_cg_index']=atom['source_cg_index']
    seen=set(); comps=[]
    for root in range(len(atoms)):
        if root in seen: continue
        component=[]; queue=[root]; seen.add(root)
        for i in queue:
            component.append(i); atoms[i]['aa_component_id']=len(comps)
            for j in adjacency[i]:
                if j not in seen: seen.add(j); queue.append(j)
        comps.append(component)
    xyz=np.asarray(xyz); images=np.floor((xyz+cg['box']/2)/cg['box']).astype(np.int64); xyz-=images*cg['box']
    template_records={name:{'atoms':[{'source_atom_id':i,'element':a['element'],'source_template_xyz_angstrom':(a['xyz']*10).tolist()} for i,a in t['atoms'].items()],
                            'bonds':[{'source_atom_ids':[i,j],'order':order} for i,j,order in t['bonds']],
                            'chirals':t['config'].get('chirals',[])} for name,t in templates.items()}
    model={'schema':'multiscale.template_graph.v1','case':config.get('name','material'),'atoms':atoms,'bonds':ordered,
           'positions_nm':xyz.tolist(),'images':images.tolist(),'box_nm':cg['box'].tolist(),
           'source_positions_nm':np.asarray(source_xyz).tolist(),'bead_membership':mapping,'cg_types':cg['types'],
           'cg_reference_positions_nm':cg['xyz'].tolist(),'cg_reference_images':cg['images'].tolist(),
           'cg_bonds':[list(b) for b in cg['bonds']],'chains':chains,'monomers':monomers,'templates':template_records,
           'reaction_ledger':ledger,'geometry_events':geometry_events,'geometry_config':spec.get('geometry',{}),
           'provenance':{'cg_sha256':cg['sha256'],'cg_path':cg['path'],'templates':{n:t['provenance'] for n,t in templates.items()}},
           'source_transformations':deepcopy(spec.get('source_transformations',{})),
           'status':{'graph_ok':True,'counts':{'atoms':len(atoms),'bonds':len(ordered),'cg_beads':cursor,'components':len(comps),'reactions':len(ledger)},
                     'formula':dict(Counter(a['element'] for a in atoms)), 'cg_angle_audit':angle_audit,
                     'geometry_relaxed':False,'forcefield_ready':False,'md_ready':False}}
    if growth:
        model['provenance']['initial_cg_sha256']=initial['sha256']
        edits=Counter(b['origin'] for b in ordered)
        grown=sum(len(chain)>1 for chain in chains)
        consumed=sum(len(chain) for chain in chains if len(chain)>1)
        if edits['vinyl_double_to_single']!=consumed or edits['terminal_completion']!=2*grown:
            raise ValueError('Vinyl bond edits or hydrogen caps disagree with oriented chain lengths')
        model['source_transformations']['vinyl_addition']={
            'incorporated_units':consumed, 'free_monomers':len(monomers)-consumed,
            'consumed_double_bonds':edits['vinyl_double_to_single'],'new_interunit_bonds':len(ledger),
            'hydrogen_caps':edits['terminal_completion'],'grown_chains':grown}
        expected_c=sum(a['element']=='C' for a in atoms)
        # For acyclic vinyl hydrocarbons only. Generic valences were checked above.
        if set(spec['valences'])=={'C','H'}:
            capped_chains=sum(len(chain)>1 for chain in chains)
            if model['status']['formula'].get('H')!=2*expected_c+2*capped_chains:
                raise ValueError('Hydrogen balance of vinyl monomers and capped polymer chains failed')
    projected=map_frame(model,xyz,mapping_from_graph(model))
    delta=minimum_image_orthorhombic(np.asarray(projected['positions_nm'])-cg['xyz'],cg['box'])
    model['status']['initial_mapping_rms_nm']=float(np.sqrt(np.mean(np.sum(delta*delta,axis=1))))
    if len({a['uid'] for a in atoms}) != len(atoms):
        raise ValueError('Atom UIDs are not unique')
    return model


def audit_cg_angles(cg, templates, instances, events, contract):
    if not contract:
        return {'performed':False}
    def key(i,j,k): return (min(i,k),j,max(i,k))
    original=Counter()
    for inst in instances:
        off=inst['cg_start']
        for label,i,j,k in templates[inst['template']]['cg']['angles']:
            original[(label,*key(off+i,off+j,off+k))]+=1
    actual=Counter((label,*key(i,j,k)) for label,i,j,k in cg['angles'])
    added=actual-original; adjacency=[set() for _ in cg['types']]
    for _,i,j in cg['bonds']:
        adjacency[i].add(j); adjacency[j].add(i)
    expected=set()
    for e in events:
        i,j=e['left'],e['right']
        expected.update(key(k,i,j) for k in adjacency[i]-{j})
        expected.update(key(i,j,k) for k in adjacency[j]-{i})
    observed={tuple(row[1:]) for row in added}
    repeated=Counter(key(i,j,k) for _,i,j,k in cg['angles'])
    if original-actual or observed-expected or any(v>1 for v in repeated.values()):
        raise ValueError('CG angle topology differs from the declared contract')
    for label,i,j,k in added:
        if label not in contract['reaction_types'] or i not in adjacency[j] or k not in adjacency[j]:
            raise ValueError('Unsupported CG reaction angle')
    missing=expected-observed
    if missing and not contract.get('allow_missing_reaction_wedges',False):
        raise ValueError('Missing required CG reaction angle')
    return {'performed':True,'original_angles':sum(original.values()),'added_angles':sum(added.values()),
            'missing_final_reaction_wedges':len(missing),'missing_wedges_allowed':contract.get('allow_missing_reaction_wedges',False),
            'invented_angles':False}


