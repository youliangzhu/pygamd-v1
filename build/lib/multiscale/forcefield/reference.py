"""Assign explicit full-molecule reference parameters by stable logical keys.

The input reference defines the supported topology and length. This module
does not extrapolate a reference to a different chemical graph.
"""
from collections import Counter, defaultdict
import copy
import gzip
import json
from pathlib import Path

def _key(atom):
    return atom['reference_key']

def load_reference(path):
    path=Path(path)
    raw=gzip.decompress(path.read_bytes()) if path.suffix=='.gz' else path.read_bytes()
    data=json.loads(raw)
    if data.get('schema') not in {'multiscale.reference_molecule.v1', 'multiscale.pi_frozen_reference.v1'}:raise ValueError('Unexpected Reference schema')
    return data


def assign_reference(graph, reference):
    """Assign complete AA numbers to exactly the already verified chain recipe."""
    if not isinstance(reference,dict):reference=load_reference(reference)
    from multiscale.forcefield.numeric import UNITS
    length=reference['chain_repeat_count']
    if any(len(c)!=length for c in graph['chains']):
        raise ValueError(f'Frozen Reference covers exactly {length}-repeat linear chains; different length is not approved implicitly')
    atoms=copy.deepcopy(graph['atoms']); interactions={s:[] for s in reference['interactions']}
    exclusions=[];pairs=[]
    key_to_reference={a['key']:i for i,a in enumerate(reference['atoms'])}
    if len(key_to_reference)!=len(reference['atoms']):raise ValueError('Duplicate Reference logical key')
    for chain_index,chain in enumerate(graph['chains']):
        actual=[a for a in atoms if a['chain_index']==chain_index]
        actual_by_key={_key(a):a['index'] for a in actual}
        if set(actual_by_key)!=set(key_to_reference):raise ValueError('Reference mapping coverage mismatch')
        ids=[actual_by_key[a['key']] for a in reference['atoms']]
        for local,global_i in enumerate(ids):
            source=reference['atoms'][local];a=atoms[global_i]
            if a['element']!=source['element']:raise ValueError('Reference atom element mismatch')
            a.update({k:source[k] for k in ('mass','charge','sigma','epsilon','bonded_type')})
            a['parameter_source']={'reference_atom_1based':source['source_atom_1based'], 'reference_chain':0,
                                   'policy':'supplied reference reused with exact atom-key and bond-graph coverage'}
        for section,rows in reference['interactions'].items():
            for term in rows:
                value=dict(term);value['atoms']=[ids[i] for i in term['atoms']];interactions[section].append(value)
        exclusions.extend([[ids[i],ids[j]] for i,j in reference['exclusions']])
        for row in reference['pairs14']:
            value=dict(row);value['atoms']=[ids[i] for i in row['atoms']];pairs.append(value)
    actual_edges={tuple(sorted((b['i'],b['j']))) for b in graph['bonds']}
    assigned_edges={tuple(sorted(t['atoms'])) for t in interactions['bonds']}
    if actual_edges!=assigned_edges:raise ValueError('Assigned reference FF bond graph differs from constructed actual graph')
    return {'schema':'multiscale.numeric_ff.v1','units':dict(UNITS),'case':graph.get('case','material'),
            'atoms':atoms,'positions_nm':graph['positions_nm'],'box_nm':graph['box_nm'],
            'interactions':interactions,'parameter_records':copy.deepcopy(reference['parameter_records']),
            'settings':copy.deepcopy(reference['settings']),'exclusions':exclusions,'pairs14':pairs,
            'charge':{'policy':'explicit_old_reference_per_atom_no_adjustment','total_e':sum(a['charge'] for a in atoms),
                      'note':'Small printed decimal residual retained; no whole-system charge redistribution',
                      'component_charges_e':[sum(a['charge'] for a in reference['atoms'])]*len(graph['chains']),
                      'expected_total_e':0,'tolerance_e':len(graph['chains'])*1e-5,
                      'provenance':{'source_sha256':reference['source']['sha256'], 'method':'frozen supplied reference per-atom charges'}},
            'improper_policy':'retain exact ordered improper terms from supplied reference molecule',
            'omitted_propers':[],
            'coverage':{'required':{k:len(v) for k,v in interactions.items()},
                        'emitted_terms':{k:len(v) for k,v in interactions.items()},
                        'explicit_zero_terms':{k:sum(t['explicit_zero'] for t in v) for k,v in interactions.items()},
                        'omitted_propers':0,'missing':[],'ambiguous':[],'complete':True},
            'parameter_coverage_complete':True,'blockers':[],
            'forcefield_ready':False,'md_ready':False,
            'validation':{'graph_and_parameter_coverage_complete':True,'target_engine_energy_force_validated':False,
                          'engine_energy_force_validated':False,'physical_validation':'not_performed',
                          'geometry_relaxed':False,'old_special_pairs_intentionally_corrected':True},
            'reference_provenance':{'source':reference['source'],'audit':reference['audit']}}


