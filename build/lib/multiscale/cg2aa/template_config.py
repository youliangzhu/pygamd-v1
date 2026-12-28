"""Validation for the declared MOL2/port representation of cg2aa.v1."""
from pathlib import Path


def _keys(value, allowed, label):
    if not isinstance(value,dict) or set(value)-set(allowed):
        raise ValueError('Invalid or unknown fields in '+label)


def validate_document(doc, base, *, require_inputs=False):
    _keys(doc,('schema','name','input','output','assembly','parameters'),'configuration')
    if doc.get('schema')!='multiscale.cg2aa.v1': raise ValueError('Invalid CG2AA schema')
    _keys(doc['input'],('cg_xml',),'input')
    _keys(doc['output'],('directory','stage'),'output')
    if not doc['input'].get('cg_xml') or not doc['output'].get('directory'):
        raise ValueError('CG input and output paths are required')
    assembly=doc['assembly']
    _keys(assembly,('templates','placement','reactions','linear_chains','valences','flags','geometry','source_transformations','angle_contract','directed_growth'),'assembly')
    templates=assembly['templates']
    if not templates: raise ValueError('Templates are required')
    paths=[]
    for name,t in templates.items():
        _keys(t,('mol2','cg','mapping','chemistry','uid','remove_atoms','source_order_replacements','aromatic_rings','fit','ports','chirals','growth_bond'),name)
        for key in ('mol2','cg','mapping') + (('chemistry',) if 'chemistry' in t else ()):
            p=(Path(base)/t[key]).resolve(); paths.append((name+'.'+key,p))
        for p in t.get('ports',{}).values():
            _keys(p,('bead','capacity','roles','unbound'),'port')
            if type(p['capacity']) is not int or p['capacity']<1 or type(p['bead']) is not int or p['bead']<0:
                raise ValueError('Invalid port index/capacity')
    if 'directed_growth' in assembly:
        g=assembly['directed_growth']
        _keys(g,('initial_xml','incoming','outgoing','type_changes','site_species'),'directed_growth')
        if not assembly.get('linear_chains') or g['incoming']==g['outgoing']:
            raise ValueError('Directed growth requires distinct incoming/outgoing ports on linear chains')
        paths.append(('initial growth frame',(Path(base)/g['initial_xml']).resolve()))
        for t in templates.values():
            ports=t['ports']; ends=[ports[g[d]] for d in ('incoming','outgoing')]
            if (len(ports)!=2 or any(p['capacity']!=1 for p in ends) or ends[0]['bead']!=ends[1]['bead']
                or [p['roles']['carbon'] for p in ends]!=t['growth_bond'] or len(set(t['growth_bond']))!=2):
                raise ValueError('Each vinyl group needs two different carbon ends on one reactive bead')
    for placement in assembly['placement']:
        _keys(placement,('template','count'),'placement')
        if placement['template'] not in templates or type(placement['count']) is not int or placement['count']<1:
            raise ValueError('Invalid placement')
    if not assembly['placement'] or not assembly['valences']: raise ValueError('Placement and valences required')
    ids=set()
    for reaction in assembly.get('reactions',[]):
        _keys(reaction,('id','ports','bond_types','select','elements','require_bonds','remove_bonds','add_bonds','geometry_classes','geometry'),'reaction')
        if reaction['id'] in ids: raise ValueError('Duplicate reaction identifier')
        ids.add(reaction['id'])
        if len(reaction['ports'])!=2 or not reaction['bond_types']: raise ValueError('Reaction port pair and bond types required')
        for name,port in reaction['ports']:
            if name not in templates or port not in templates[name].get('ports',{}):
                raise ValueError('Unknown reaction port')
    if 'parameters' in doc:
        _keys(doc['parameters'],('method','path'),'parameters')
        if doc['parameters']['method'] not in {'reference_molecule','local_environment','opls_hydrocarbon'}:
            raise ValueError('Unknown parameter assignment method')
        paths.append(('parameters.path',(Path(base)/doc['parameters']['path']).resolve()))
    if require_inputs:
        paths.append(('input.cg_xml',(Path(base)/doc['input']['cg_xml']).resolve()))
    missing=[str(path) for _,path in paths if not path.is_file()]
    if missing: raise ValueError('Missing declared input: '+', '.join(missing))
    return paths
