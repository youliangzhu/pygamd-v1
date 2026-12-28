"""Native array mapping kernel, independent of material and simulation engine.

Atom identities are mandatory for saved mappings. PBC operates locally within
each bead; it never attempts to unwrap a percolating network as one molecule.
"""
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from multiscale.core.records import file_hash, write_json


def uid_hash(atoms):
    uids = [a['uid'] for a in atoms]
    if len(set(uids)) != len(uids):
        raise ValueError('Duplicate atom UID')
    return hashlib.sha256('\n'.join(uids).encode()).hexdigest()


def mapping_from_graph(graph):
    return {'schema': 'multiscale.mapping.v1', 'groups': graph['bead_membership'],
            'types': graph['cg_types'], 'bonds': graph.get('cg_bonds', []),
            'reference_xyz_nm': graph['cg_reference_positions_nm'],
            'reference_images': graph['cg_reference_images'],
            'method': 'cog', 'selection': 'heavy', 'periodic': 'local_minimum_image',
            'partition': 'complete', 'atom_uids_sha256': uid_hash(graph['atoms']),
            'policy': 'unweighted heavy-atom COG, local orthorhombic minimum image'}


def center_groups(xyz, groups, *, box=None, weights=None, periodic=False):
    """One weighted/unweighted center implementation for all coordinate readers."""
    xyz = np.asarray(xyz, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not np.isfinite(xyz).all():
        raise ValueError('Invalid mapping coordinates')
    if periodic:
        box = np.asarray(box, dtype=float)
        if box.shape != (3,) or not np.isfinite(box).all() or np.any(box <= 0):
            raise ValueError('A positive orthorhombic box is required')
    if weights is not None:
        weights = np.asarray(weights, dtype=float)
        if weights.shape != (len(xyz),) or not np.isfinite(weights).all() or np.any(weights < 0):
            raise ValueError('Invalid mapping weights')
    centers = []
    for group in groups:
        if not group or any(type(i) is not int or not 0 <= i < len(xyz) for i in group) or len(set(group)) != len(group):
            raise ValueError('Invalid or duplicate mapping atom index')
        p = xyz[group]
        delta = p - p[0]
        if periodic:
            delta -= box * np.rint(delta / box)
            if np.any(np.isclose(np.abs(delta), box / 2, atol=1e-10, rtol=0)) or np.any(np.ptp(delta, axis=0) >= box / 2):
                raise ValueError('Ambiguous periodic bead geometry')
        w = None if weights is None else weights[group]
        if w is not None and w.sum() <= 0:
            raise ValueError('Non-positive bead weight')
        centers.append(p[0] + np.average(delta, axis=0, weights=w))
    return np.asarray(centers, dtype=float).reshape(-1, 3)


def map_frame(model, positions, mapping):
    atoms = model['atoms']
    if mapping.get('atom_uids_sha256') != uid_hash(atoms):
        raise ValueError('Mapping atom identity/order differs from model')
    xyz = np.asarray(positions, dtype=float)
    if xyz.shape != (len(atoms), 3):
        raise ValueError('Model and coordinate counts differ')
    method = mapping.get('method', 'cog')
    selection = mapping.get('selection', 'heavy')
    periodic = mapping.get('periodic', 'local_minimum_image')
    if method not in {'cog', 'com'} or selection not in {'heavy', 'all'} or periodic not in {'none', 'local_minimum_image'}:
        raise ValueError('Unknown mapping method, selection, or periodic convention')
    selected = {i for i, a in enumerate(atoms) if selection == 'all' or a['element'] not in {'H', 'D', 'T'}}
    groups = mapping['groups']
    flat = [i for group in groups for i in group]
    if len(flat) != len(set(flat)) or not set(flat) <= selected:
        raise ValueError('Mapping groups overlap or include unselected atoms')
    if mapping.get('partition', 'complete') == 'complete' and set(flat) != selected:
        raise ValueError('Mapping is not a complete atom partition')
    box = np.asarray(model['box_nm'], dtype=float)
    weights = None if method == 'cog' else [a['mass'] for a in atoms]
    centers = center_groups(xyz, groups, box=box, weights=weights, periodic=periodic != 'none')
    if len(mapping['types']) != len(centers):
        raise ValueError('Mapping bead count/type mismatch')
    images = np.zeros_like(centers, dtype=np.int64)
    if periodic != 'none':
        if 'reference_xyz_nm' in mapping:
            ref = np.asarray(mapping['reference_xyz_nm'], dtype=float)
            ref_images = np.asarray(mapping.get('reference_images', np.zeros_like(ref)), dtype=np.int64)
            if ref.shape != centers.shape or ref_images.shape != centers.shape or not np.isfinite(ref).all():
                raise ValueError('Invalid reference CG positions/images')
            delta = centers - ref
            delta -= box * np.rint(delta / box)
            if np.any(np.isclose(np.abs(delta), box / 2, atol=1e-10, rtol=0)):
                raise ValueError('Ambiguous reference image alignment')
            centers = ref + delta
            images = ref_images.copy()
        shift = np.floor((centers + box / 2) / box).astype(np.int64)
        centers -= shift * box
        images += shift
    return {'schema': 'multiscale.mapped_frame.v1', 'positions_nm': centers.tolist(),
            'images': images.tolist(), 'box_nm': box.tolist(), 'types': mapping['types'],
            'bonds': mapping.get('bonds', []), 'method': method, 'selection': selection,
            'mapped_atoms': len(flat), 'ignored_atoms': len(atoms) - len(flat),
            'policy': mapping.get('policy', method), 'backend': 'multiscale.aa2cg',
            'structure_only': True}


def project_coordinates(model, positions, mapping):
    return np.asarray(map_frame(model, positions, mapping)['positions_nm'])


def write_xml(frame, output):
    root = ET.Element('galamost_xml', version='1.3')
    c = ET.SubElement(root, 'configuration', time_step='0', dimensions='3', natoms=str(len(frame['types'])))
    ET.SubElement(c, 'box', **dict(zip(('lx', 'ly', 'lz'), map(str, frame['box_nm']))))
    for tag, values in [('position', frame['positions_nm']), ('image', frame['images']), ('type', frame['types'])]:
        node = ET.SubElement(c, tag, num=str(len(values)))
        node.text = '\n' + '\n'.join(' '.join(map(str, v)) if isinstance(v, list) else v for v in values) + '\n'
    rows = []
    for bond in frame['bonds']:
        if len(bond) == 3:
            rows.append(bond)
        else:
            i, j = bond
            rows.append([frame['types'][i] + '-' + frame['types'][j], i, j])
    node = ET.SubElement(c, 'bond', num=str(len(rows)))
    node.text = '\n' + '\n'.join(' '.join(map(str, row)) for row in rows) + '\n'
    ET.ElementTree(root).write(output, encoding='utf-8', xml_declaration=True)


def run_native_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding='utf-8'))
    validate_native_config(path,require_files=True)
    if config.get('schema') != 'multiscale.aa2cg.v1':
        raise ValueError('Unsupported AA2CG configuration')
    def resolve(value):
        return (path.parent / value).resolve()
    inp = config['input']
    from multiscale.core.native_model import read_json
    model = read_json(resolve(inp['model']))
    mapping = json.loads(resolve(inp['mapping']).read_text(encoding='utf-8')) if 'mapping' in inp else mapping_from_graph(model)
    mapping.update(config.get('mapping_options', {}))
    xyz = model.get('positions_nm')
    if 'coordinates' in inp:
        source = resolve(inp['coordinates'])
        if source.suffix.lower() == '.npz':
            with np.load(source, allow_pickle=False) as data:
                key = 'uid' if 'uid' in data else 'atom_uids'
                if data[key].tolist() != [a['uid'] for a in model['atoms']]:
                    raise ValueError('Native coordinate UIDs differ from model')
                # Native PyGAMD checkpoints round the fixed box to engine
                # precision. Use the same bound as full-run checkpoint review.
                if not np.allclose(data['box_nm'], model['box_nm'], atol=1e-6, rtol=1e-7):
                    raise ValueError('Native coordinate box differs from model')
                xyz = data['xyz_nm'].copy()
        else:
            raise ValueError('Native coordinate input currently requires identity-bearing NPZ')
    frame = map_frame(model, xyz, mapping)
    out = resolve(config['output']['directory'])
    if out.exists() and any(out.iterdir()):
        raise ValueError('AA2CG output must be new or empty')
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / 'mapped_frame.json', frame)
    write_xml(frame, out / 'mapped_CG.xml')
    np.savez_compressed(out / 'mapped_CG.npz', xyz_nm=frame['positions_nm'], images=frame['images'], box_nm=frame['box_nm'], types=frame['types'])
    report = {'ok': True, 'backend': 'internal', 'entrypoint': 'multiscale.aa2cg',
              'atoms': len(model['atoms']), 'beads': len(frame['types']), 'method': frame['method'],
              'selection': frame['selection'], 'config_sha256': file_hash(path), 'output': str(out)}
    write_json(out / 'aa2cg_report.json', report)
    return report


def validate_native_config(path, *, require_files=True):
    path=Path(path).resolve(); config=json.loads(path.read_text(encoding='utf-8'))
    if config.get('schema')!='multiscale.aa2cg.v1' or set(config)-{'schema','name','input','mapping_options','output'}:
        raise ValueError('Invalid native AA2CG configuration')
    inp=config['input']
    if set(inp)-{'model','mapping','coordinates'} or not inp.get('model'):
        raise ValueError('Invalid native AA2CG input')
    opts=config.get('mapping_options',{})
    if set(opts)-{'method','selection','periodic','partition'}:
        raise ValueError('Unknown mapping option')
    if opts.get('method','cog') not in {'cog','com'} or opts.get('selection','heavy') not in {'heavy','all'} or opts.get('periodic','local_minimum_image') not in {'none','local_minimum_image'} or opts.get('partition','complete') not in {'complete','partial'}:
        raise ValueError('Invalid mapping policy')
    if set(config['output'])!={'directory'} or not config['output']['directory']:
        raise ValueError('Output directory required')
    checks={key:(path.parent/value).is_file() if require_files else True for key,value in inp.items()}
    if not all(checks.values()): raise ValueError('Missing native input: '+str(checks))
    return {'ok':True,'config':str(path),'checks':checks,'backend':'internal','input_format':'native','gromacs_required':False}
