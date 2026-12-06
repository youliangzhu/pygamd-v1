"""Map atomic templates to CG coordinates and validate declared CG topology.

No reference CG coordinates are read. Types, masses, bonded labels and model
terms remain explicit top/itp inputs; this is not force-field prediction.
"""
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from multiscale.core.mol2 import read_mol2, read_heavy_mapping
from multiscale.core.records import file_hash
from multiscale.forcefield.cg_export import load_topology
from .coordinates import center_groups


def _keys(obj, allowed, required, label):
    if not isinstance(obj, dict) or set(obj) - set(allowed) or set(required) - set(obj):
        raise ValueError('Invalid template mapping fields: ' + label)


def _xml(frame):
    root = ET.Element('galamost_xml', version='1.3')
    c = ET.SubElement(root, 'configuration', time_step='0', dimensions='3',
                      natoms=str(len(frame['type'])))
    ET.SubElement(c, 'box', **dict(zip(('lx','ly','lz'), map(str, frame['box']))))
    for tag in ('position','image','mass','charge','type','bond','angle'):
        rows = frame[tag]
        if not rows:
            continue
        node = ET.SubElement(c, tag, num=str(len(rows)))
        node.text = '\n' + '\n'.join(' '.join(map(str, row)) if isinstance(row, (tuple,list))
                                     else str(row) for row in rows) + '\n'
    return ET.tostring(root, encoding='utf-8', xml_declaration=True)


def compile_template_config(path):
    """Validate every input and compute all outputs in memory, without writing."""
    path = Path(path).resolve()
    cfg = json.loads(path.read_text(encoding='utf-8'))
    _keys(cfg, ('schema','input','templates','mapping_options','output'),
          ('schema','input','templates','mapping_options','output'), 'root')
    if cfg['schema'] != 'multiscale.aa2cg.template.v1':
        raise ValueError('Unsupported template mapping schema')
    _keys(cfg['input'], ('topology',), ('topology',), 'input')
    _keys(cfg['output'], ('directory',), ('directory',), 'output')
    opt = cfg['mapping_options']
    _keys(opt, ('method','atomic_masses','box_padding_nm'),
          ('method','box_padding_nm'), 'mapping_options')
    if opt['method'] not in {'cog','com'}:
        raise ValueError('Explicit cog/com mapping method required')
    padding = float(opt['box_padding_nm'])
    if not math.isfinite(padding) or padding <= 0:
        raise ValueError('Positive template box padding required')
    masses = opt.get('atomic_masses', {})
    if not isinstance(masses, dict) or any(not math.isfinite(float(m)) or float(m) <= 0 for m in masses.values()):
        raise ValueError('Invalid explicit atomic mapping masses')
    top = load_topology(path.parent / cfg['input']['topology'])
    specs = cfg['templates']
    if not isinstance(specs, dict) or not specs:
        raise ValueError('At least one atomic template is required')
    directory = (path.parent / cfg['output']['directory']).resolve()
    outputs, reports = {}, {}
    sources = set(top['source_files']) | {path}
    for name, spec in specs.items():
        if not name or Path(name).name != name or any(c in name for c in '/\\:') or name in {'.','..'}:
            raise ValueError('Invalid template name')
        _keys(spec, ('mol2','mapping','molecule','bead_range','extra_bonds'),
              ('mol2','mapping','molecule','bead_range','extra_bonds'), name)
        mol2 = (path.parent / spec['mol2']).resolve()
        mapping = (path.parent / spec['mapping']).resolve()
        atoms, bonds = read_mol2(mol2)
        groups = read_heavy_mapping(mapping, atoms)
        sources.update((mol2, mapping))
        if spec['molecule'] not in top['molecules']:
            raise ValueError('Unknown declared CG molecule: ' + name)
        molecule = top['molecules'][spec['molecule']]
        bounds = spec['bead_range']
        if (not isinstance(bounds, list) or len(bounds) != 2 or any(type(v) is not int for v in bounds)
                or not 0 <= bounds[0] < bounds[1] <= len(molecule['atoms'])):
            raise ValueError('Invalid zero-based, end-exclusive CG bead range')
        start, end = bounds
        cg_atoms = molecule['atoms'][start:end]
        if len(cg_atoms) != len(groups):
            raise ValueError('AA mapping / declared CG bead count mismatch')
        terms = {}
        for tag in ('bond','angle'):
            terms[tag] = [[label, *(i-start for i in ids)] for label, ids in molecule[tag]
                          if all(start <= i < end for i in ids)]
        owner = {a: i for i,g in enumerate(groups) for a in g}
        mapped_edges = {tuple(sorted((owner[a],owner[b]))) for a,b,_ in bonds
                        if a in owner and b in owner and owner[a] != owner[b]}
        declared_edges = {tuple(sorted(row[1:])) for row in terms['bond']}
        if len(declared_edges) != len(terms['bond']):
            raise ValueError('Duplicate declared CG bond')
        extra = set()
        for row in spec['extra_bonds']:
            _keys(row, ('beads','source'), ('beads','source'), 'extra_bonds')
            ids = row['beads']
            if (not isinstance(ids, list) or len(ids) != 2 or any(type(v) is not int or not 1 <= v <= len(groups) for v in ids)
                    or ids[0] == ids[1] or not isinstance(row['source'], str) or not row['source'].strip()):
                raise ValueError('Extra CG bonds need valid one-based bead IDs and an explicit source')
            edge = tuple(sorted(i-1 for i in ids))
            if edge in extra:
                raise ValueError('Duplicate extra CG bond')
            extra.add(edge)
        if mapped_edges - declared_edges or declared_edges - mapped_edges != extra:
            raise ValueError('AA connectivity and declared CG bonds differ; supply/correct explicit modeling rules')
        weights = None
        if opt['method'] == 'com':
            required = {atoms[i]['element'] for g in groups for i in g}
            if required - masses.keys():
                raise ValueError('Missing atomic mapping masses: ' + str(sorted(required-masses.keys())))
            # Only mapped heavy atoms carry weights; hydrogens are not selected.
            weights = [float(masses.get(atoms[i]['element'], 0)) for i in atoms]
        xyz = center_groups([a['xyz'] for a in atoms.values()], [[i-1 for i in g] for g in groups], weights=weights)
        low, high = xyz.min(axis=0), xyz.max(axis=0)
        frame = {'box': (high-low+2*padding).tolist(), 'position': (xyz-(low+high)/2).tolist(),
                 'image': [[0,0,0] for _ in groups], 'type': [a['type'] for a in cg_atoms],
                 'mass': [a['mass'] for a in cg_atoms], 'charge': [0.0]*len(groups), **terms}
        outputs[name + '.xml'] = _xml(frame)
        reports[name] = {'aa_atoms':len(atoms), 'mapped_heavy_atoms':len(owner), 'cg_beads':len(groups),
                         'method':opt['method'], 'source_atom_ids':groups,
                         'mapped_bonds':len(mapped_edges), 'explicit_extra_bonds':spec['extra_bonds'],
                         'cg_bonds':len(terms['bond']), 'cg_angles':len(terms['angle']),
                         'untranslated_centers_nm':xyz.tolist()}
    import os
    report = {'schema':'multiscale.template_mapping.report.v1', 'ok':True,
              'entrypoint':'multiscale.aa2cg', 'coordinates_source':'MOL2 + declared heavy-atom mapping',
              'parameter_source':'explicit top/itp; no parameter fitting', 'templates':reports,
              'sources_sha256':{Path(os.path.relpath(p,path.parent)).as_posix():file_hash(p) for p in sorted(sources)}}
    outputs['mapping_report.json'] = (json.dumps(report,ensure_ascii=False,indent=2)+'\n').encode('utf-8')
    if any((directory/name).resolve() in sources for name in outputs):
        raise ValueError('Template outputs must not overwrite source inputs')
    return directory, outputs, report


def validate_generated_templates(path):
    directory, outputs, report = compile_template_config(path)
    for name, expected in outputs.items():
        target = directory / name
        if not target.is_file() or target.read_bytes() != expected:
            raise ValueError('Missing/stale generated template: ' + str(target) + '; regenerate in a fresh run directory')
    return report


def run_template_config(path):
    directory, outputs, report = compile_template_config(path)
    if directory.exists() and any(directory.iterdir()):
        raise FileExistsError('Template output must be new or empty: ' + str(directory))
    directory.mkdir(parents=True, exist_ok=True)
    for name, data in outputs.items():
        (directory/name).write_bytes(data)
    return report
