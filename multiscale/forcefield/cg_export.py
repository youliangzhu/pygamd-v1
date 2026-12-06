"""Convert explicit case top/itp inputs with poetry.gro2xml; no MD or fitting.

Supported top/itp sections and aicg_type labels are validated explicitly.
Reaction parameters absent from the initial graph come from declared includes.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import hashlib
import importlib
import math
import re
import tempfile
import xml.etree.ElementTree as ET

from multiscale.core.gromacs_text import topology_lines

WIDTHS = {'pair_params': 5, 'bond_params': 4, 'angle_params': 4, 'dihedral_params': 4}
ARITY = {'bond': 2, 'angle': 3, 'dihedral': 4}


def _hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _normalized(blocks):
    result = {block: {} for block in WIDTHS}
    for block, rows in blocks.items():
        _require(block in WIDTHS, 'Unsupported CG parameter block: ' + block)
        for row in rows:
            _require(len(row) == WIDTHS[block], 'Wrong CG parameter width: ' + block)
            n = 2 if block == 'pair_params' else 1
            key = tuple(sorted(row[:n])) if n == 2 else row[0]
            numbers = tuple(float(v) for v in row[n:])
            _require(all(math.isfinite(v) for v in numbers), 'Nonfinite CG parameters')
            _require(n == 2 or numbers[-1].is_integer(), 'Invalid source function number')
            _require(key not in result[block] or result[block][key] == numbers,
                     'Conflicting CG parameter label: ' + str(key))
            result[block][key] = numbers
    return result


def _alias(comment, where):
    match = re.search(r'\baicg_type=([^\s;]+)', comment)
    _require(match is not None, 'Required aicg_type comment is missing: ' + where)
    return match[1]


def load_topology(top):
    top = Path(top).resolve()
    directory, case = top.parent, top.stem
    sources, defaults, atomtypes, molecules, composition = [], [], {}, {}, []
    parameters = {block: [] for block in WIDTHS}
    reactions = {tag: [] for tag in ARITY}
    section, molecule = None, None
    supported = {'defaults', 'atomtypes', 'nonbond_params', 'moleculetype', 'atoms',
                 'bonds', 'angles', 'bondtypes', 'angletypes', 'system', 'molecules'}
    for content, comment, where in topology_lines(top, sources, root=directory):
        if content.startswith('['):
            section = content.strip('[] ').lower()
            _require(section in supported, 'Unsupported CG section: ' + section)
            continue
        row = content.split()
        if section == 'defaults':
            defaults.append(row)
        elif section == 'atomtypes':
            _require(len(row) == 6 and row[3] == 'A' and float(row[2]) == 0,
                     'Unsupported CG atomtype: ' + where)
            _require(row[0] not in atomtypes, 'Repeated atomtype: ' + where)
            atomtypes[row[0]] = tuple(map(float, (row[1], row[4], row[5])))
        elif section == 'nonbond_params':
            _require(len(row) == 5 and row[2] == '1', 'Unsupported pair: ' + where)
            parameters['pair_params'].append([row[0], row[1], row[4], row[3], 1.0])
        elif section == 'moleculetype':
            _require(len(row) == 2 and row[1] == '1' and row[0] not in molecules,
                     'Unsupported/repeated molecule: ' + where)
            molecule = {'atoms': [], **{tag: [] for tag in ARITY}}
            molecules[row[0]] = molecule
        elif section == 'atoms':
            _require(molecule is not None and len(row) == 8, 'Invalid atoms: ' + where)
            _require(int(row[0]) == len(molecule['atoms']) + 1 and float(row[6]) == 0,
                     'Atom order or CG conversion charge differs: ' + where)
            molecule['atoms'].append({'type': row[1], 'mass': float(row[7])})
        elif section in ('bonds', 'angles', 'bondtypes', 'angletypes'):
            reaction = section.endswith('types')
            tag = 'bond' if section.startswith('bond') else 'angle'
            n = ARITY[tag]
            _require(len(row) == n + 3, 'Invalid bonded input: ' + where)
            _require(row[n] in (('1',) if tag == 'bond' else ('1','2')),
                     'Unsupported case function: ' + where)
            label = _alias(comment, where)
            parameters[tag + '_params'].append([label, row[n+2], row[n+1], row[n]])
            if reaction:
                _require(all(t in atomtypes for t in row[:n]), 'Unknown reaction type')
                reactions[tag].append(label)
            else:
                _require(molecule is not None, 'Missing moleculetype: ' + where)
                ids = tuple(int(v) - 1 for v in row[:n])
                _require(all(0 <= v < len(molecule['atoms']) for v in ids), 'Bad indices: ' + where)
                molecule[tag].append((label, ids))
        elif section == 'molecules':
            _require(len(row) == 2 and row[0] in molecules and int(row[1]) > 0,
                     'Invalid composition: ' + where)
            composition.append((row[0], int(row[1])))
        elif section != 'system':
            raise ValueError('Data outside a supported CG section: ' + where)
    _require(defaults == [['1', '2', 'no', '1.0', '1.0']], 'Unexpected CG nonbonded defaults')
    _require(composition and set(molecules) == {name for name, _ in composition},
             'All CG molecule definitions must be used')
    used = {a['type'] for m in molecules.values() for a in m['atoms']}
    _require(used == atomtypes.keys(), 'CG atomtype definitions differ from molecules')
    expected = _normalized(parameters)
    _require(set(expected['pair_params']) == set(combinations_with_replacement(sorted(used), 2)),
             'Explicit nonbonded pair coverage is incomplete')
    _require(all(math.isfinite(x) and x > 0 for m in molecules.values() for a in m['atoms']
                 for x in [a['mass']]), 'Invalid CG masses')
    return {'case': case, 'top': top, 'source_files': sources, 'molecules': molecules,
            'composition': composition, 'parameters': expected, 'reaction_types': reactions}


def _model(path):
    c = ET.parse(path).getroot().find('configuration')
    _require(c is not None, 'Missing model configuration: ' + str(path))
    atoms = c.findtext('type', '').split()
    masses = list(map(float, c.findtext('mass', '').split()))
    _require(len(atoms) == int(c.get('natoms')) == len(masses), 'Missing model types/masses')
    topology = {}
    for tag, n in ARITY.items():
        rows = {}
        for line in c.findtext(tag, '').splitlines():
            if not line.strip():
                continue
            label, *tokens = line.split()
            ids = tuple(map(int, tokens))
            key = min(ids, ids[::-1])
            _require(len(ids) == n and all(0 <= v < len(atoms) for v in ids) and key not in rows,
                     'Invalid/repeated model topology: ' + tag)
            rows[key] = label
        topology[tag] = rows
    return c, atoms, masses, topology


def _coverage(data, model):
    c, types, masses, topology = _model(model)
    expected_types, expected_masses = [], []
    expected_topology = {tag: {} for tag in ARITY}
    for name, count in data['composition']:
        molecule = data['molecules'][name]
        for _ in range(count):
            offset = len(expected_types)
            expected_types.extend(a['type'] for a in molecule['atoms'])
            expected_masses.extend(a['mass'] for a in molecule['atoms'])
            for tag in ARITY:
                for label, ids in molecule[tag]:
                    shifted = tuple(i + offset for i in ids)
                    key = min(shifted, shifted[::-1])
                    _require(key not in expected_topology[tag], 'Repeated input topology')
                    expected_topology[tag][key] = label
    _require(types == expected_types and len(masses) == len(expected_masses)
             and all(math.isclose(a, b, rel_tol=0, abs_tol=1e-6) for a, b in zip(masses, expected_masses)),
             'CG top/itp types, composition or masses do not match the molg model')
    _require(topology == expected_topology, 'CG top/itp topology/labels differ from the molg model')
    return {'particles': len(types), 'composition': dict(data['composition']),
            'topology_counts': {tag: len(rows) for tag, rows in topology.items()},
            'topology_types_masses_match': True,
            'required_parameter_counts': {block: len(rows) for block, rows in data['parameters'].items()}}


def _read_file(path):
    root = ET.fromstring('<force_field>\n' + Path(path).read_text('utf-8') + '\n</force_field>')
    blocks = {}
    for node in root:
        _require(node.tag not in blocks, 'Repeated force-field block: ' + node.tag)
        blocks[node.tag] = [line.split() for line in (node.text or '').splitlines() if line.strip()]
    return _normalized(blocks)


def _same_numbers(a, b):
    return len(a) == len(b) and all(math.isclose(x, y, rel_tol=1e-10, abs_tol=1e-10) for x, y in zip(a, b))


def _compare(actual, expected):
    _require(actual.keys() == expected.keys(), 'CG parameter sections differ')
    for block in expected:
        _require(actual[block].keys() == expected[block].keys(), 'CG parameter labels differ: ' + block)
        for key, values in expected[block].items():
            _require(_same_numbers(actual[block][key], values), 'CG parameters differ: ' + str(key))


def validate_force_field(top, path, model=None):
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f'{path} is missing. Run 00_generate_models.py or --force-fields-only.')
    data = load_topology(top)
    case = data['case']
    _compare(_read_file(path), data['parameters'])
    result = {'case': case, 'ok': True, 'force_field': str(path.resolve()),
              'force_field_sha256': _hash(path),
              'inputs_sha256': {p.relative_to(data['top'].parent).as_posix(): _hash(p) for p in data['source_files']},
              'unique_parameter_counts': {block: len(rows) for block, rows in data['parameters'].items()},
              'parameter_origin': 'explicit case top/itp; see source declarations for retained and trial parameters; no fitting in conversion'}
    if model is not None:
        result['model_and_reaction_coverage'] = _coverage(data, model)
    return result


def generate_force_field(top, model, output):
    data = load_topology(top)
    case = data['case']
    coverage = _coverage(data, model)
    converter = importlib.import_module('poetry.gro2xml')
    c, types, masses, topology = _model(model)
    xyz = [tuple(map(float, line.split())) for line in c.findtext('position', '').splitlines() if line.strip()]
    box = [float(c.find('box').get(k)) for k in ('lx', 'ly', 'lz')]
    _require(len(xyz) == len(types) and all(math.isfinite(x) and x > 0 for x in box), 'Invalid GRO coordinates/box')
    result_params = {block: {} for block in WIDTHS}
    aliases = {tag: {} for tag in ARITY}
    with tempfile.TemporaryDirectory(prefix='cg_conversion_', dir=Path(output).parent) as temporary:
        gro = Path(temporary) / (case + '.gro')
        with gro.open('w', encoding='ascii', newline='\n') as stream:
            stream.write('Temporary coordinates for explicit CG topology conversion\n' + str(len(xyz)) + '\n')
            for i, position in enumerate(xyz, 1):
                stream.write(f'{1:5d}{case:>5s}{types[i-1]:>5s}{i % 100000:5d}' +
                             ''.join(f'{v + b/2:8.3f}' for v, b in zip(position, box)) + '\n')
            stream.write(' '.join(f'{b:.8f}' for b in box) + '\n')
        converted = converter.gro2xml(gro=str(gro), top=str(data['top']), output_dir=temporary,
                                     xml=True, force_field=True, exclude=False, molecule_xml=False)
        raw = _read_file(converted['force_field'])
        _, converted_types, converted_masses, converted_topology = _model(converted['xml'])
        _require(converted_types == types and all(_same_numbers((a,), (b,)) for a, b in zip(masses, converted_masses)),
                 'Native converter changed CG types/masses')
        result_params['pair_params'] = raw['pair_params']
        for tag in ARITY:
            _require(converted_topology[tag].keys() == topology[tag].keys(), 'Native converter changed ' + tag + ' graph')
            block = tag + '_params'
            for ids, label in topology[tag].items():
                converted_label = converted_topology[tag][ids]
                values = raw[block][converted_label]
                _require(label not in result_params[block] or _same_numbers(result_params[block][label], values),
                         'Inconsistent native conversion alias: ' + label)
                result_params[block][label] = values
                aliases[tag].setdefault(label, set()).add(converted_label)
            for label in data['reaction_types'][tag]:
                _require(label not in result_params[block], 'Reaction type already present in initial topology')
                result_params[block][label] = data['parameters'][block][label]
        _compare(result_params, data['parameters'])
    # Write only after source/model/native-conversion checks have passed.
    with Path(output).open('x', encoding='ascii', newline='\n') as stream:
        for block, rows in result_params.items():
            if not rows:
                continue
            stream.write('<' + block + '>\n')
            for label, values in sorted(rows.items()):
                labels = label if isinstance(label, tuple) else (label,)
                stream.write(' '.join(labels) + ' ' + ' '.join(format(x, '.12g') for x in values) + '\n')
            stream.write('</' + block + '>\n\n')
    report = validate_force_field(top, output, model)
    report.update(converter={'module': converter.__name__, 'path': converter.__file__, 'sha256': _hash(converter.__file__)},
                  native_conversion_validated=True, model_and_reaction_coverage=coverage,
                  converted_label_aliases={tag: {k: sorted(v) for k, v in rows.items()} for tag, rows in aliases.items()},
                  reaction_parameters_from_explicit_itp=data['reaction_types'],
                  coordinates='Transient GRO only; original molg XML, charges and reaction flags are retained',
                  dynamics='Unchanged PyGAMD applications determine force implementations; no GROMACS MD equivalence claim')
    return report
