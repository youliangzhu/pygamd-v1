"""Read explicit MOL2 atoms/bonds and the existing B1/B2 heavy-atom mapping."""
import re
from pathlib import Path

import numpy as np


def read_mol2(path):
    atoms, bonds, section = {}, [], None
    for line in Path(path).read_text(encoding='utf-8').splitlines():
        if line.startswith('@<TRIPOS>'):
            section = line[9:].strip()
        elif line.strip() and section == 'ATOM':
            row = line.split()
            aid = int(row[0])
            if aid in atoms:
                raise ValueError('Duplicate MOL2 atom ID')
            atoms[aid] = {'element': row[5].split('.')[0],
                          'xyz': np.array(list(map(float, row[2:5]))) * .1,
                          'partial_charge': float(row[8]) if len(row) > 8 else 0.}
        elif line.strip() and section == 'BOND':
            row = line.split()
            bonds.append((int(row[1]), int(row[2]), row[3]))
    if not atoms or set(atoms) != set(range(1, len(atoms) + 1)):
        raise ValueError('Template source atom IDs must be contiguous, one based')
    if not np.isfinite([a['xyz'] for a in atoms.values()]).all():
        raise ValueError('Nonfinite MOL2 coordinates')
    if any(a not in atoms or b not in atoms or a == b or order not in {'1','2','3','ar'}
           for a, b, order in bonds):
        raise ValueError('Invalid template bond')
    if len({tuple(sorted((a,b))) for a,b,_ in bonds}) != len(bonds):
        raise ValueError('Duplicate template bond')
    return atoms, bonds


def read_heavy_mapping(path, atoms):
    groups, current = {}, None
    for line in Path(path).read_text(encoding='utf-8').splitlines():
        line = line.strip()
        if re.fullmatch(r'B[1-9]\d*', line):
            current = int(line[1:]) - 1
            if current in groups:
                raise ValueError('Duplicate template mapping group')
            groups[current] = []
        elif '---' in line:
            row = line.split('---')
            aid = int(row[0].strip())
            if current is None or aid not in atoms or atoms[aid]['element'] != row[1].strip():
                raise ValueError('Template mapping atom/element mismatch')
            groups[current].append(aid)
    heavy = {i for i,a in atoms.items() if a['element'] not in {'H','D','T'}}
    flat = [a for g in groups.values() for a in g]
    if (not groups or set(groups) != set(range(len(groups))) or not all(groups.values())
            or len(flat) != len(set(flat)) or set(flat) != heavy):
        raise ValueError('Source mapping must partition every heavy atom')
    return [groups[i] for i in range(len(groups))]
