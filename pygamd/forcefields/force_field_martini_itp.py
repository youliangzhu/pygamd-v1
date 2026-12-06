'''
PYGAMD - Python GPU-Accelerated Molecular Dynamics Software
VERSION 1
COPYRIGHT
	PYGAMD Copyright (c) (2025) You-Liang Zhu
LICENSE
	This program is a free software: you can redistribute it and/or
	modify it under the terms of the GNU General Public License.
	This program is distributed in the hope that it will be useful,
	but WITHOUT ANY WARRANTY; without even the implied warranty of
	MERCHANT ABILITY or FITNESS FOR A PARTICULAR PURPOSE.
	See the General Public License v3 for more details.
	You should have received a copy of the GNU General Public License
	along with this program. If not, see <http://www.gnu.org/licenses/>.
DISCLAIMER
	The authors of PYGAMD do not guarantee that this program and its
	derivatives are free from error. In no event shall the copyright
	holder or contributors be liable for any indirect, incidental,
	special, exemplary, or consequential loss or damage that results
	from its use. We also have no responsibility for providing the
	service of functional extension of this program to general users.
USER OBLIGATION
	If any results obtained with PyGAMD are published in the scientific
	literature, the users have an obligation to distribute this program
	and acknowledge our efforts by citing the paper "J. Xu, S. Guo, M. Zhen,
	Z. Yu, Y. Zhu, G. Milano, and Z. Lu, PyGAMD: Python graphics processing
	unit accelerated molecular dynamics software, MGE Adv. 2025, 3, e70019"
	in their article.
CORRESPONDENCE
	Dr. You-Liang Zhu
	Email: ylzhu@pygamd.com
'''

"""MARTINI ITP parameters plus selected molecule bond/angle definitions.

The snapshot supplies connectivity and charges. Molecule sections are used to
look up coefficients by bead types; ambiguous type combinations are rejected.
"""
from itertools import combinations_with_replacement
from pathlib import Path
import re
from types import MappingProxyType
from ._itp_preprocess import fail, preprocess
from . import force_field_opls_itp as _opls
from . import force_field_martini_gala as _gala
from .force_field_opls_gala import read_snapshot, force_set


class itp_force_field(_opls.itp_force_field):
    def __init__(self, filename, *, molecules, include_dirs=(), defines=None):
        paths = (filename,) if isinstance(filename, (str, Path)) else tuple(filename)
        if not paths:
            raise ValueError('At least one MARTINI ITP file is required')
        if isinstance(molecules, str):
            molecules = (molecules,)
        selected = set(molecules)
        if not selected:
            raise ValueError('Select the molecule definitions used by the snapshot')
        self.paths = tuple(Path(p).resolve() for p in paths)
        self.path, self.defaults = self.paths[0], None
        self.type_map, self.dihedral_functions = {}, {}
        tables = {name: {} for name in ('atomtypes','nonbond_params','pairtypes','bondtypes',
                                        'angletypes','dihedraltypes','constrainttypes')}
        sources, molecules_data = {}, {}
        section, molecule = None, None
        for source, line in preprocess(self.paths, include_dirs, defines):
            match = re.fullmatch(r'\[\s*(\w+)\s*\]', line)
            if match:
                section = match[1].lower()
                continue
            row = line.split()
            if section == 'defaults':
                if self.defaults is not None:
                    fail(source, 'Duplicate MARTINI [defaults]')
                self.defaults = self._defaults(row, source)
                if self.defaults.combination_rule != 1:
                    fail(source, 'This MARTINI reader expects combination rule 1 (C6/C12)')
            elif section == 'atomtypes':
                key, values = self._atom(row, source)
                if key in tables[section]:
                    fail(source, 'Duplicate atom type '+key)
                tables[section][key] = values
            elif section == 'nonbond_params':
                if len(row) != 5 or _opls._integer(row[2], source) != 1:
                    fail(source, 'Expected type_i type_j 1 C6 C12')
                key, values = tuple(sorted(row[:2])), _opls._numbers(row[3:], source)
                if min(values) < 0:
                    fail(source, 'Negative LJ coefficients')
                if key in tables[section] and tables[section][key] != values:
                    fail(source, 'Conflicting nonbonded pair '+str(key))
                tables[section][key] = values
                sources[(section,key)] = source
            elif section == 'moleculetype':
                if len(row) != 2:
                    fail(source, 'Expected molecule name and nrexcl')
                molecule = row[0]
                if molecule in selected:
                    if _opls._integer(row[1], source) != 1:
                        fail(source, 'Selected MARTINI molecules require nrexcl=1 (bond exclusions)')
                    if molecule in molecules_data:
                        fail(source, 'Duplicate selected molecule '+molecule)
                    molecules_data[molecule] = dict(atoms={}, bonds=[], angles=[])
            elif section in ('atoms','bonds','angles') and molecule in selected:
                data = molecules_data[molecule]
                if section == 'atoms':
                    if len(row) not in (7,8):
                        fail(source, 'Expected MARTINI atom index/type/residue/name/group/charge [mass]')
                    index = _opls._integer(row[0], source)
                    if index <= 0 or index in data['atoms']:
                        fail(source, 'Invalid/duplicate molecule atom index')
                    data['atoms'][index] = row[1]
                else:
                    count = 2 if section == 'bonds' else 3
                    function = 1 if section == 'bonds' else 2
                    if len(row) != count+3 or _opls._integer(row[count], source) != function:
                        fail(source, 'Only harmonic bonds (1) and cosine angles (2) are supported')
                    tags = tuple(_opls._integer(x,source) for x in row[:count])
                    value,k = _opls._numbers(row[count+1:],source)
                    if k < 0 or (section == 'bonds' and value <= 0) or (section == 'angles' and not 0 <= value <= 180):
                        fail(source, 'Invalid bonded coefficient')
                    data[section].append((source,tags,(value,k)))
            elif molecule is not None and molecule not in selected:
                continue  # Other lipids are deliberately outside this parameter selection.
            else:
                fail(source, 'Unsupported selected MARTINI section ['+str(section)+']')
        if self.defaults is None or not tables['atomtypes']:
            fail(self.path, 'Missing [defaults] or [atomtypes]')
        if selected != molecules_data.keys():
            fail(self.path, 'Missing selected molecules: '+', '.join(sorted(selected-molecules_data.keys())))
        for name,data in molecules_data.items():
            for atom in data['atoms'].values():
                if atom not in tables['atomtypes']:
                    fail(name, 'Unknown bead type '+atom)
            for section,count,function in [('bonds',2,1),('angles',3,2)]:
                for source,tags,values in data[section]:
                    if len(set(tags)) != count or any(t not in data['atoms'] for t in tags):
                        fail(source, 'Invalid molecule connectivity')
                    types = tuple(data['atoms'][i] for i in tags)
                    key = (_opls._canonical(types),function)
                    table = tables['bondtypes' if section=='bonds' else 'angletypes']
                    if key in table and table[key] != values:
                        fail(source, 'Conflicting bead-type coefficients; separate these topology types: '+str(types))
                    table[key] = values
        self.molecules = tuple(sorted(selected))
        self.sources = MappingProxyType(sources)
        for name,table in tables.items():
            setattr(self,name,MappingProxyType(table))

    def _match(self, kind, types, label):
        if kind == 'angle':
            key = (_opls._canonical(types),2)
            if key not in self.angletypes:
                fail(label, 'Missing MARTINI cosine angle '+str(types))
            theta,k = self.angletypes[key]
            return (k,theta)
        return super()._match(kind,types,label)

    def resolve(self, info):
        if getattr(info.data,'dihedral',[]) or getattr(info.data,'pair',[]):
            fail(self.path, 'This MARTINI model has no dihedral/1-4 interactions')
        for a,b in combinations_with_replacement(info.typemap,2):
            if tuple(sorted((a,b))) not in self.nonbond_params:
                fail(self.path, 'Missing explicit MARTINI nonbonded pair '+a+'/'+b)
        return super().resolve(info)

    def build(self, info, **kwargs):
        return _gala.gala_force_field.build(self, info, **kwargs)


def _field(filename, molecules=None):
    if isinstance(filename,itp_force_field):
        return filename
    if molecules is None:
        raise ValueError('Create itp_force_field(files, molecules=[...]) before using a MARTINI force factory')
    return itp_force_field(filename,molecules=molecules)


def LJ_coulomb_shift_force(info, filename, **kwargs):
    return _gala.LJ_coulomb_shift_force(info,_field(filename),**kwargs)


def bond_force_harmonic(info, filename):
    return _gala.bond_force_harmonic(info,_field(filename))


def angle_force_harmonic_cos(info, filename):
    return _gala.angle_force_harmonic_cos(info,_field(filename))
