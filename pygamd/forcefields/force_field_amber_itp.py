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

AMBER parameter ITPs for GALAMOST-compatible native PyGAMD forces.

Coordinates, per-atom charges/masses and connectivity remain in XML/MST.
This adapter retains GALAMOST's first matching torsion definition and native
Amber cosine improper geometry, rather than the generic GROMACS Fourier path.
'''
from dataclasses import dataclass
from itertools import combinations_with_replacement
import math
from numbers import Integral
from pathlib import Path
import re
from types import MappingProxyType

from ._itp_preprocess import fail, preprocess
from .force_field_opls_itp import itp_force_field as opls_itp_force_field, _canonical, _integer, _numbers

__all__ = ['itp_force_field', 'read_snapshot', 'LJ_Ewald_force', 'bond_force_harmonic',
           'angle_force_harmonic', 'dihedral_force_amber_cosine']


@dataclass(frozen=True)
class amber_dihedral:
    parameters: tuple  # K1..K4, phase1..phase4 in degrees; no extra 1/2.
    term: str


@dataclass(frozen=True)
class resolved_amber_parameters:
    pair_params: object
    bond_params: object
    angle_params: object
    dihedral_params: object
    pair14_divisors: object


class itp_force_field:
    """Read ordered AMBER parameter ITPs, including an explicit [defaults].

    Supports combination rule 2, harmonic bonds/angles, function-9 proper
    torsions (n=1..4) and function-4 impropers (n=2). Zero-amplitude n=0 rows
    retain their matching pattern as zero torsions. Function-9 rows for the
    same ordered pattern are grouped; the last value of each n wins, as in
    the supplied GALAMOST reader. Torsion patterns are tried in file order,
    including reversal and X wildcards. No saved parameter tables are used.

    Explicit pairtypes/nonbond_params are rejected: this compatibility path
    uses mixed LJ parameters and positive [defaults] scaling with the native
    LJCoulombPair, including that force's existing cutoff/shift behavior.
    """

    def __init__(self, filename, *, include_dirs=(), defines=None):
        paths = (filename,) if isinstance(filename, (str, Path)) else tuple(filename)
        if not paths:
            raise ValueError('At least one AMBER ITP file is required')
        self.paths = tuple(Path(p).resolve() for p in paths)
        self.path = self.paths[0]
        self.defaults = None
        tables = {k: {} for k in ('atomtypes', 'bondtypes', 'angletypes', 'dihedraltypes')}
        section = None
        allowed = {*tables, 'defaults', 'constrainttypes', 'nonbond_params', 'pairtypes'}
        for source, line in preprocess(self.paths, include_dirs, defines):
            # The supplied AMBER forcefield.itp has an uncommented star banner.
            # Accept only this preamble before the first parameter section.
            if section is None and line.startswith('*'):
                continue
            match = re.fullmatch(r'\[\s*(\w+)\s*\]', line)
            if match:
                section = match[1].lower()
                if section not in allowed:
                    fail(source, 'Unsupported AMBER parameter section ['+section+']')
                continue
            row = line.split()
            if section == 'defaults':
                if self.defaults is not None:
                    fail(source, 'Duplicate [defaults]')
                self.defaults = opls_itp_force_field._defaults(row, source)
                d = self.defaults
                if d.combination_rule != 2 or not d.gen_pairs or min(d.fudge_lj, d.fudge_qq) <= 0:
                    fail(source, 'AMBER compatibility requires comb-rule=2, gen-pairs=yes and positive fudgeLJ/fudgeQQ')
            elif section == 'atomtypes':
                key, value = opls_itp_force_field._atom(row, source)
                if key in tables[section] and tables[section][key] != value:
                    fail(source, 'Conflicting atom type '+key)
                tables[section][key] = value
            elif section in ('bondtypes', 'angletypes', 'constrainttypes'):
                count = 3 if section == 'angletypes' else 2
                size = count+2 if section == 'constrainttypes' else count+3
                if len(row) != size:
                    fail(source, 'Wrong parameter count for '+section)
                function = _integer(row[count], source)
                values = _numbers(row[count+1:], source)
                if section == 'constrainttypes':
                    if function not in (1, 2) or values[0] <= 0:
                        fail(source, 'Invalid constraint database entry')
                    continue  # Parameter database only; the script adds no constraints.
                if function != 1 or values[1] < 0:
                    fail(source, 'Only harmonic function 1 with nonnegative k is supported')
                if (section == 'bondtypes' and values[0] <= 0 or
                        section == 'angletypes' and not 0 <= values[0] <= 180):
                    fail(source, 'Invalid equilibrium bond length/angle')
                # GALAMOST selects the first forward/reverse matching definition.
                tables[section].setdefault(_canonical(row[:count]), (values[1], values[0]))
            elif section == 'dihedraltypes':
                if len(row) != 8:
                    fail(source, 'AMBER torsion expects four types, function, phase, K and n')
                function, n = _integer(row[4], source), _integer(row[7], source)
                phase, amplitude = _numbers(row[5:7], source)
                key = (tuple(row[:4]), function)
                if function == 9:
                    if not 1 <= n <= 4 and not (n == 0 and amplitude == 0):
                        fail(source, 'AMBER proper requires n=1..4, or zero-amplitude n=0')
                    values = tables[section].setdefault(key, [0.]*8)
                    if n:
                        values[n-1], values[n+3] = amplitude, phase
                elif function == 4 and n == 2:
                    tables[section].setdefault(key, [0., amplitude, 0., 0., 0., phase, 0., 0.])
                else:
                    fail(source, 'Only AMBER function 9 proper and function 4 (n=2) improper are supported')
            elif section in ('nonbond_params', 'pairtypes'):
                fail(source, 'Explicit '+section+' is unsupported by this GALAMOST AMBER compatibility reader')
            else:
                fail(source, 'Parameter row outside a section')
        if self.defaults is None or not tables['atomtypes']:
            fail(self.path, 'AMBER ITP input requires [defaults] and [atomtypes]')
        tables['dihedraltypes'] = {key: amber_dihedral(tuple(value), 'proper' if key[1] == 9 else 'improper')
                                  for key, value in tables['dihedraltypes'].items()}
        for name, table in tables.items():
            setattr(self, name, MappingProxyType(table))

    @property
    def counts(self):
        return {name: len(getattr(self, name))
                for name in ('atomtypes', 'bondtypes', 'angletypes', 'dihedraltypes')}

    def _match(self, kind, types, label):
        if kind != 'dihedral':
            table = getattr(self, kind+'types')
            key = _canonical(types)
            if key not in table:
                fail(self.path, 'Missing '+kind+' parameters for '+label+' '+str(types))
            return table[key]
        suffix = re.search(r'_F(\d+)$', label)
        if suffix is None or int(suffix[1]) not in (4, 9):
            fail(label, 'AMBER dihedral label must end in _F4 or _F9')
        for (pattern, function), values in self.dihedraltypes.items():
            if function == int(suffix[1]) and any(
                    all(p == 'X' or p == t for p, t in zip(pattern, order))
                    for order in (types, types[::-1])):
                return values
        fail(self.path, 'Missing AMBER dihedral parameters for '+label+' '+str(types))

    def resolve(self, info):
        """Select coefficients using snapshot atom types and original tag topology."""
        missing = set(info.typemap)-set(self.atomtypes)
        if missing:
            fail(self.path, 'Missing atom types: '+', '.join(sorted(missing)))
        if any(self.atomtypes[t].particle_type != 'A' for t in info.typemap):
            fail(self.path, 'Virtual sites/shell particles are unsupported')
        pairs = {}
        for a, b in combinations_with_replacement(info.typemap, 2):
            ai, aj = self.atomtypes[a], self.atomtypes[b]
            pairs[tuple(sorted((a, b)))] = _numbers(
                (math.sqrt(ai.w*aj.w), .5*(ai.v+aj.v), 1.), 'Mixed AMBER LJ '+a+'/'+b)
        atom_types = info.data.type
        tables, cache, seen_pairs = {}, {}, set()
        for kind, count in (('bond', 2), ('angle', 3), ('dihedral', 4), ('pair', 2)):
            table = {}
            for row in getattr(info.data, kind, []):
                label, tags = row[0], row[1:]
                if len(tags) != count or any(not isinstance(i, Integral) or isinstance(i, bool)
                                             or not 0 <= i < len(atom_types) for i in tags):
                    fail(label, 'Invalid '+kind+' indices')
                if len(set(tags)) != count:
                    fail(label, 'Repeated atom in '+kind)
                if kind == 'pair':
                    key = tuple(sorted(tags))
                    if key in seen_pairs:
                        fail(label, 'Duplicate explicit pair '+str(key))
                    seen_pairs.add(key)
                    table[label] = (1./self.defaults.fudge_lj, 1./self.defaults.fudge_qq)
                    continue
                types = tuple(self.atomtypes[atom_types[i]].bonded_type for i in tags)
                key = (kind, label, _canonical(types))
                if key not in cache:
                    cache[key] = self._match(kind, types, label)
                values = cache[key]
                if label in table and table[label] != values:
                    fail(label, 'One topology label resolves to different AMBER parameters')
                table[label] = values
            tables[kind] = MappingProxyType(table)
        return resolved_amber_parameters(MappingProxyType(pairs), tables['bond'], tables['angle'],
                                       tables['dihedral'], tables['pair'])

    def validate(self, info):
        self.resolve(info)
        return self

    def build(self, info, *, rcut, kappa, grid=None, mesh_spacing=.15, epsilonr=1.,
              exclusion=('bond', 'angle', 'dihedral'), energy_shift=True,
              coulomb_shift=False, r_switch=None):
        from pygamd import force
        parameters = self.resolve(info)
        real = LJ_Ewald_force(info, self, rcut=rcut, kappa=kappa, epsilonr=epsilonr,
                              exclusion=exclusion, energy_shift=energy_shift,
                              coulomb_shift=coulomb_shift, r_switch=r_switch)
        components = dict(real=real, reciprocal=force.pppm(info, grid=grid, mesh_spacing=mesh_spacing,
                          kappa=kappa, rcut=rcut, epsilonr=epsilonr, exclusion=exclusion))
        for kind, factory in [('bond', bond_force_harmonic), ('angle', angle_force_harmonic),
                              ('dihedral', dihedral_force_amber_cosine)]:
            if _types(info, kind):
                components[kind] = factory(info, self)
        if parameters.pair14_divisors:
            pair = force.lj_coulomb_pair(info, nonbonded=real)
            for name, divisors in parameters.pair14_divisors.items():
                pair.set_divided_factor_VDWELEC(name, *divisors)
            components['pair14'] = pair
        return force_set(info, MappingProxyType(components))

    def add_to(self, app, **kwargs):
        return self.build(app.info, **kwargs).add_to(app)


# Compatibility alias.
AmberItpForceField = itp_force_field


from .force_field_opls_gala import read_snapshot, force_set, _types
from . import force_field_opls_itp as _opls


def _field(filename):
    return filename if isinstance(filename, itp_force_field) else itp_force_field(filename)


def LJ_Ewald_force(info, filename, *, rcut, kappa, epsilonr=1.,
                   exclusion=('bond', 'angle', 'dihedral'), energy_shift=False,
                   coulomb_shift=False, r_switch=None):
    resolved = _field(filename).resolve(info)
    return _opls._real(info, resolved, _opls._positive(rcut, 'rcut'), _opls._positive(kappa, 'kappa'),
                       _opls._positive(epsilonr, 'epsilonr'), exclusion, energy_shift, coulomb_shift, r_switch)


def bond_force_harmonic(info, filename):
    return _opls._bonded(info, 'bond', _field(filename).resolve(info).bond_params)


def angle_force_harmonic(info, filename):
    return _opls._bonded(info, 'angle', _field(filename).resolve(info).angle_params)


def dihedral_force_amber_cosine(info, filename):
    from pygamd import force
    result = force.dihedral(info, 'amber_cosine')
    for name, values in _field(filename).resolve(info).dihedral_params.items():
        result.setParams(name, list(values.parameters), term=values.term)
    return result
