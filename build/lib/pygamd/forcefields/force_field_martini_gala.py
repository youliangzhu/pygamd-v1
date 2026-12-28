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

"""MARTINI GALAMOST tables: shifted LJ/Coulomb, harmonic bonds, cosine angles."""
from types import MappingProxyType
from . import force_field_opls_gala as _opls
from .force_field_opls_gala import read_snapshot, force_set, _types, _positive


class gala_force_field(_opls.gala_force_field):
    _functions = dict(_opls.gala_force_field._functions, angle_params=(2,), dihedral_params=())

    def validate(self, info):
        if _types(info, 'dihedral') or _types(info, 'pair'):
            raise ValueError('This MARTINI reader supports bonds and cosine angles, without dihedrals/1-4 pairs')
        return super().validate(info)

    def build(self, info, *, rcut=1.2, rshift=.9, epsilonr=15., exclusion=('bond',)):
        self.validate(info)
        components = {'nonbonded': LJ_coulomb_shift_force(info, self, rcut=rcut, rshift=rshift,
                                                         epsilonr=epsilonr, exclusion=exclusion)}
        if _types(info, 'bond'):
            components['bond'] = bond_force_harmonic(info, self)
        if _types(info, 'angle'):
            components['angle'] = angle_force_harmonic_cos(info, self)
        return force_set(info, MappingProxyType(components))


def _parameters(info, filename):
    if hasattr(filename, 'resolve'):
        return filename.resolve(info)
    field = filename if isinstance(filename, gala_force_field) else gala_force_field(filename)
    return field.validate(info)


def LJ_coulomb_shift_force(info, filename, *, rcut=1.2, rshift=.9, epsilonr=15., exclusion=('bond',)):
    from pygamd import force
    table = _parameters(info, filename).pair_params
    rcut, epsilonr = _positive(rcut, 'rcut'), _positive(epsilonr, 'epsilonr')
    rshift = float(rshift)
    if not 0 <= rshift < rcut:
        raise ValueError('rshift must satisfy 0 <= rshift < rcut')
    result = force.nonbonded_c(info, rcut, 'lj_coulomb_shift', exclusion=exclusion)
    for (a, b), values in table.items():
        if a in info.typemap and b in info.typemap:
            result.setParams(a, b, [*values, rcut, rshift])
    result.setCoulomb(rcut, rshift, epsilonr)
    return result


def _bonded(info, filename, kind, potential):
    from pygamd import force
    table = getattr(_parameters(info, filename), kind+'_params')
    result = getattr(force, kind)(info, potential)
    for name in _types(info, kind):
        result.setParams(name, list(table[name]))
    return result


def bond_force_harmonic(info, filename):
    return _bonded(info, filename, 'bond', 'harmonic')


def angle_force_harmonic_cos(info, filename):
    return _bonded(info, filename, 'angle', 'harmonic_cos')
