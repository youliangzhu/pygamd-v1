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

"""GALAMOST AMBER tables: harmonic bonds/angles and native Amber torsions."""
from . import force_field_opls_gala as _opls
from .force_field_opls_gala import read_snapshot, force_set


class gala_force_field(_opls.gala_force_field):
    _columns = dict(_opls._COLUMNS, dihedral_params=(5, 10))
    _functions = dict(_opls.gala_force_field._functions, dihedral_params=(4, 9))
    _dihedral_potential = 'amber_cosine'

    def _normalize(self, section, numbers, function, fail):
        if section == 'dihedral_params':
            if function == 9 and len(numbers) != 8:
                fail('AMBER proper requires K1..K4 and phase1..phase4')
            if function == 4 and len(numbers) == 3:
                phase, k, n = numbers
                if n != 2:
                    fail('AMBER improper requires multiplicity 2')
                return (0., k, 0., 0., 0., phase, 0., 0.)
            if function == 4 and any(numbers[i] != 0 for i in (0, 2, 3)):
                fail('Native AMBER improper only uses the second cosine term')
        return numbers

    def build(self, info, *, pair14=(2., 1.200048002), **kwargs):
        return super().build(info, pair14=pair14, **kwargs)


def dihedral_force_amber_cosine(info, filename):
    field = filename if isinstance(filename, gala_force_field) else gala_force_field(filename)
    return _opls._bonded(info, field, 'dihedral', 'amber_cosine')


def LJ_Ewald_force(info, filename, **kwargs):
    field = filename if isinstance(filename, gala_force_field) else gala_force_field(filename)
    return _opls.LJ_Ewald_force(info, field, **kwargs)


def bond_force_harmonic(info, filename):
    field = filename if isinstance(filename, gala_force_field) else gala_force_field(filename)
    return _opls.bond_force_harmonic(info, field)


def angle_force_harmonic(info, filename):
    field = filename if isinstance(filename, gala_force_field) else gala_force_field(filename)
    return _opls.angle_force_harmonic(info, field)
