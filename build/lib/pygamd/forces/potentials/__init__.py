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

CuPy RawKernel potential library.

The layout mirrors pygamd-numba.forces.potentials: force kernels live in
pygamd.forces, while reusable potential descriptors live here.
'''

from pygamd.forces.potentials.base import (
	RawPairPotential,
	pair_raw,
	bond_raw,
	angle_raw,
	dihedral_raw,
	pair_charge,
)
from pygamd.forces.potentials.nb_library import (
	lj_raw,
	gem4_raw,
	lj_coulomb,
	lj_coulomb_shift,
	lj_coulomb_erfc,
	coulomb_erfc,
	get_pair_charge_builtin,
)
from pygamd.forces.potentials.bonded_library import (
	bond_harmonic_raw,
	angle_harmonic_raw,
	angle_harmonic_cos_raw,
	dihedral_periodic_raw,
	dihedral_harmonic_raw,
	dihedral_amber_cosine_raw,
	dihedral_opls_cosine_raw,
	get_bond_builtin,
	get_angle_builtin,
	get_dihedral_builtin,
)

__all__ = [
	"RawPairPotential",
	"pair_raw",
	"bond_raw",
	"angle_raw",
	"dihedral_raw",
	"pair_charge",
	"lj_raw",
	"gem4_raw",
	"lj_coulomb",
	"lj_coulomb_shift",
	"lj_coulomb_erfc",
	"coulomb_erfc",
	"bond_harmonic_raw",
	"angle_harmonic_raw",
	"angle_harmonic_cos_raw",
	"dihedral_periodic_raw",
	"dihedral_harmonic_raw",
	"dihedral_amber_cosine_raw",
	"dihedral_opls_cosine_raw",
	"get_pair_charge_builtin",
	"get_bond_builtin",
	"get_angle_builtin",
	"get_dihedral_builtin",
]
