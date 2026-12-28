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

Force-field readers for CuPy PyGAMD; no top-level package changes needed.'''
from . import (force_field_opls_gala, force_field_opls_itp,
               force_field_amber_gala, force_field_amber_itp,
               force_field_martini_gala, force_field_martini_itp)
from .force_field_opls_gala import (
    gala_force_field, force_set, read_snapshot, LJ_Ewald_force,
    bond_force_harmonic, angle_force_harmonic, dihedral_force_OPLS_cosine,
)
from .force_field_opls_itp import itp_force_field

# Existing imports remain valid; new scripts use the explicit family modules.
GalaForceField = gala_force_field
ForceSet = force_set
ItpForceField = itp_force_field
AmberItpForceField = force_field_amber_itp.itp_force_field
LJEwaldForce = LJ_Ewald_force
BondForceHarmonic = bond_force_harmonic
AngleForceHarmonic = angle_force_harmonic
DihedralForceOPLSCosine = dihedral_force_OPLS_cosine

__all__ = ['gala_force_field', 'itp_force_field', 'force_set', 'read_snapshot',
           'LJ_Ewald_force', 'bond_force_harmonic', 'angle_force_harmonic', 'dihedral_force_OPLS_cosine',
           'force_field_opls_gala', 'force_field_opls_itp', 'force_field_amber_gala',
           'force_field_amber_itp', 'force_field_martini_gala', 'force_field_martini_itp']
