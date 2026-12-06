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

"""Conservative Verlet-list reuse under orthorhombic box deformation."""
import numpy as np


def affine_parameters(box, reference_box, rcut, rbuff):
    """Bound omitted pairs by s_min*(rcut+rbuff) - 2*max(nonaffine drift).

    reference_box belongs to the last neighbor BUILD, not the last check.
    A negative budget forces a rebuild, even for perfectly affine positions.
    A float32 roundoff allowance keeps the boundary test conservative.
    """
    scale = tuple(float(box[a])/float(reference_box[a]) for a in range(3))
    margin = 8.0*np.finfo(np.float32).eps*max(map(float, box))
    budget = .5*(min(scale)*(float(rcut)+float(rbuff))-float(rcut))-margin
    return (*map(np.float32, scale), np.float32(max(budget, 0.)**2)), budget > 0.


AFFINE_CHECK_SOURCE = r'''
extern "C" __global__ void affine_skin_check(
    int n, const float* pos, const float* box, const float* reference,
    float sx, float sy, float sz, float budget_sq, int* situation)
{
    int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i >= n) return;
    float dx = pos[4*i] - sx*reference[3*i];
    float dy = pos[4*i+1] - sy*reference[3*i+1];
    float dz = pos[4*i+2] - sz*reference[3*i+2];
    dx -= box[0]*floorf(dx/box[0]+0.5f);
    dy -= box[1]*floorf(dy/box[1]+0.5f);
    dz -= box[2]*floorf(dz/box[2]+0.5f);
    float d2 = dx*dx + dy*dy + dz*dz;
    if (!(d2 < budget_sq)) atomicExch(situation, 1);
}
'''
