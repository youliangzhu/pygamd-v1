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

ITP-specific GPU adapters using existing PyGAMD topology and force buffers.

GROMACS special pairs are unshifted and have no real-space cutoff. Keeping
this adapter here avoids changing GALAMOST-compatible LJCoulombPair.
'''
import numpy as np

_DIHEDRAL = r'''
__device__ __forceinline__ void itp_fourier(
    float c, float s, const float* p, float* fp)
{
    // p = a0, a1..a6, b1..b6; U = a0 + sum(an cos(n phi)+bn sin(n phi)).
    float cn = 1.0f, sn = 0.0f;
    fp[0] = 0.0f;
    fp[1] = p[0];
    for (int n = 1; n <= 6; ++n) {
        float next = cn*c-sn*s;
        sn = sn*c+cn*s;
        cn = next;
        fp[1] += p[n]*cn+p[n+6]*sn;
        fp[0] += n*(p[n]*sn-p[n+6]*cn); // -dU/dphi
    }
}
'''

_PAIR = r'''
extern "C" __global__ void itp_pair14(
    int count, const int* pairs, const float* params,
    const float* pos, const float* charge, const float* box,
    float* force, float* vp)
{
    int p = blockIdx.x*blockDim.x+threadIdx.x;
    if (p >= count) return;
    int i = pairs[2*p], j = pairs[2*p+1];
    float d[3];
    for (int k = 0; k < 3; ++k) {
        d[k] = pos[4*i+k]-pos[4*j+k];
        d[k] -= box[k]*floorf(d[k]/box[k]+0.5f);
    }
    float r2 = d[0]*d[0]+d[1]*d[1]+d[2]*d[2];
    float inv2 = 1.0f/r2, inv = sqrtf(inv2), inv6 = inv2*inv2*inv2;
    float c6 = params[3*p], c12 = params[3*p+1];
    float uq = params[3*p+2]*charge[i]*charge[j]*inv;
    float u = inv6*(c12*inv6-c6)+uq;
    float f = inv2*(inv6*(12.0f*c12*inv6-6.0f*c6)+uq);
    for (int k = 0; k < 3; ++k) {
        atomicAdd(force+3*i+k, f*d[k]);
        atomicAdd(force+3*j+k, -f*d[k]);
    }
    atomicAdd(vp+2*i, r2*f/6.0f); atomicAdd(vp+2*j, r2*f/6.0f);
    atomicAdd(vp+2*i+1, 0.5f*u); atomicAdd(vp+2*j+1, 0.5f*u);
}
'''


def make_dihedral(info, parameters):
    from pygamd import force, potentials
    potential = potentials.dihedral_raw('itp_fourier', _DIHEDRAL, nparams=13)
    result = force.dihedral(info, potential)
    for name, values in parameters.items():
        # GROMACS functions 1/4/9 use the same ordered, signed torsion angle.
        # Do not select GALAMOST's different unsigned improper geometry.
        result.setParams(name, list(values), term='proper')
    return result


class Pair14:
    name, subname = 'force', 'opls_itp_pair14'

    def __init__(self, info, parameters):
        from pygamd.backend.cupy.topology import get_pair_topology
        from pygamd.backend.cupy import import_cupy
        self.info, self.data = info, self
        self.topo = get_pair_topology(info)
        self.cp = import_cupy('OPLS ITP special pairs')
        self.params = self.cp.asarray(parameters, dtype=self.cp.float32).reshape((-1, 3))
        if len(self.params) != self.topo.count:
            raise ValueError('ITP pair parameter count does not match snapshot topology')
        self.kernel = self.cp.RawKernel(_PAIR, 'itp_pair14')

    def compute(self, timestep):
        if self.topo.count:
            cu = self.info.cu
            self.kernel(((self.topo.count+127)//128,), (128,),
                        (np.int32(self.topo.count), self.topo.d_indices.ravel(), self.params,
                         cu.dev('pos'), cu.dev('charge'), cu.dev('box'), cu.dev('force'),
                         cu.dev('virial_potential')))
