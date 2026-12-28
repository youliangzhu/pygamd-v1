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

Explicit scaled 1-4 interactions, following GALAMOST 4.0.6 LJCoulombPair.

Unscreened Coulomb is intentional: PPPM's exclusion correction removes the
excluded reciprocal erf term. Coordinates are in nm, energy in kJ/mol and
charges in e by default. No molecular connectivity is inferred here.
The 1-4 LJ energy is unshifted by default, independently of the ordinary
nonbonded energy shift. Enable it explicitly with setEnergy_shift(True).
'''
import math
import numpy as np

from pygamd.backend.cupy import import_cupy
from pygamd.backend.cupy.topology import get_pair_topology

_SOURCE = r'''
extern "C" __global__ void lj_coulomb_pair(
    int count, int ntypes, const int* pairs, const int* pair_types,
    const float* pos, const float* charge, const float* box,
    const float* params, const float* scales, float* force, float* vp)
{
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= count) return;
    int i = pairs[2*p], j = pairs[2*p+1];
    int ti = (int)pos[4*i+3], tj = (int)pos[4*j+3];
    const float* pm = params + 5*(ti*ntypes+tj);
    float sv = scales[2*pair_types[p]], sq = scales[2*pair_types[p]+1];
    float dx = pos[4*i]-pos[4*j];
    float dy = pos[4*i+1]-pos[4*j+1];
    float dz = pos[4*i+2]-pos[4*j+2];
    dx -= box[0]*floorf(dx/box[0]+0.5f);
    dy -= box[1]*floorf(dy/box[1]+0.5f);
    dz -= box[2]*floorf(dz/box[2]+0.5f);
    float r2 = dx*dx+dy*dy+dz*dz;
    if (r2 >= pm[3]) return; // GALAMOST applies the nonbonded cutoff to 1-4 too.
    float inv2 = 1.0f/r2, inv = sqrtf(inv2), inv6 = inv2*inv2*inv2;
    float u = 0.0f, f = 0.0f;
    if (pm[0] != 0.0f && sv != 0.0f) {
        u = sv*(inv6*(pm[0]*inv6-pm[1])-pm[4]);
        f = sv*inv2*inv6*(12.0f*pm[0]*inv6-6.0f*pm[1]);
    }
    if (sq != 0.0f) {
        float uq = sq*pm[2]*charge[i]*charge[j]*inv;
        u += uq;
        f += uq*inv2;
    }
    atomicAdd(force+3*i, f*dx); atomicAdd(force+3*j, -f*dx);
    atomicAdd(force+3*i+1, f*dy); atomicAdd(force+3*j+1, -f*dy);
    atomicAdd(force+3*i+2, f*dz); atomicAdd(force+3*j+2, -f*dz);
    float vir = r2*f/6.0f;
    atomicAdd(vp+2*i, vir); atomicAdd(vp+2*j, vir);
    atomicAdd(vp+2*i+1, 0.5f*u); atomicAdd(vp+2*j+1, 0.5f*u);
}
'''


class lj_coulomb_pair:
    graph_name = 'lj_coulomb_pair'

    def __init__(self, info, nonbonded=None, coulomb_const=None):
        self.info = info
        self.topo = get_pair_topology(info)
        self.source = getattr(nonbonded, 'data', nonbonded)
        if self.source is None:
            self.source = getattr(info, '_lj_coulomb_pair_source', None)
        if self.source is not None:
            if self.source.info is not info or self.source.param_style not in ('lj_coulomb', 'lj_coulomb_erfc'):
                raise ValueError('nonbonded must be an LJ+Coulomb force on the same snapshot')
        if coulomb_const is not None and (not math.isfinite(coulomb_const) or coulomb_const <= 0):
            raise ValueError('coulomb_const must be finite and positive')
        self.coulomb_const = coulomb_const
        self.energy_shift = False  # independent of the ordinary nonbonded shift
        self.overrides = {}
        self.scales = [None for _ in self.topo.typemap]
        self.revision = 0
        self.prepared_token = None
        self.cp = self.kernel = self.d_params = self.d_scales = None
        self.block_size = 128

    def setParams(self, type_i, type_j, param):
        """Override [epsilon, sigma, alpha, epsilonr, rcut] for atom types."""
        if len(param) != 5:
            raise ValueError('Expected [epsilon, sigma, alpha, epsilonr, rcut]')
        eps, sigma, alpha, epsr, rc = map(float, param)
        if not all(map(math.isfinite, (eps, sigma, alpha, epsr, rc))) or eps < 0 or sigma < 0 or epsr <= 0 or rc <= 0:
            raise ValueError('Parameters must be finite; epsilon/sigma >= 0, epsilonr/rcut > 0')
        ti = self.info.convert_name_to_id(type_i)
        tj = self.info.convert_name_to_id(type_j)
        cc = 138.935 if self.coulomb_const is None else self.coulomb_const
        pm = [4*eps*sigma**12, 4*eps*alpha*sigma**6, cc/epsr, rc*rc]
        self.overrides[ti*self.info.ntypes+tj] = pm
        self.overrides[tj*self.info.ntypes+ti] = pm
        self.revision += 1

    def setDividedFactorVDWELEC(self, *args):
        """(pair_type, vdw_divisor, elec_divisor), or (vdw, elec) for all."""
        if len(args) == 3:
            name, vdw, elec = args
            if name not in self.topo.typemap:
                raise ValueError('Unknown explicit pair type %r' % name)
            ids = [self.topo.typemap.index(name)]
        elif len(args) == 2:
            vdw, elec = args
            ids = range(len(self.scales))
        else:
            raise TypeError('Expected (pair_type, vdw, elec) or (vdw, elec)')
        vdw, elec = float(vdw), float(elec)
        if not all(math.isfinite(x) and x > 0 for x in (vdw, elec)):
            raise ValueError('Divisors must be finite and positive')
        for tid in ids:
            self.scales[tid] = [1.0/vdw, 1.0/elec]
        self.revision += 1

    def setEnergy_shift(self, enabled=True):
        """Explicitly enable or disable the 1-4 LJ energy shift."""
        self.energy_shift = bool(enabled)
        self.revision += 1

    def _token(self):
        return (self.revision, getattr(self.source, 'parameter_revision', 0))

    def _prepare(self):
        if self.cp is None:
            self.cp = import_cupy('LJCoulombPair')
        if self.kernel is None:
            self.kernel = self.cp.RawKernel(_SOURCE, 'lj_coulomb_pair')
            self.kernel.compile()
        if self.prepared_token == self._token():
            return
        if getattr(self.info, 'd_charge', None) is None:
            raise ValueError('LJCoulombPair requires charges in the snapshot')
        for name, scale in zip(self.topo.typemap, self.scales):
            if scale is None:
                raise ValueError('Set 1-4 divisors for pair type %r' % name)
        nt = self.info.ntypes
        table = np.zeros((nt*nt, 5), dtype=np.float32)
        defined = set()
        shift = self.energy_shift
        for idx in range(nt*nt):
            pm = self.overrides.get(idx)
            if pm is None and self.source is not None and self.source.params[idx]:
                src = self.source.params[idx]
                cc = src[2]
                if self.coulomb_const is not None:
                    cc *= self.coulomb_const/138.935
                pm = [src[0], src[1], cc, src[-1]]
            if pm is None:
                continue
            if not all(map(math.isfinite, pm)) or pm[3] <= 0:
                raise ValueError('Invalid inherited 1-4 coefficients/cutoff')
            table[idx, :4] = pm
            if shift:
                inv6 = pm[3]**-3
                table[idx, 4] = inv6*(pm[0]*inv6-pm[1])
            defined.add(idx)
        # Only atom-type combinations occurring in the explicit table are required.
        tag_types = [self.info.typemap.index(t) for t in self.info.data.type]
        for a, b in self.topo._topo.host_tags:
            ti, tj = tag_types[a], tag_types[b]
            if ti*nt+tj not in defined:
                raise ValueError('Missing 1-4 LJ parameters for %s / %s' % (self.info.typemap[ti], self.info.typemap[tj]))
        self.d_params = self.cp.asarray(table)
        self.d_scales = self.cp.asarray(self.scales, dtype=self.cp.float32)
        self.prepared_token = self._token()

    def calculate(self, timestep):
        if not self.topo.count:
            return
        self._prepare()
        self.graph_force_add()

    def graph_ready(self):
        return not self.topo.count or (self.kernel is not None and self.prepared_token == self._token())

    def graph_unready_reason(self):
        return 'none' if self.graph_ready() else 'lj_coulomb_pair_params_or_kernel'

    def graph_signature(self):
        if not self.topo.count:
            return (self.graph_name, 0)
        cu = self.info.cu
        return (self.graph_name, self.topo.count, self._token(), id(self.topo.d_indices),
                id(self.topo.d_typeid), id(self.d_params), id(self.d_scales),
                *(id(cu.dev(k)) for k in ('pos', 'charge', 'box', 'force', 'virial_potential')))

    def graph_force_add(self):
        if not self.topo.count:
            return
        cu = self.info.cu
        self.kernel(((self.topo.count+self.block_size-1)//self.block_size,), (self.block_size,),
                    (np.int32(self.topo.count), np.int32(self.info.ntypes),
                     self.topo.d_indices, self.topo.d_typeid, cu.dev('pos'), cu.dev('charge'),
                     cu.dev('box'), self.d_params, self.d_scales, cu.dev('force'),
                     cu.dev('virial_potential')))
