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

import numpy as np
from pygamd.plists.cplist import cplist


# Spatially local pairs of source particles keep the union of buffered targets small.
_ORDER = r'''
extern "C" __global__ void order_cell_members(
    const float4* pos, const int* counts, int* members, int width,
    const float* lo, const float* inv_width)
{
    unsigned lane=threadIdx.x;
    int cell=blockIdx.x, n=counts[cell];
    extern __shared__ unsigned long long keys[];
    unsigned long long key=~0ull;
    if (lane<n) {
        int i=members[cell*width+lane];
        float4 p=pos[i];
        float x=(p.x-lo[0])*inv_width[0], y=(p.y-lo[1])*inv_width[1], z=(p.z-lo[2])*inv_width[2];
        unsigned ix=(unsigned)((x-floorf(x))*16), iy=(unsigned)((y-floorf(y))*16), iz=(unsigned)((z-floorf(z))*16);
        unsigned morton=0;
        #pragma unroll
        for (int bit=0; bit<4; ++bit)
            morton |= (((ix>>bit)&1) | (((iy>>bit)&1)<<1) | (((iz>>bit)&1)<<2)) << (3*bit);
        key=((unsigned long long)morton<<32) | (unsigned)i;
    }
    keys[lane]=key;
    __syncthreads();
    for (unsigned step=2; step<=blockDim.x; step*=2) {
        for (unsigned stride=step/2; stride; stride/=2) {
            unsigned partner=lane^stride;
            if (lane<partner) {
                unsigned long long a=keys[lane], b=keys[partner];
                if ((lane&step) ? a<b : a>b) {keys[lane]=b; keys[partner]=a;}
            }
            __syncthreads();
        }
    }
    if (lane<n) members[cell*width+lane]=(int)keys[lane];
}
'''

# Two source particles share a packed list of targets. The low two bits select
# exactly the nonexcluded pairs inside the buffered cutoff at the last build.
_BUILD = r'''
extern "C" __global__ void build_cluster_targets(
    const float4* pos, const float* box, const int* adj, const int* counts,
    const int* members, int cell_width, int pairs_per_cell, const int* tag,
    const int* excl_size, const int* excl, int excl_width, float cutoff2,
    int2* sources, int* sizes, unsigned* targets, int width, int* overflow)
{
    int row = blockIdx.x, cell = row / pairs_per_cell, start = (row % pairs_per_cell)*2;
    int tid = threadIdx.x, lane = tid & 31;
    __shared__ int indices[2], tags[2], used;
    __shared__ float4 points[2];
    if (tid < 2) {
        int i = start+tid < counts[cell] ? members[cell*cell_width+start+tid] : -1;
        indices[tid] = i;
        if (i >= 0) { points[tid] = pos[i]; tags[tid] = tag[i]; }
    }
    if (tid == 0) used = 0;
    __syncthreads();
    if (tid == 0) sources[row] = make_int2(indices[0],indices[1]);
    if (indices[0] < 0) { if (tid == 0) sizes[row] = 0; return; }
    float bx=box[0], by=box[1], bz=box[2];
    for (int a=0; a<27; ++a) {
        int other = adj[cell*27+a];
        if (other < 0) continue;
        int n = counts[other];
        for (int base=0; base<n; base+=blockDim.x) {
            unsigned mask=0;
            int j=0;
            if (base+tid < n) {
                j=members[other*cell_width+base+tid];
                float4 q=pos[j];
                int tj=tag[j];
                #pragma unroll
                for (int s=0;s<2;++s) {
                    if (indices[s]<0 || indices[s]==j) continue;
                    float dx=points[s].x-q.x, dy=points[s].y-q.y, dz=points[s].z-q.z;
                    dx -= dx>=0.5f*bx ? bx : (dx< -0.5f*bx ? -bx : 0.f);
                    dy -= dy>=0.5f*by ? by : (dy< -0.5f*by ? -by : 0.f);
                    dz -= dz>=0.5f*bz ? bz : (dz< -0.5f*bz ? -bz : 0.f);
                    if (dx*dx+dy*dy+dz*dz >= cutoff2) continue;
                    bool allowed=true;
                    for (int e=0;e<excl_size[tags[s]];++e)
                        if (excl[tags[s]*excl_width+e]==tj) {allowed=false;break;}
                    if (allowed) mask |= 1u<<s;
                }
            }
            unsigned ballot=__ballot_sync(0xffffffff,mask!=0);
            if (ballot) {
                int offset=lane==0 ? atomicAdd(&used,__popc(ballot)) : 0;
                offset=__shfl_sync(0xffffffff,offset,0);
                if (mask) {
                    int slot=offset+__popc(ballot & ((1u<<lane)-1u));
                    if (slot<width) targets[(size_t)row*width+slot]=((unsigned)j<<2)|mask;
                }
            }
        }
    }
    __syncthreads();
    if (tid==0) { sizes[row]=used; if (used>width) atomicMax(overflow+1,used); }
}
'''


class cluster_tiles(cplist):
    def _allocate_neighbors(self, cp, npa):
        self._order = cp.RawKernel(_ORDER, "order_cell_members")
        self._build_targets = cp.RawKernel(_BUILD, "build_cluster_targets")
        self.sources = self.sizes = self.targets = None

    def _build_neighbors(self):
        cells = self.clist
        threads = 1 << (int(cells.nmax)-1).bit_length()
        if threads <= 1024:
            self._order((cells.ncell,), (threads,), (self._dev("pos","d_pos"),cells.d_cell_size,
                        cells.d_cell_members,np.int32(cells.nmax),cells.d_box_low_boundary,cells.d_inv_width),
                        shared_mem=8*threads)
        pairs_per_cell = (cells.nmax + 1) // 2
        rows = cells.ncell * pairs_per_cell
        if self.sizes is None or self.sizes.size != rows:
            self.sources = self.cp.empty((rows, 2), dtype=self.cp.int32)
            self.sizes = self.cp.empty(rows, dtype=self.cp.int32)
            self.targets = None
        while True:
            if self.targets is None:
                self.targets = self.cp.empty((rows, self.nmax), dtype=self.cp.uint32)
            self.d_situation.fill(0)
            self._build_targets((rows,), (self.cluster_size * 8,), (
                self._dev("pos","d_pos"), self._dev("box","d_box"), cells.d_cell_adj,
                cells.d_cell_size, cells.d_cell_members, np.int32(cells.nmax), np.int32(pairs_per_cell),
                self._dev("tag","d_tag"), self.d_excl_size, self.d_excl_list,
                np.int32(self.excl_width), np.float32(self.cutoff_rsq), self.sources,
                self.sizes, self.targets, np.int32(self.nmax), self.d_situation))
            needed = int(self.d_situation.get()[1])
            if needed <= self.nmax:
                break
            self.nmax = (needed + 31) & ~31
            self.targets = None
