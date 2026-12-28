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
"""Device-triggered, capacity-safe neighbor rows for small fixed-box systems."""
import numpy as np

_SOURCE = r'''
extern "C" __global__ void rows_check(int n, const float* pos, const float* last,
        const float* box, float threshold, int forced, int* state)
{
    int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i >= n) return;
    float dsq = 0;
    for (int a=0; a<3; ++a) {
        float x = pos[4*i+a], L = box[a];
        if (!(x >= -0.5f*L && x < 0.5f*L)) {
            atomicCAS(state+3, 0, i+1);
            return;
        }
        if (!forced) {
            float dx = x-last[3*i+a];
            if (dx >= L*.5f) dx -= L;
            else if (dx < -L*.5f) dx += L;
            dsq += dx*dx;
        }
    }
    if (forced || dsq > threshold) atomicExch(state, 1);
}

// Conditional counting sort. Offsets and members require O(cells + particles)
// storage, including when all particles occupy the same cell.
extern "C" __global__ void rows_bin(int n, const float* pos, const float* lo,
        const float* inv, const int* dim, int* counts, int* cell, int* rank,
        const int* state)
{
    int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (!state[0] || state[3] || i >= n) return;
    int xyz[3];
    for (int a=0; a<3; ++a) {
        int v = int((pos[4*i+a]-lo[a])*inv[a]);
        xyz[a] = (v == dim[a]) ? 0 : v;
    }
    int id = (xyz[0]*dim[1]+xyz[1])*dim[2]+xyz[2];
    cell[i] = id;
    rank[i] = atomicAdd(counts+id,1);
}

extern "C" __global__ void rows_prefix(int cells, int* counts, int* offsets,
        const int* state)
{
    if (!state[0] || state[3]) return;
    extern __shared__ int scan[];
    int lane = threadIdx.x;
    int value = lane < cells ? counts[lane] : 0;
    scan[lane] = value;
    __syncthreads();
    for (int s=1; s<blockDim.x; s*=2) {
        int prev = lane >= s ? scan[lane-s] : 0;
        __syncthreads();
        scan[lane] += prev;
        __syncthreads();
    }
    if (lane < cells) {
        offsets[lane] = scan[lane]-value;
        counts[lane] = 0;
        if (lane+1 == cells) offsets[cells] = scan[lane];
    }
}

extern "C" __global__ void rows_scatter(int n, const int* cell, const int* rank,
        const int* offsets, int* members, const int* state)
{
    int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (state[0] && !state[3] && i<n) members[offsets[cell[i]]+rank[i]]=i;
}

extern "C" __global__ void rows_build(int n, const float* pos, const float* box,
        const int* tags, const int* cell, const int* offsets, const int* members,
        const int* adj, const int* excl_size, const int* excl, int excl_width,
        float cutoff2, int width, int* sizes, int* rows, float* last,
        int* state, int step)
{
    int i = (blockIdx.x*blockDim.x+threadIdx.x)/32, lane = threadIdx.x%32;
    if (!state[0] || state[3] || i>=n) return;
    int written=0, tag=tags[i];
    for (int c=0; c<27; ++c) {
        int neighbor_cell=adj[cell[i]*27+c];
        if (neighbor_cell<0) continue;
        int end=offsets[neighbor_cell+1];
        for (int k=offsets[neighbor_cell]; k<end; k+=32) {
            bool valid=k+lane<end;
            int j=valid ? members[k+lane] : i;
            valid = valid && i!=j;
            if (valid) {
                float dsq=0;
                for (int a=0; a<3; ++a) {
                    float dx=pos[4*i+a]-pos[4*j+a], L=box[a];
                    if (dx>=L*.5f) dx-=L;
                    else if (dx< -L*.5f) dx+=L;
                    dsq+=dx*dx;
                }
                valid=dsq<cutoff2;
                for(int e=0; valid && e<excl_size[tag]; ++e)
                    valid=excl[tag*excl_width+e]!=tags[j];
            }
            unsigned mask=__ballot_sync(0xffffffffu,valid);
            if(valid) rows[i*width+written+__popc(mask & ((1u<<lane)-1))]=j;
            written+=__popc(mask);
        }
    }
    if (lane<3) last[3*i+lane]=pos[4*i+lane];
    if (lane==0) {
        sizes[i]=written;
        if (i==0) { state[1]++; state[2]=step; }
    }
}
'''


class DeviceRows:
    def __init__(self, owner):
        cp = owner.cp
        n, cells = int(owner.info.npa), int(owner.clist.ncell)
        # Reserve the mathematical row bound. The force kernel reads only the
        # live prefix. Restrict this tradeoff to small systems and available VRAM.
        width = max(1, n-1)
        self.rows = cp.empty((n, width), dtype=cp.int32)
        self.cell = cp.empty(n, dtype=cp.int32)
        self.rank = cp.empty_like(self.cell)
        self.members = cp.empty_like(self.cell)
        self.offsets = cp.empty(cells+1, dtype=cp.int32)
        self.counts = cp.zeros(cells, dtype=cp.int32)
        self.state = cp.asarray([0,0,-1,0], dtype=cp.int32)
        self.prefix_threads = 1 << (cells-1).bit_length()
        mod = cp.RawModule(code=_SOURCE)
        self.check, self.bin, self.prefix, self.scatter, self.build = [
            mod.get_function("rows_"+k) for k in ("check","bin","prefix","scatter","build")
        ]

    @staticmethod
    def fits(owner):
        n = int(owner.info.npa)
        cells = int(owner.clist.ncell)
        budget = 64*1024**2
        need = 4*(n*max(1,n-1)+3*n+2*cells+5)
        return (0<n and 0<cells<=1024 and need<=budget and
                need<=owner.cp.cuda.runtime.memGetInfo()[0]//4)

    def status(self, owner):
        state = self.state.get()
        if state[3]:
            owner._built = False
            self.state[3:].fill(0)
            raise RuntimeError("Nonfinite or out-of-box particle %d during neighbor check" % (state[3]-1))
        return state

    def calculate(self, owner, force, step):
        n = np.int32(owner.info.npa)
        cl = owner.clist
        pos, box = owner._dev("pos","d_pos"), owner._dev("box","d_box")
        grid = (owner.particle_nblocks,)
        block = (owner.particle_block_size,)
        self.state[:1].fill(0)
        self.check(grid, block, (n,pos,owner.d_last_pos,box,np.float32(owner.rbuff_half_rsq),
                                 np.int32(force),self.state))
        self.bin(grid, block, (n,pos,cl.d_box_low_boundary,cl.d_inv_width,cl.d_dim,
                               self.counts,self.cell,self.rank,self.state))
        self.prefix((1,), (self.prefix_threads,), (np.int32(cl.ncell), self.counts,
                    self.offsets,self.state), shared_mem=4*self.prefix_threads)
        self.scatter(grid, block, (n,self.cell,self.rank,self.offsets,self.members,self.state))
        self.build(((int(n)+3)//4,), (128,), (n,pos,box,owner._dev("tag","d_tag"),
                   self.cell,self.offsets,self.members,cl.d_cell_adj,owner.d_excl_size,
                   owner.d_excl_list,np.int32(owner.excl_width),np.float32(owner.cutoff_rsq),
                   np.int32(self.rows.shape[1]),owner.d_neighbor_size,self.rows,
                   owner.d_last_pos,self.state,np.int32(step)))
