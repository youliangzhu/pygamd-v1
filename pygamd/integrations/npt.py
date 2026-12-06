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

Isotropic Martyna–Tobias–Klein NPT, following GALAMOST NPTMTK splitting.

Particle operations, double-precision thermodynamic reductions and the barostat
kick run on CUDA. The first half-step publishes the current box to the host. Temperature means k_B T in simulation energy units.
Only 3-D orthorhombic, isotropic pressure coupling is supported: existing force
kernels supply scalar virials, not a complete pressure tensor.
'''
import math
import numpy as np

from pygamd.backend.cupy import import_cupy


_SOURCE = r'''
// Both passes use the same fixed tree for kinetic energy and scalar virial.
__device__ double2 block_sum(double2 value)
{
    __shared__ double2 warps[8];
    int lane = threadIdx.x % 32;
    int warp = threadIdx.x / 32;
    for (int stride = 16; stride; stride >>= 1) {
        value.x += __shfl_down_sync(0xffffffff, value.x, stride);
        value.y += __shfl_down_sync(0xffffffff, value.y, stride);
    }
    if (lane == 0) warps[warp] = value;
    __syncthreads();
    if (warp == 0) {
        value = lane < 8 ? warps[lane] : make_double2(0, 0);
        for (int stride = 16; stride; stride >>= 1) {
            value.x += __shfl_down_sync(0xffffffff, value.x, stride);
            value.y += __shfl_down_sync(0xffffffff, value.y, stride);
        }
    }
    return value;
}

extern "C" __global__ void mtk_partial_sums(int count, const int* members,
    const float4* velocities, const float2* virial_energy, double2* partial)
{
    double2 sum = make_double2(0, 0);
    for (int t = blockIdx.x*blockDim.x + threadIdx.x; t < count; t += gridDim.x*blockDim.x) {
        int i = members[t];
        float4 v = velocities[i];
        double x = v.x, y = v.y, z = v.z;
        sum.x += (double)v.w * (x*x + y*y + z*z);
        sum.y += (double)virial_energy[i].x;
    }
    sum = block_sum(sum);
    if (threadIdx.x == 0) partial[blockIdx.x] = sum;
}

extern "C" __global__ void mtk_finish_sums(int count, const double2* partial,
    double* result, int kick, int use_device_rate, double host_rate,
    double volume, double pressure, double ndof, double half_dt, double inertia,
    double compressibility)
{
    double2 sum = threadIdx.x < count ? partial[threadIdx.x] : make_double2(0, 0);
    sum = block_sum(sum);
    if (threadIdx.x != 0) return;
    result[0] = sum.x;
    result[1] = sum.y;
    if (kick) {
        double rate = use_device_rate ? result[2] : host_rate;
        double instant_pressure = (sum.x/3.0 + sum.y)/volume;
        double delta = half_dt * (volume*(instant_pressure-pressure) + sum.x/ndof)/inertia;
        // GALAMOST stores each completed half-kick as a float.
        result[2] = (float)(rate + delta*compressibility);
    }
}
extern "C" __global__ void mtk_first(
    int count, const int* members, float* pos, float* vel, const float* force,
    float half_dt, float damping, float scale, float drift, int scale_all)
{
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= count) return;
    int i = members[t];
    for (int a = 0; a < 3; ++a) {
        float v = vel[4*i+a] + half_dt * (force[3*i+a] / vel[4*i+3]);
        v *= damping;
        float x = pos[4*i+a];
        if (!scale_all) x *= scale;
        pos[4*i+a] = x + drift*v;
        vel[4*i+a] = v;
    }
}
extern "C" __global__ void mtk_second(
    int count, const int* members, float* vel, const float* force,
    float half_dt, float damping)
{
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= count) return;
    int i = members[t];
    for (int a = 0; a < 3; ++a)
        vel[4*i+a] = damping*vel[4*i+a] + half_dt*(force[3*i+a]/vel[4*i+3]);
}
extern "C" __global__ void mtk_scale(int count, float* pos, float scale)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < count)
        for (int a = 0; a < 3; ++a) pos[4*i+a] *= scale;
}
extern "C" __global__ void mtk_wrap(
    int count, float* pos, int* image, const float* box)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    for (int a = 0; a < 3; ++a) {
        float x = pos[4*i+a], length = box[a];
        int shift = (int)floorf(x/length + 0.5f);
        x -= shift*length;
        // Correct roundoff at a boundary, including crossings of many cells.
        if (x >= 0.5f*length) { x -= length; ++shift; }
        if (x < -0.5f*length) { x += length; --shift; }
        pos[4*i+a] = x;
        image[3*i+a] += shift;
    }
}
'''


def _positive(value, name):
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise ValueError(name + ' must be finite and positive')
    return value


def _target(value, timestep, name, positive=False):
    if callable(value):
        value = value(timestep)
    elif hasattr(value, 'getValue'):
        value = value.getValue(timestep)
    value = float(value)
    if not math.isfinite(value) or (positive and value <= 0):
        raise ValueError(name + ' target must be finite' + (' and positive' if positive else ''))
    return value


class mtk:
    """Implementation behind integration.NPTMTK / integration.npt."""

    def __init__(self, info, ci, ci_all, temperature, pressure, tau, tauP):
        if info.dimension != 3 or len(info.box) != 3:
            raise NotImplementedError('NPTMTK requires a 3-D orthorhombic box')
        self.info, self.ci, self.ci_all = info, ci, ci_all
        if ci.info is not info or ci_all.info is not info:
            raise ValueError('NPTMTK thermodynamic groups must belong to this snapshot')
        if ci_all.ps.nme != info.npa:
            raise ValueError('NPTMTK pressure must be computed over all particles')
        if ci.ps.nme < 2 or ci.ps.nfreedom <= 0 or ci_all.ps.nfreedom <= 0:
            raise ValueError('NPTMTK requires a nonempty group with positive degrees of freedom')
        self.cu = info.cu
        self.cp = import_cupy('NPTMTK')
        if not bool(self.cp.all(self.cp.isfinite(self.cu.d_vel[:, 3]) & (self.cu.d_vel[:, 3] > 0))):
            raise ValueError('NPTMTK requires finite positive particle masses')
        if not np.all(np.isfinite(info.box) & (info.box > 0)):
            raise ValueError('NPTMTK requires finite positive box lengths')
        self.tau, self.tauP = _positive(tau, 'tau'), _positive(tauP, 'tauP')
        self.setT(temperature)
        self.setP(pressure)
        self._state = np.zeros(5, dtype=np.float32)  # eta, xi, nu_x, nu_y, nu_z
        self._device_rate_pending = False
        self._state_exposed = False
        self._run_end = None
        self.compressibility = 1.0
        self.nph = False
        self.rescale_all = False  # GALAMOST's default: only the integration group
        self._module = None
        self._pending = False
        self._velocity_scale = None

    def setT(self, value):
        _target(value, self.info.timestep, 'temperature', True)
        self.temperature = value

    def setP(self, value):
        _target(value, self.info.timestep, 'pressure')
        self.pressure = value

    def setTau(self, value):
        self.tau = _positive(value, 'tau')

    def setTauP(self, value):
        self.tauP = _positive(value, 'tauP')

    def setNPH(self, enabled):
        self.nph = bool(enabled)

    def setPartialScale(self, partial_scale):
        self.rescale_all = not bool(partial_scale)

    def setCompressibility(self, cx, cy=None, cz=None):
        values = np.array([cx, cx if cy is None else cy, cx if cz is None else cz], dtype=float)
        if not np.all(np.isfinite(values) & (values >= 0)):
            raise ValueError('compressibility multipliers must be finite and nonnegative')
        if not np.all(values == values[0]):
            raise NotImplementedError('Unequal compressibility needs a pressure tensor; only isotropic NPTMTK is supported')
        self.compressibility = float(values[0])

    def setSemiisotropic(self, *args):
        raise NotImplementedError('Semiisotropic NPTMTK needs full force virial tensors, currently unavailable')

    def setAnisotropic(self, *args):
        raise NotImplementedError('Anisotropic NPTMTK needs full force virial tensors, currently unavailable')

    @property
    def state(self):
        # An external consumer may retain and mutate the original NumPy array.
        self._sync_state()
        self._state_exposed = True
        return self._state

    @state.setter
    def state(self, values):
        self.setState(values)

    def _sync_state(self):
        if self._device_rate_pending:
            self._read_thermo()

    def prepare_run(self, end):
        self._run_end = end

    def getState(self):
        if self._pending:
            raise RuntimeError('Read NPTMTK state only between completed integration steps')
        self._sync_state()
        return self._state.tolist()

    def setState(self, values):
        if self._pending:
            raise RuntimeError('Restore NPTMTK state only between completed integration steps')
        values = np.asarray(values, dtype=np.float32)
        if values.shape != (5,) or not np.all(np.isfinite(values)):
            raise ValueError('NPTMTK state must contain five finite values: eta, xi, nu_x, nu_y, nu_z')
        if not np.all(values[2:] == values[2]):
            raise ValueError('Isotropic NPTMTK requires nu_x = nu_y = nu_z')
        self._sync_state()
        self._state[:] = values

    def validate_application(self, integrations):
        if len(integrations) != 1:
            raise ValueError('NPTMTK must be the only integrator in this application')

    def register(self, timestep):
        self.info.compute_properties['temperature'] = True
        self.info.compute_properties['pressure'] = True

    def _ensure(self):
        if self._module is None:
            self._module = self.cp.RawModule(code=_SOURCE)
            self._first = self._module.get_function('mtk_first')
            self._second = self._module.get_function('mtk_second')
            self._scale = self._module.get_function('mtk_scale')
            self._wrap = self._module.get_function('mtk_wrap')

            self._partials_kernel = self._module.get_function('mtk_partial_sums')
            self._finish_kernel = self._module.get_function('mtk_finish_sums')
            self._partials = self.cp.empty((min(256, (self.info.npa+255)//256), 2), dtype=self.cp.float64)
            self._thermo = self.cp.zeros(3, dtype=self.cp.float64)

    def _partial_sums(self, ps):
        # Re-read both particle arrays at the actual half-step, including after
        # sorting, user hooks, or zero-momentum correction between steps.
        blocks = min(len(self._partials), (ps.nme+255)//256)
        self._partials_kernel((blocks,), (256,), (np.int32(ps.nme), ps.d_member,
                              self.cu.d_vel, self.cu.d_virial_potential, self._partials))
        return blocks

    def _finish_sums(self, blocks, kick, parameters):
        self._finish_kernel((1,), (256,), (np.int32(blocks), self._partials, self._thermo,
                            np.int32(kick), np.int32(self._device_rate_pending),
                            np.float64(self._state[2]), *parameters))

    def _read_thermo(self):
        ke2, virial, rate = self._thermo.get()
        if not math.isfinite(ke2) or not math.isfinite(virial):
            raise RuntimeError('NPTMTK encountered nonfinite kinetic energy or virial')
        if not math.isfinite(rate):
            raise RuntimeError('NPTMTK barostat overflow; check timestep, tauP and initial state')
        if self._device_rate_pending:
            self._state[2:] = rate
            self._device_rate_pending = False
        return float(ke2), float(virial)

    def _sums(self, ps):
        self._ensure()
        self._finish_sums(self._partial_sums(ps), False, (0., 0., 1., 0., 1., 0.))
        return self._read_thermo()

    def _barostat(self, timestep, dt):
        blocks = self._partial_sums(self.ci_all.ps)
        ndof = float(self.ci_all.ps.nfreedom)
        if ndof <= 0:
            raise ValueError('NPTMTK degrees of freedom must remain positive')
        temperature = _target(self.temperature, timestep, 'temperature', True)
        pressure = _target(self.pressure, timestep, 'pressure')
        volume = math.prod(float(x) for x in self.info.box)
        inertia = (ndof+3.0)/3.0 * temperature * self.tauP**2
        self._finish_sums(blocks, True, (volume, pressure, ndof, 0.5*dt, inertia, self.compressibility))
        self._device_rate_pending = True
        return temperature, ndof

    def firststep(self, timestep):
        if self._pending:
            raise RuntimeError('NPTMTK firststep called without completing secondstep')
        self._ensure()
        dt = _positive(self.info.dt, 'dt')
        temperature, ndof = self._barostat(timestep, dt)
        ke2, _ = self._read_thermo()
        nu = float(self._state[2])
        half = 0.5*nu*dt
        # GALAMOST uses the sixth-order-in-x^2 expansion of sinh(x)/x.
        sinhc = sum(half**(2*k)/math.factorial(2*k+1) for k in range(6))
        scale = np.float32(math.exp(nu*dt))
        drift = np.float32(dt*math.exp(half)*sinhc)
        self._velocity_scale = np.float32(math.exp(-half))
        mtk_correction = 3.0*nu/ndof
        damping = np.float32(math.exp(-0.5*dt*(float(self._state[1])+mtk_correction)))*self._velocity_scale
        box = self.info.box*scale
        if not np.all(np.isfinite(box) & (box > 0)) or not np.isfinite(drift+damping):
            raise RuntimeError('NPTMTK box/propagator overflow; check timestep and relaxation times')
        self.info.box[:] = box
        self.cu.d_box.set(self.info.box)
        self.info.variant['box'] = True
        self._pending = True
        self._dt, self._mtk = dt, mtk_correction
        if self.rescale_all:
            self._scale(((self.info.npa+255)//256,), (256,),
                        (np.int32(self.info.npa), self.cu.dev('pos'), scale))
        n = self.ci.ps.nme
        self._first(((n+255)//256,), (256,),
                    (np.int32(n), self.ci.ps.d_member, self.cu.dev('pos'), self.cu.dev('vel'),
                     self.cu.dev('force'), np.float32(dt/2), damping, scale, drift, np.int32(self.rescale_all)))
        self._wrap(((self.info.npa+255)//256,), (256,),
                   (np.int32(self.info.npa), self.cu.dev('pos'), self.cu.dev('image'), self.cu.dev('box')))
        if not self.nph:
            # Native NPTMTK reuses the pre-step thermo when both arguments are
            # the SAME ComputeInfo (as in gala_NPT.py). A separate group thermo
            # is first evaluated after the first velocity update instead.
            group_ke2 = ke2 if self.ci is self.ci_all else self._sums(self.ci.ps)[0]
            group_dof = float(self.ci.ps.nfreedom)
            half_delta = 0.5*dt/self.tau**2*(group_ke2/group_dof/temperature-1.0)
            midpoint = float(self._state[1]) + half_delta
            self._state[0] += midpoint*dt
            self._state[1] = midpoint + half_delta
        # External thermo dumps must see the final velocity state, not a value
        # cached before the integrator updated the box or velocities.
        for ci in self.info.comp_info:
            ci.last_ts = None

    def secondstep(self, timestep):
        if not self._pending:
            raise RuntimeError('NPTMTK secondstep requires firststep')
        dt = self._dt
        n = self.ci.ps.nme
        damping = np.float32(math.exp(-0.5*dt*(float(self._state[1])+self._mtk)))*self._velocity_scale
        self._second(((n+255)//256,), (256,),
                     (np.int32(n), self.ci.ps.d_member, self.cu.dev('vel'), self.cu.dev('force'),
                      np.float32(dt/2), damping))
        self._barostat(timestep+1, dt)
        # The next firststep consumes this rate on the same CUDA stream.
        # Publish it to the host at run boundaries or for a live state view.
        if self._state_exposed or self._run_end is None or timestep >= self._run_end:
            self._sync_state()
            if timestep == self._run_end:
                self._run_end = None
        self._pending = False
        for ci in self.info.comp_info:
            ci.last_ts = None

    # Box-dependent neighbor-list geometry and FFT influence functions require
    # eager host updates; never replay a graph captured for an old box.
    graph_name = 'npt_mtk'

    def graph_ready(self):
        return False

    def graph_unready_reason(self):
        return 'npt_mtk_changing_box_requires_eager_execution'
