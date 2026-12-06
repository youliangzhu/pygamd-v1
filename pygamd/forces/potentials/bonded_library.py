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

Built-in CuPy RawKernel bonded potential descriptors.'''

from pygamd.forces.potentials.base import _device_potential


_BOND_HARMONIC_RAW_CODE = r'''
__device__ __forceinline__ void %(name)s(float rsq, const float* param, float* fp)
{
    float k = param[0];
    float r0 = param[1];
    float r = sqrtf(rsq);
    if (r < 1e-6f) return;
    float dr = r0 - r;
    fp[0] = k * (r0 / r - 1.0f);
    fp[1] = 0.5f * k * dr * dr;
}
'''


_ANGLE_HARMONIC_RAW_CODE = r'''
__device__ __forceinline__ void %(name)s(float cos_abc, float sin_abc,
        const float* param, float* fp)
{
    float k = param[0];
    float t0 = param[1];
    float dth = acosf(cos_abc) - t0;
    float f = k * dth;
    fp[0] = f;
    fp[1] = 0.5f * f * dth;
}
'''


_ANGLE_HARMONIC_COS_RAW_CODE = r'''
__device__ __forceinline__ void %(name)s(float cos_abc, float sin_abc,
        const float* param, float* fp)
{
    float k = param[0];
    float t0 = param[1];
    float dc = cos_abc - t0;
    float dth = -sin_abc * dc;
    float f = k * dth;
    fp[0] = f;
    fp[1] = 0.5f * k * dc * dc;
}
'''


_DIHEDRAL_PERIODIC_RAW_CODE = r'''
__device__ __forceinline__ void %(name)s(float cos_abcd, float sin_abcd,
        const float* param, float* fp)
{
    float k = param[0];
    float cos_phi0 = param[1];
    float sin_phi0 = param[2];
    float cos_factor = param[3];
    float f = cos_factor * (-sin_abcd * cos_phi0 + cos_abcd * sin_phi0);
    float p = 1.0f + cos_factor * (cos_abcd * cos_phi0 + sin_abcd * sin_phi0);
    fp[0] = -k * f;
    fp[1] = k * p;
}
'''


_DIHEDRAL_HARMONIC_RAW_CODE = r'''
__device__ __forceinline__ void %(name)s(float cos_abcd, float sin_abcd,
        const float* param, float* fp)
{
    float term = param[5];
    if (term < 0.5f)
    {
        float k = param[0];
        float cos_phi0 = param[2];
        float sin_phi0 = param[3];
        float cos_factor = param[4];
        float f = cos_factor * (-sin_abcd * cos_phi0 + cos_abcd * sin_phi0);
        float p = 1.0f + cos_factor * (cos_abcd * cos_phi0 + sin_abcd * sin_phi0);
        fp[0] = -k * f;
        fp[1] = k * p;
    }
    else
    {
        float k = param[0];
        float t0 = param[1];
        float dth = acosf(cos_abcd) - t0;
        float f = k * dth;
        fp[0] = f;
        fp[1] = 0.5f * f * dth;
    }
}
'''


_DIHEDRAL_AMBER_COSINE_RAW_CODE = r'''
__device__ __forceinline__ void %(name)s(float cos_abcd, float sin_abcd,
        const float* param, float* fp)
{
    // Layout: c1..c4, t1..t4 (degrees), proper=0 / improper=1.
    // The shared geometry kernel expects -dU/dphi for proper, but dU/dtheta
    // for improper (it applies -1/sin(theta) in its improper branch).
    if (param[8] < 0.5f)
    {
        float phi = atan2f(sin_abcd, cos_abcd);
        float torque = 0.0f, energy = 0.0f;
        #pragma unroll
        for (int n = 1; n <= 4; ++n)
        {
            float phase = n * phi - param[n + 3] * 0.017453292519943295f;
            torque += n * param[n - 1] * sinf(phase);
            energy += param[n - 1] * (1.0f + cosf(phase));
        }
        fp[0] = torque;
        fp[1] = energy;
    }
    else
    {
        // GALAMOST Amber improper uses ONLY c2 and t2, and theta in [0, pi].
        float phase = 2.0f * acosf(cos_abcd) - param[5] * 0.017453292519943295f;
        fp[0] = -2.0f * param[1] * sinf(phase);
        fp[1] = param[1] * (1.0f + cosf(phase));
    }
}

// The improper geometry branch uses this overload. Retain precision before
// acos: near +/-1, a float32 cosine can erase a small out-of-plane angle.
// Parameters and accumulated force/energy stay in the engine's float32 ABI.
__device__ __forceinline__ void %(name)s(double cos_abcd, double sin_abcd,
        const float* param, float* fp)
{
    double phase = 2.0 * acos(cos_abcd) - (double)param[5] * 0.017453292519943295;
    fp[0] = (float)(-2.0 * param[1] * sin(phase));
    fp[1] = (float)(param[1] * (1.0 + cos(phase)));
}
'''


_DIHEDRAL_OPLS_COSINE_RAW_CODE = r'''
__device__ __forceinline__ void %(name)s(float cos_abcd, float sin_abcd,
        const float* param, float* fp)
{
    // GALAMOST coefficients are already scaled: no additional factor 1/2.
    // A common angular shift is applied BEFORE multiplying by harmonic order.
    float theta = atan2f(sin_abcd, cos_abcd) - param[5];
    fp[0] = param[1]*sinf(theta) - 2.0f*param[2]*sinf(2.0f*theta)
          + 3.0f*param[3]*sinf(3.0f*theta) - 4.0f*param[4]*sinf(4.0f*theta);
    fp[1] = param[0] + param[1]*(1.0f + cosf(theta))
          + param[2]*(1.0f - cosf(2.0f*theta))
          + param[3]*(1.0f + cosf(3.0f*theta))
          + param[4]*(1.0f - cosf(4.0f*theta));
}
'''


def dihedral_opls_cosine_raw(name="dihedral_opls_cosine", fast_math=False):
	"""GALAMOST OPLS cosine; [C0,C1,C2,C3,C4,t0_deg], proper only.

	U = C0 + C1*(1+cos(theta)) + C2*(1-cos(2*theta))
	       + C3*(1+cos(3*theta)) + C4*(1-cos(4*theta)), theta=phi-t0.
	F5 file coefficients V1..V4 must be converted to C1..C4=V1..V4/2.
	"""
	return _device_potential("dihedral_raw", name,
	                         _DIHEDRAL_OPLS_COSINE_RAW_CODE % {"name": name},
	                         nparams=6, fast_math=fast_math,
	                         param_style="dihedral_opls_cosine", proper_only=True,
	                         device_nparams=7)


def dihedral_amber_cosine_raw(name="dihedral_amber_cosine", fast_math=False):
	"""GALAMOST DihedralForceAmberCosine energy and angular derivatives.

	setParams: [c1,c2,c3,c4,t1,t2,t3,t4], phases in degrees.
	Proper: sum(c_n*(1+cos(n*phi-t_n))), n=1..4 (no factor 1/2).
	Improper: c2*(1+cos(2*theta-t2)), theta=acos(cos_phi).
	"""
	return _device_potential("dihedral_raw", name,
	                         _DIHEDRAL_AMBER_COSINE_RAW_CODE % {"name": name},
	                         nparams=8, fast_math=fast_math,
	                         param_style="dihedral_amber_cosine", device_nparams=9)


def bond_harmonic_raw(name="bond_harmonic", fast_math=False):
	"""Harmonic bond: U = 0.5*k*(r-r0)^2, setParams [k, r0]."""
	return _device_potential("bond_raw", name,
	                         _BOND_HARMONIC_RAW_CODE % {"name": name},
	                         nparams=2, fast_math=fast_math,
	                         param_style="bond_harmonic")


def angle_harmonic_raw(name="angle_harmonic", fast_math=False):
	"""Harmonic angle: U = 0.5*k*(theta-theta0)^2.

	setParams order: [k, theta0_deg].
	"""
	return _device_potential("angle_raw", name,
	                         _ANGLE_HARMONIC_RAW_CODE % {"name": name},
	                         nparams=2, fast_math=fast_math,
	                         param_style="angle_harmonic")


def angle_harmonic_cos_raw(name="angle_harmonic_cos", fast_math=False):
	"""Cosine-space harmonic angle.

	setParams order: [k, theta0_deg]; theta0 is converted to cos(theta0).
	"""
	return _device_potential("angle_raw", name,
	                         _ANGLE_HARMONIC_COS_RAW_CODE % {"name": name},
	                         nparams=2, fast_math=fast_math,
	                         param_style="angle_harmonic_cos")


def dihedral_periodic_raw(name="dihedral_periodic", fast_math=False):
	"""Proper periodic dihedral: U = k*(1 - cos(phi - phi0)).

	setParams order: [k, phi0_deg], term="proper".
	"""
	return _device_potential("dihedral_raw", name,
	                         _DIHEDRAL_PERIODIC_RAW_CODE % {"name": name},
	                         nparams=2, fast_math=fast_math,
	                         param_style="dihedral_periodic",
	                         proper_only=True, device_nparams=5)


def dihedral_harmonic_raw(name="dihedral_harmonic", fast_math=False):
	"""Legacy pygamd-numba harmonic dihedral.

	setParams order: [k, t0_deg]; supports term="proper" and term="improper".
	"""
	return _device_potential("dihedral_raw", name,
	                         _DIHEDRAL_HARMONIC_RAW_CODE % {"name": name},
	                         nparams=2, fast_math=fast_math,
	                         param_style="dihedral_harmonic",
	                         device_nparams=6)


def get_bond_builtin(name):
	if name == "harmonic":
		return bond_harmonic_raw()
	raise RuntimeError("Unknown CuPy bond potential %r." % (name,))


def get_angle_builtin(name):
	if name == "harmonic":
		return angle_harmonic_raw()
	if name == "harmonic_cos":
		return angle_harmonic_cos_raw()
	raise RuntimeError("Unknown CuPy angle potential %r." % (name,))


def get_dihedral_builtin(name):
	if name == "opls_cosine":
		return dihedral_opls_cosine_raw()
	if name == "amber_cosine":
		return dihedral_amber_cosine_raw()
	if name == "periodic":
		return dihedral_periodic_raw()
	if name == "harmonic":
		return dihedral_harmonic_raw()
	raise RuntimeError("Unknown CuPy dihedral potential %r." % (name,))

