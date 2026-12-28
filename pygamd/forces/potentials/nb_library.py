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

Built-in CuPy RawKernel non-bonded potential descriptors.'''

from pygamd.forces.potentials.base import pair_raw, _device_potential


_LJ_RAW_CODE = r'''
__device__ __forceinline__ void %(name)s(float rsq, const float* param, float* fp) {
    float epsilon = param[0];
    float sigma   = param[1];
    float alpha   = param[2];
    float rcut    = param[3];
    if (rsq < rcut * rcut) {
        float sigma2 = sigma * sigma;
        float r2inv  = sigma2 / rsq;
        float r6inv  = r2inv * r2inv * r2inv;
        float f = 4.0f * epsilon * r2inv * r6inv * (12.0f * r6inv - 6.0f * alpha) / sigma2;
        float p = 4.0f * epsilon * r6inv * (r6inv - 1.0f);
        fp[0] = f;
        fp[1] = p;
    }
}
'''


_GEM4_RAW_CODE = r'''
__device__ __forceinline__ void %(name)s(float rsq, const float* param, float* fp) {
    float epsilon = param[0];
    float sigma   = param[1];
    float rcut    = param[3];
    if (rsq < rcut * rcut) {
        float inv_sigma2 = 1.0f / (sigma * sigma);
        float q     = rsq * inv_sigma2;
        float val_p = q * q;
        float val_e = expf(-val_p);
        float f = 0.0f;
        if (rsq > 0.0f) {
            f = epsilon * val_e * val_p * 4.0f / rsq;
        }
        fp[0] = f;
        fp[1] = epsilon * val_e;
    }
}
'''


_LJ_COULOMB_CHARGE_CODE = r'''
__device__ __forceinline__ void %(name)s(float rsq, float qi, float qj,
        const float* param, float* fp)
{
    float lj1 = param[0];
    float lj2 = param[1];
    float coulomb_eff = param[2];
    float rcutsq = param[3];
    if (rsq < rcutsq)
    {
        float r2inv = 1.0f / rsq;
        float rinv = sqrtf(r2inv);
        float r6inv = r2inv * r2inv * r2inv;
        float qiqj = qi * qj;
        fp[0] = r2inv * r6inv * (12.0f * lj1 * r6inv - 6.0f * lj2)
              + coulomb_eff * qiqj * r2inv * rinv;
        fp[1] = r6inv * (lj1 * r6inv - lj2) + coulomb_eff * qiqj * rinv;
    }
}
'''


_LJ_COULOMB_ERFC_CHARGE_CODE = r'''
// Row and tile lists share the LJ switch and the screened Coulomb energy.
__device__ __forceinline__ void %(name)s_eval(float rsq, float qi, float qj,
        const float* param, float* fp, float rc2, float kappa, float coulomb_eff,
        float negative_kappa_sq, float factor, const float4* spline)
{
    if (rsq >= rc2 || rsq <= 0.f) return;
    float rinv = rsqrtf(rsq);
    float r2inv = rinv * rinv;
    float r = rsq * rinv;
    if (param[0] != 0.f)
    {
        float r6inv = r2inv * r2inv * r2inv;
        float repulsion = param[0] * r6inv;
        float lj_force = 6.f * r2inv * r6inv * (2.f * repulsion - param[1]);
        float lj_energy = r6inv * (repulsion - param[1]);
#ifdef PYGAMD_VDW_SWITCH
        if (param[8] > 0.f && rsq > param[9]) {
            float t = fminf(1.f, (r - param[7]) * param[8]);
            float u = 1.f - t;
            float t2 = t*t, u2 = u*u;
            float weight = u*u2 * (1.f + 3.f*t + 6.f*t2);
            // -d(S U)/dr / r includes the derivative of the switch.
            lj_force = weight*lj_force + lj_energy*(30.f*t2*u2*param[8])*rinv;
            lj_energy *= weight;
        }
#endif
#ifdef PYGAMD_LJ_SHIFT
        lj_energy -= param[5];  // zero for switched pairs
#endif
        fp[0] = lj_force;
        fp[1] = lj_energy;
    }
    if (qi != 0.f && qj != 0.f) {
        float qq = coulomb_eff * qi * qj;
        float x = kappa * r;
        float screened, derivative;
        if (spline && x < 8.f) {
            // Differentiate the same cubic Hermite interpolant used for erfc.
            float u = x * 128.f;
            int bin = (int)u;
            float t = u - bin;
            float4 c = spline[bin];
            screened = (((c.w*t+c.z)*t+c.y)*t+c.x)*rinv;
            derivative = -kappa * ((3.f*c.w*t+2.f*c.z)*t+c.y)*128.f;
        } else {
            float gaussian = expf(negative_kappa_sq*rsq);
            screened = gaussian * erfcxf(x) * rinv;
            derivative = factor * gaussian;
        }
        fp[0] += qq * r2inv * (screened + derivative);
#ifdef PYGAMD_COULOMB_SHIFT
        screened -= param[6];
#endif
        fp[1] += qq * screened;
    }
}

__device__ __forceinline__ void %(name)s(float rsq, float qi, float qj,
        const float* param, float* fp)
{
    float kappa = param[3];
    %(name)s_eval(rsq, qi, qj, param, fp, param[4], kappa, param[2],
                  -kappa*kappa, 1.1283791670955126f*kappa, nullptr);
}
'''


_COULOMB_ERFC_CHARGE_CODE = r'''
__device__ __forceinline__ void %(name)s(float rsq, float qi, float qj,
        const float* param, float* fp)
{
    float coulomb_eff = param[0];
    float kappa = param[1];
    float rcutsq = param[2];
    if (rsq < rcutsq && rsq > 0.0f)
    {
        const float inv_sqrt_pi = 0.5641895835477563f;
        float r2inv = 1.0f / rsq;
        float rinv = sqrtf(r2inv);
        float r = rsq * rinv;
        float qiqj = qi * qj;
        float kr = kappa * r;
        float erfc_kr = erfcf(kr);
        float exp_kr2 = expf(-kr * kr);
        fp[0] = coulomb_eff * qiqj *
            (erfc_kr * r2inv * rinv + 2.0f * kappa * inv_sqrt_pi * exp_kr2 * r2inv);
        fp[1] = coulomb_eff * qiqj * erfc_kr * rinv;
    }
}
'''


_LJ_COULOMB_SHIFT_CHARGE_CODE = r'''
__device__ __forceinline__ void %(name)s(float rsq, float qi, float qj,
        const float* param, float* fp)
{
    // LJ: [lj1, lj2, rc^2, A, B, C, rs]; Coulomb: [ke/epsr, rc^2, A, B, C, rs].
    if (rsq >= param[2] && rsq >= param[8]) return;
    float r = sqrtf(rsq);
    float rinv = 1.0f / r;
    float r2inv = rinv * rinv;
    if (rsq < param[2]) {
        float r6inv = r2inv * r2inv * r2inv;
        float dr = fmaxf(r - param[6], 0.0f);
        float dr2 = dr * dr;
        float radial = rinv * r6inv * (12.0f * param[0] * r6inv - 6.0f * param[1]);
        radial += dr2 * (param[3] + param[4] * dr);
        fp[0] += radial * rinv;
        fp[1] += r6inv * (param[0] * r6inv - param[1]) - param[5]
               - dr2 * dr * (param[3] / 3.0f + param[4] * dr / 4.0f);
    }
    if (rsq < param[8]) {
        float q = param[7] * qi * qj;
        float dr = fmaxf(r - param[12], 0.0f);
        float dr2 = dr * dr;
        // Scale the entire shifted Coulomb potential (including A, B, C) by q.
        fp[0] += q * (r2inv + dr2 * (param[9] + param[10] * dr)) * rinv;
        fp[1] += q * (rinv - param[11]
               - dr2 * dr * (param[9] / 3.0f + param[10] * dr / 4.0f));
    }
}
'''


def lj_coulomb_shift(name="lj_coulomb_shift", fast_math=False):
	"""GALAMOST polynomial force-shifted LJ + Coulomb (native charges in e).

	setParams: [epsilon, sigma, alpha, rcut, rshift] for each type pair.
	Also call force.setCoulomb(rcut, rshift, epsilonr) for global electrostatics.
	The two terms have independent cutoffs and smoothing radii.
	"""
	return _device_potential("pair_charge", name,
	                         _LJ_COULOMB_SHIFT_CHARGE_CODE % {"name": name},
	                         nparams=5, fast_math=fast_math,
	                         param_style="lj_coulomb_shift", device_nparams=13)


def lj_raw(name="lj", fast_math=False):
	"""Built-in Lennard-Jones pair potential.

	setParams order: [epsilon, sigma, alpha, rcut].
	"""
	return pair_raw(name=name, code=_LJ_RAW_CODE % {"name": name}, nparams=4,
	                fast_math=fast_math)


def gem4_raw(name="gem4", fast_math=False):
	"""Built-in GEM-4 pair potential.

	setParams order: [epsilon, sigma, n, rcut].  n is fixed to 4 internally;
	param[2] is kept for layout compatibility.
	"""
	return pair_raw(name=name, code=_GEM4_RAW_CODE % {"name": name}, nparams=4,
	                fast_math=fast_math)


def lj_coulomb(name="lj_coulomb", fast_math=False):
	"""Built-in charged LJ + Coulomb pair potential.

	setParams order follows pygamd-numba:
	    [epsilon, sigma, alpha, epsilonr, rcut]
	The RawKernel receives converted device params:
	    [lj1, lj2, 138.935/epsilonr, rcut^2]
	"""
	return _device_potential("pair_charge", name,
	                         _LJ_COULOMB_CHARGE_CODE % {"name": name},
	                         nparams=5, fast_math=fast_math,
	                         param_style="lj_coulomb", device_nparams=4)


def lj_coulomb_erfc(name="lj_coulomb_erfc", fast_math=False):
	"""Built-in charged LJ + Ewald erfc real-space pair potential.

	Use this with pygamd.force.pppm(...) for the reciprocal-space term.
	setParams order:
	    [epsilon, sigma, alpha, epsilonr, rcut, kappa, optional_r_switch]
	The RawKernel receives converted device params:
	    [lj1, lj2, 138.935/epsilonr, kappa, rcut^2]
	"""
	return _device_potential("pair_charge", name,
	                         _LJ_COULOMB_ERFC_CHARGE_CODE % {"name": name},
	                         nparams=6, fast_math=fast_math,
	                         param_style="lj_coulomb_erfc", device_nparams=5)


def coulomb_erfc(name="coulomb_erfc", fast_math=False):
	"""Built-in Ewald erfc real-space Coulomb pair potential.

	setParams order:
	    [epsilonr, rcut, kappa]
	The RawKernel receives converted device params:
	    [138.935/epsilonr, kappa, rcut^2]
	"""
	return _device_potential("pair_charge", name,
	                         _COULOMB_ERFC_CHARGE_CODE % {"name": name},
	                         nparams=3, fast_math=fast_math,
	                         param_style="coulomb_erfc", device_nparams=3)


def get_pair_charge_builtin(name):
	if name == "lj_coulomb_shift":
		return lj_coulomb_shift()
	if name == "lj_coulomb":
		return lj_coulomb()
	if name == "lj_coulomb_erfc":
		return lj_coulomb_erfc()
	if name == "coulomb_erfc":
		return coulomb_erfc()
	raise RuntimeError("Unknown CuPy charged pair potential %r." % (name,))
