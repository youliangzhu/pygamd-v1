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

# -----------------------------------------------------------------------------
# CuPy-native MVP public integration entry.
#
# Supported CuPy-native integrators include NVT, NVE, NPTMTK, and BD through
# integrations.nvt / nve / npt / bd. Legacy Numba integrators are not part
# of the eager-graph primary route.
#
# User entries:
#     inn = pygamd.integration.nvt(info=mst, group="all", method="nh",
#                                  tau=0.5, temperature=0.02)
#     inn = pygamd.integration.nve(info=mst, group="all")
#     inn = pygamd.integration.bd(info=mst, group="all", temperature=0.02)
#     app.add(inn)
# -----------------------------------------------------------------------------

from pygamd import integrations
from pygamd import chare
from pygamd.backend.cupy.runtime import DPDGWVV_DEFAULT_LAMBDA


def _comp_info(info, group):
	ci = info.find_comp_info(group)
	if ci is None:
		ci = chare.comp_info(info, group)
		info.comp_info.append(ci)
	return ci


class nvt:
	'''Nose-Hoover NVT (CuPy RawKernel).'''

	def __init__(self, info, group, method, tau, temperature):
		if method != "nh":
			raise RuntimeError("Error: pygamd.integration.nvt only supports method='nh' "
			                   "(CuPy RawKernel Nose-Hoover) in the CuPy-native MVP.")
		self.data = integrations.nvt.nose_hoover(info, _comp_info(info, group), tau, temperature)
		self.name = "integration"
		self.subname = "nvt"

	def setT(self, temperature):
		self.data.setT(temperature)


class nve:
	'''Velocity-Verlet NVE (CuPy RawKernel).'''

	def __init__(self, info, group):
		self.data = integrations.nve.nve(info, _comp_info(info, group))
		self.name = "integration"
		self.subname = "nve"

class npt:
	def __init__(self, info, group, method, tau=0.5, tauP=1.0, temperature=1.0, pressure=1.0, thermo_group=None, thermo_all=None):
		if method != "mtk":
			raise ValueError("integration.npt supports method='mtk'")
		ci = _comp_info(info, group) if thermo_group is None else thermo_group
		all_ci = _comp_info(info, "all") if thermo_all is None else thermo_all
		if ci.group != group:
			raise ValueError("NPTMTK thermo_group must match the integration group")
		self.data = integrations.npt.mtk(info, ci, all_ci, temperature, pressure, tau, tauP)
		self.name, self.subname = "integration", "npt_mtk"
		
	def setT(self, value):
		self.data.setT(value)

	def setP(self, value):
		self.data.setP(value)

	def setTau(self, value):
		self.data.setTau(value)

	def setTauP(self, value):
		self.data.setTauP(value)

class gwvv:
	"""Minimal Groot-Warren DPD velocity-Verlet integrator (CuPy RawKernel).

	This is the recommended public DPDGWVV entry.  Pass the DPD force wrapper so
	its RawDPD backend reads the predictor velocity field d_velo.  No separate legacy DPD integrator alias is exposed.
	"""

	def __init__(self, info, group, dpd_force=None, lambda_gw=DPDGWVV_DEFAULT_LAMBDA):
		self.data = integrations.dpd.gwvv(info, _comp_info(info, group), dpd_force=dpd_force, lambda_gw=lambda_gw)
		self.name = "integration"
		self.subname = "gwvv"

	def attachDPDForce(self, dpd_force):
		self.data.attach_dpd_force(dpd_force)

	def setLambda(self, lambda_gw):
		self.data.setLambda(lambda_gw)


class bd:
	'''Brownian / Langevin dynamics (CuPy RawKernel, Saru RNG).
	Use method='lm' for Leimkuhler-Matthews (BAOAB) Langevin NVT.
	setParams(type, gamma) sets friction in mass/time. temp is k_B T.'''

	def __init__(self, info, group, temp, seed=12345, method="bd"):
		if method not in ("bd", "lm"):
			raise ValueError("integration.bd method must be 'bd' or 'lm'")
		integrator = integrations.bd.langevin_lm if method == "lm" else integrations.bd.bd
		self.data = integrator(info, _comp_info(info, group), temp, seed)
		self.name = "integration"
		self.subname = "bd"

	def setParams(self, typ, gamma):
		self.data.setParams(typ, gamma)

	def setT(self, temperature):
		self.data.setT(temperature)
