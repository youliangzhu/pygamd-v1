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


class zero_momentum:
    """Match GALAMOST's equal momentum correction per positive-mass particle."""
    name, subname = 'tinker', 'zero_momentum'

    def __init__(self, info, period):
        self.info, self.period, self.data = info, int(period), self
        if self.period <= 0:
            raise ValueError('ZeroMomentum period must be positive')

    def compute(self, timestep):
        if timestep % self.period:
            return
        import cupy as cp
        vel = self.info.d_vel
        mass = vel[:, 3].astype(cp.float64)
        momentum = cp.sum(mass[:, None]*vel[:, :3], axis=0)
        correction = (momentum[None, :]/(self.info.npa*mass[:, None])).astype(cp.float32)
        vel[:, :3] -= correction
        for ci in self.info.comp_info:
            ci.last_ts = None
