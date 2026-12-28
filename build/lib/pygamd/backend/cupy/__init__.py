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


pygamd CuPy device-data bridge (MVP-1).

Lightweight, lazily-imported helpers that centralize CuPy <-> device-array
conversion for the RawKernel paths (RawPair / RawNVT).  Importing this package
does NOT import cupy; cupy is only touched on first real use.

Public helpers:
    import_cupy(purpose=None)   - lazy cupy import with a clear error message
    have_cupy()                 - bool, never raises
    get_device_id()             - current visible CUDA device id
    device(device_id=None)      - cupy.cuda.Device context manager
    as_cupy_array(x, ravel=False) - zero-copy cupy view of a device array
    asnumpy(x)                  - copy to host numpy
    get_array_module(*arrays)   - cupy or numpy module for arrays
'''

from pygamd.backend.cupy.context import import_cupy, have_cupy, get_device_id, device
from pygamd.backend.cupy.array import as_cupy_array, asnumpy, get_array_module
from pygamd.backend.cupy.info import CuInfo

__all__ = [
    "import_cupy", "have_cupy", "get_device_id", "device",
    "as_cupy_array", "asnumpy", "get_array_module",
    "CuInfo",
]
