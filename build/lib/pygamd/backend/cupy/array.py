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


CuPy array bridge (MVP-1).

A single entry point for turning device array-likes into cupy ndarrays, and
back.  It accepts any object exposing __cuda_array_interface__ and returns a
zero-copy cupy view, centralizing array conversion for the CuPy main line
(snapshot CuInfo, RawPair, RawNVT).

`as_cupy_array` is a zero-copy view of an object exposing
__cuda_array_interface__ (Numba device arrays do), so no extra copy is made.
cupy is imported lazily via context.import_cupy.
'''

from pygamd.backend.cupy.context import import_cupy


def as_cupy_array(x, ravel=False):
    '''Return a cupy ndarray viewing `x` (zero-copy for device arrays exposing
    __cuda_array_interface__, e.g. Numba DeviceNDArray or another cupy array).
    If `ravel=True`, return a flattened (1-D) view, matching the common
    RawKernel launch convention.'''
    cp = import_cupy("CuPy array bridge")
    a = cp.asarray(x)
    return a.ravel() if ravel else a


def asnumpy(x):
    '''Copy `x` (cupy / numba device array / array-like) to a host numpy array.'''
    cp = import_cupy("CuPy array bridge")
    return cp.asnumpy(x)


def get_array_module(*arrays):
    '''Return the array module (cupy or numpy) appropriate for `arrays`, like
    cupy.get_array_module.  Lazily imports cupy.'''
    cp = import_cupy("CuPy array bridge")
    return cp.get_array_module(*arrays)
