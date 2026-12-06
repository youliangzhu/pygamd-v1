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


CuPy context / lazy-import helpers (MVP-1 device-data bridge).

cupy is imported ONLY here, lazily, on first real use.  `import pygamd` and even
`import pygamd.backend.cupy` never trigger a cupy import, so legacy environments
without cupy keep working.
'''

# cached cupy module handle: None = not tried yet, False = absent, else module
_CP = None


def import_cupy(purpose=None):
    '''Return the cupy module, importing it lazily on first call.

    Raises a clear, actionable RuntimeError (optionally prefixed with `purpose`,
    e.g. "RawKernel pair potential") if cupy is unavailable.  The result is
    cached so repeated calls are cheap.
    '''
    global _CP
    if _CP is not None and _CP is not False:
        return _CP
    try:
        import cupy as cp
    except Exception as e:
        _CP = False
        msg = "requires cupy. Please install cupy-cudaXX matching your CUDA version."
        if purpose:
            msg = "%s %s" % (purpose, msg)
        raise RuntimeError(msg) from e
    _CP = cp
    return cp


def have_cupy():
    '''True if cupy can be imported (does not raise).  For optional code paths.'''
    global _CP
    if _CP is False:
        return False
    if _CP is not None:
        return True
    try:
        import cupy as cp  # noqa: F401
        _CP = cp
        return True
    except Exception:
        _CP = False
        return False


def get_device_id():
    '''Current CuPy CUDA device id (the visible device, i.e. cuda:0 under
    CUDA_VISIBLE_DEVICES).  Lazily imports cupy.'''
    cp = import_cupy("CuPy device query")
    try:
        return int(cp.cuda.runtime.getDevice())
    except Exception:
        return int(cp.cuda.Device().id)


def device(device_id=None):
    '''Return a cupy.cuda.Device context manager (current device if None).'''
    cp = import_cupy("CuPy device context")
    return cp.cuda.Device() if device_id is None else cp.cuda.Device(int(device_id))
