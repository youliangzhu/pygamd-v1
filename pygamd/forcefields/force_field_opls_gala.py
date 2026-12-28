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

Read GALAMOST .force_field parameters and build native PyGAMD CuPy forces.

Supported PEO terms: explicit LJ pair coefficients, harmonic bonds/angles and
OPLS F5 dihedrals. No GALAMOST/poetry import and no global parameter lists.
Charges supplied to force constructors must be elementary charges; use
read_snapshot(..., charge_units='galamost') for the original PEO XML.
'''
from dataclasses import dataclass
from itertools import combinations_with_replacement
import math
from pathlib import Path
import re
from types import MappingProxyType

COULOMB_CONSTANT = 138.935
DEFAULT_EXCLUSIONS = ('bond', 'angle', 'dihedral')
_COLUMNS = {'pair_params': 5, 'bond_params': 4, 'angle_params': 4, 'dihedral_params': 6}
_FLOAT32_MAX = 3.4028234663852886e38


def _positive(value, name):
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise ValueError(name + ' must be finite and positive')
    return value


def _types(info, kind):
    return tuple(dict.fromkeys(row[0] for row in getattr(info.data, kind, [])))


def read_snapshot(filename, *, charge_units):
    """Load a fresh snapshot; explicitly choose 'galamost' or 'elementary'.

    GALAMOST charges are q_e * sqrt(138.935). Conversion happens only here,
    once per fresh snapshot; building a force field never rescales charges.
    """
    if charge_units not in ('galamost', 'elementary'):
        raise ValueError("charge_units must be 'galamost' or 'elementary'")
    from pygamd import snapshot
    import numpy as np
    info = snapshot.read(str(Path(filename).resolve()))
    if info.charge is not None:
        if not np.all(np.isfinite(info.charge)):
            raise ValueError('Snapshot contains nonfinite charges')
        if charge_units == 'galamost':
            info.charge = np.asarray(info.charge/math.sqrt(COULOMB_CONSTANT), dtype=np.float32)
            info.d_charge.set(info.charge)
            info.data.charge = info.charge.tolist()
    info.forcefield_input_charge_units = charge_units
    info.forcefield_charge_units = 'elementary'
    return info


@dataclass(frozen=True)
class force_set:
    """Named forces in gala_NPT.py order; each is a native PyGAMD wrapper."""
    info: object
    components: object

    def __getitem__(self, name):
        return self.components[name]

    def __iter__(self):
        return iter(self.components.values())

    def add_to(self, app):
        if app.info is not self.info:
            raise ValueError('Forces and application must use the same snapshot')
        if any(force in app.forces for force in self):
            raise ValueError('This force set is already attached to the application')
        for force in self:
            app.add(force)
        return self


class gala_force_field:
    """Validated, reusable PEO/OPLS .force_field parameter table.

    Reads the four <*_params> sections in the supplied PEO input. Pair keys
    are symmetric. Every required pair/topology type needs an explicit
    coefficient: no implicit mixing or missing-parameter defaults.
    Unsupported sections/function codes fail rather than omit forces.
    """

    _columns = _COLUMNS
    _functions = {'bond_params': (1,), 'angle_params': (1,), 'dihedral_params': (5,)}
    _dihedral_potential = 'opls_cosine'

    def _normalize(self, section, numbers, function, fail):
        return numbers

    def __init__(self, filename):
        self.path = Path(filename).resolve()
        tables = {section: {} for section in self._columns}
        functions = {section: {} for section in self._columns}
        section = None
        seen = set()
        for line_number, original in enumerate(self.path.read_text(encoding='utf-8-sig').splitlines(), 1):
            line = re.split(r'[#;]', original, maxsplit=1)[0].strip()
            if not line:
                continue
            def fail(message):
                raise ValueError('%s:%d: %s' % (self.path, line_number, message))
            tag = re.fullmatch(r'<\s*(/?)\s*([A-Za-z_][A-Za-z_0-9]*)\s*>', line)
            if tag:
                closing, name = tag.groups()
                if name not in tables:
                    fail('Unsupported section <'+name+'>')
                if closing:
                    if section != name:
                        fail('Mismatched closing section '+name)
                    section = None
                else:
                    if section is not None or name in seen:
                        fail('Nested or duplicate section '+name)
                    section = name
                    seen.add(name)
                continue
            if section is None:
                fail('Parameter row outside a section')
            row = line.split()
            widths = self._columns[section]
            widths = (widths,) if isinstance(widths, int) else widths
            if len(row) not in widths:
                fail('%s expects column counts %s, got %d' % (section, widths, len(row)))
            numeric_start = 2 if section == 'pair_params' else 1
            numeric_end = len(row) if section == 'pair_params' else len(row)-1
            try:
                numbers = tuple(float(x) for x in row[numeric_start:numeric_end])
                function = None if section == 'pair_params' else int(row[-1])
            except ValueError:
                fail('Invalid numeric parameter or integer function code')
            if not all(math.isfinite(x) and abs(x) <= _FLOAT32_MAX for x in numbers):
                fail('Parameters must be finite and representable as float32')
            if function is not None:
                expected = self._functions[section]
                if function not in expected:
                    fail('%s only supports function codes %s, got %d' % (section, expected, function))
            if section == 'pair_params' and (numbers[0] < 0 or numbers[1] < 0):
                fail('LJ epsilon and sigma must be nonnegative')
            if section == 'bond_params' and (numbers[0] < 0 or numbers[1] <= 0):
                fail('Bond k must be nonnegative and equilibrium length positive')
            if section == 'angle_params' and (numbers[0] < 0 or not 0 <= numbers[1] <= 180):
                fail('Angle k must be nonnegative and equilibrium angle in [0,180] degrees')
            key = tuple(sorted(row[:2])) if section == 'pair_params' else row[0]
            if key in tables[section]:
                fail('Duplicate definition of %s in %s' % (key, section))
            tables[section][key] = self._normalize(section, numbers, function, fail)
            functions[section][key] = function
        if section is not None:
            raise ValueError('%s: unclosed section <%s>' % (self.path, section))
        self.parameter_functions = MappingProxyType({k: MappingProxyType(v) for k, v in functions.items()})
        self.pair_params = MappingProxyType(tables['pair_params'])
        self.bond_params = MappingProxyType(tables['bond_params'])
        self.angle_params = MappingProxyType(tables['angle_params'])
        self.dihedral_params = MappingProxyType(tables['dihedral_params'])

    @property
    def counts(self):
        return {name: len(getattr(self, name+'_params')) for name in ('pair', 'bond', 'angle', 'dihedral')}

    def validate(self, info):
        missing = []
        for a, b in combinations_with_replacement(info.typemap, 2):
            if tuple(sorted((a, b))) not in self.pair_params:
                missing.append('pair '+a+'/'+b)
        for kind in ('bond', 'angle', 'dihedral'):
            table = getattr(self, kind+'_params')
            missing.extend(kind+' '+name for name in _types(info, kind) if name not in table)
        if missing:
            raise ValueError('%s: missing parameters: %s' % (self.path, ', '.join(missing)))
        return self

    def build(self, info, *, rcut, kappa, grid=None, mesh_spacing=.15,
              epsilonr=1., exclusion=DEFAULT_EXCLUSIONS, pair14=(2., 2.), energy_shift=True,
              coulomb_shift=False, r_switch=None):
        """Construct LJ/Ewald, PPPM, harmonic, OPLS and explicit 1–4 terms.

        pair14 is (vdw_divisor, coulomb_divisor), or a dictionary mapping each
        pair type to two divisors. Existing PPPM includes self energy and mesh
        virial. No charge conversion occurs; attach forces with add_to().
        energy_shift affects ordinary LJ only; explicit 1-4 LJ is unshifted
        unless enabled on the returned pair14 force with set_energy_shift(True).
        r_switch takes precedence over the LJ shift. coulomb_shift affects erfc energy only.
        """
        self.validate(info)
        rcut = _positive(rcut, 'rcut')
        kappa = _positive(kappa, 'kappa')
        epsilonr = _positive(epsilonr, 'epsilonr')
        mesh_spacing = _positive(mesh_spacing, 'mesh_spacing')
        if grid is not None:
            grid = tuple(grid)
            if len(grid) != 3 or any(not isinstance(x, int) or isinstance(x, bool) or x < 4 for x in grid):
                raise ValueError('grid must contain three integers >= 4')
        if getattr(info, 'd_charge', None) is None:
            raise ValueError('LJ/Ewald and explicit Coulomb forces require snapshot charges')
        pair_types = _types(info, 'pair')
        if isinstance(pair14, dict):
            if set(pair14) != set(pair_types):
                raise ValueError('pair14 dictionary must specify exactly these types: '+str(pair_types))
            raw_scales = pair14
        else:
            pair14 = self._divisors(pair14)
            raw_scales = {name: pair14 for name in pair_types}
        scales = {name: self._divisors(values) for name, values in raw_scales.items()}
        from pygamd import force
        real = LJ_Ewald_force(info, self, rcut=rcut, kappa=kappa, epsilonr=epsilonr,
                            exclusion=exclusion, energy_shift=energy_shift,
                            coulomb_shift=coulomb_shift, r_switch=r_switch)
        reciprocal = force.pppm(info, grid=grid, mesh_spacing=mesh_spacing,
                                kappa=kappa, rcut=rcut, epsilonr=epsilonr, exclusion=exclusion)
        components = dict(real=real, reciprocal=reciprocal)
        if _types(info, 'bond'):
            components['bond'] = bond_force_harmonic(info, self)
        if _types(info, 'angle'):
            components['angle'] = angle_force_harmonic(info, self)
        if _types(info, 'dihedral'):
            components['dihedral'] = _bonded(info, self, 'dihedral', self._dihedral_potential)
        if pair_types:
            pair = force.lj_coulomb_pair(info, nonbonded=real)
            for name, values in scales.items():
                pair.set_divided_factor_VDWELEC(name, *values)
            components['pair14'] = pair
        return force_set(info, MappingProxyType(components))

    @staticmethod
    def _divisors(values):
        try:
            values = tuple(values)
        except TypeError as exc:
            raise ValueError('pair14 requires two positive divisors') from exc
        if len(values) != 2:
            raise ValueError('pair14 requires two positive divisors')
        return tuple(_positive(x, '1-4 divisor') for x in values)

    def add_to(self, app, **kwargs):
        return self.build(app.info, **kwargs).add_to(app)


def _field(filename):
    return filename if isinstance(filename, gala_force_field) else gala_force_field(filename)


def LJ_Ewald_force(info, filename, *, rcut, kappa, epsilonr=1.,
                 exclusion=DEFAULT_EXCLUSIONS, energy_shift=False,
                 coulomb_shift=False, r_switch=None):
    """Real-space LJ + erfc. A common r_switch enables a quintic LJ potential switch."""
    field = _field(filename)
    rcut, kappa, epsilonr = (_positive(v, n) for v, n in [(rcut, 'rcut'), (kappa, 'kappa'), (epsilonr, 'epsilonr')])
    selected = []
    for a, b in combinations_with_replacement(info.typemap, 2):
        key = tuple(sorted((a, b)))
        if key not in field.pair_params:
            raise ValueError('Missing nonbonded parameters for '+str(key))
        selected.append((a, b, field.pair_params[key]))
    return _ewald_pairs(info, selected, rcut, kappa, epsilonr, exclusion,
                        energy_shift, coulomb_shift, r_switch)


def _ewald_pairs(info, selected, rcut, kappa, epsilonr, exclusion, energy_shift, coulomb_shift, r_switch):
    from pygamd import force
    result = force.nonbonded_c(info, rcut, 'lj_coulomb_erfc', exclusion=exclusion)
    for a, b, values in selected:
        params = [*values, epsilonr, rcut, kappa]
        if r_switch is not None:
            params.append(r_switch)
        result.setParams(a, b, params)
    result.setEnergy_shift(energy_shift)
    result.setCoulombShift(coulomb_shift)
    return result


def _bonded(info, filename, kind, potential):
    from pygamd import force
    field = _field(filename)
    table = getattr(field, kind+'_params')
    names = _types(info, kind)
    missing = [name for name in names if name not in table]
    if missing:
        raise ValueError('Missing '+kind+' parameters: '+', '.join(missing))
    result = getattr(force, kind)(info, potential)
    for name in names:
        values = table[name]
        if kind == 'dihedral' and potential == 'opls_cosine':
            # File V1..V4 -> CUDA [C0,C1,C2,C3,C4,phase_deg]. Apply 1/2 once.
            values = [0., *(x/2. for x in values), 0.]
        if kind == 'dihedral':
            term = 'improper' if field.parameter_functions['dihedral_params'][name] == 4 else 'proper'
            result.setParams(name, list(values), term=term)
        else:
            result.setParams(name, list(values))
    return result


def bond_force_harmonic(info, filename):
    return _bonded(info, filename, 'bond', 'harmonic')


def angle_force_harmonic(info, filename):
    return _bonded(info, filename, 'angle', 'harmonic')


def dihedral_force_OPLS_cosine(info, filename):
    return _bonded(info, filename, 'dihedral', 'opls_cosine')

# Compatibility aliases; new scripts use the names above.
GalaForceField = gala_force_field
ForceSet = force_set
LJEwaldForce = LJ_Ewald_force
BondForceHarmonic = bond_force_harmonic
AngleForceHarmonic = angle_force_harmonic
DihedralForceOPLSCosine = dihedral_force_OPLS_cosine
