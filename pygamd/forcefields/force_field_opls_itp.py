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

GROMACS OPLS parameter ITP -> native CuPy PyGAMD forces.

This reads force-field parameter tables, not molecular .top/.itp topology.
Coordinates, charges, masses and explicit connectivity come from XML/MST.
See README.md for supported directives, units and function selection.
'''
from dataclasses import dataclass
from itertools import combinations_with_replacement
import math
from numbers import Integral
from pathlib import Path
import re
from types import MappingProxyType
import warnings

from ._itp_preprocess import fail, preprocess
from .force_field_opls_gala import force_set, read_snapshot, _positive, _ewald_pairs

__all__ = ['itp_force_field', 'force_set', 'read_snapshot', 'LJ_Ewald_force',
           'bond_force_harmonic', 'angle_force_harmonic', 'dihedral_force_OPLS_cosine']

_FLOAT_MAX = 3.4028234663852886e38
_SECTIONS = ('defaults', 'atomtypes', 'nonbond_params', 'pairtypes',
             'bondtypes', 'angletypes', 'dihedraltypes', 'constrainttypes')
DEFAULT_EXCLUSIONS = ('bond', 'angle', 'dihedral', 'pair')


def _numbers(tokens, source):
    try:
        result = tuple(float(x) for x in tokens)
    except (TypeError, ValueError):
        fail(source, 'Invalid numeric parameter (or undefined macro): '+' '.join(map(str, tokens)))
    if any(not math.isfinite(x) or abs(x) > _FLOAT_MAX for x in result):
        fail(source, 'Parameters must be finite and representable as float32')
    return result


def _integer(token, source):
    if not re.fullmatch(r'[+-]?\d+', str(token)):
        fail(source, 'Expected integer, got '+str(token))
    return int(token)


def _canonical(types):
    types = tuple(types)
    return min(types, types[::-1])


@dataclass(frozen=True)
class itp_defaults:
    nbfunc: int
    combination_rule: int
    gen_pairs: bool
    fudge_lj: float
    fudge_qq: float


@dataclass(frozen=True)
class atom_type:
    bonded_type: str
    mass: float
    charge: float
    v: float
    w: float
    particle_type: str


@dataclass(frozen=True)
class resolved_parameters:
    """Immutable coefficients selected for one snapshot, before GPU allocation."""
    pair_params: object             # (snapshot type, type) -> epsilon,sigma,alpha
    bond_params: object             # topology label -> k,r0
    angle_params: object            # topology label -> k,theta0_deg
    dihedral_params: object         # topology label -> Fourier a0,a1..a6,b1..b6
    pair14_params: tuple            # per explicit pair entry: C6,C12 (already scaled)


class itp_force_field:
    """Reusable OPLS ITP reader with the same build/add_to interface as GalaForceField.

    filename may be a path or ordered paths (e.g. nonbonded and bonded files).
    If no [defaults] is present, supply defaults=(1,3,'yes',0.5,0.5) explicitly.
    Atom-type aliases for bonded parameters are read from [atomtypes].
    type_map optionally maps snapshot atom names to ITP atom names.
    dihedral_functions maps topology labels to GROMACS function numbers;
    alternatively a label suffix _F3/_F5/etc selects the function.
    """

    def __init__(self, filename, *, include_dirs=(), defines=None, defaults=None,
                 type_map=None, dihedral_functions=None):
        paths = (filename,) if isinstance(filename, (str, Path)) else tuple(filename)
        if not paths:
            raise ValueError('At least one ITP parameter file is required')
        self.paths = tuple(Path(p).resolve() for p in paths)
        self.path = self.paths[0]
        self.type_map = MappingProxyType(dict(type_map or {}))
        self.dihedral_functions = MappingProxyType(dict(dihedral_functions or {}))
        self.defaults = None
        tables = {key: {} for key in _SECTIONS if key != 'defaults'}
        sources, last_key, section = {}, None, None
        for source, line in preprocess(self.paths, include_dirs, defines):
            header = re.fullmatch(r'\[\s*(\w+)\s*\]', line)
            if header:
                section = header[1].lower()
                if section not in _SECTIONS:
                    fail(source, 'Unsupported section ['+section+']; supply parameter ITPs, '
                         'with molecular topology/charges already in XML/MST')
                last_key = None
                continue
            if section is None:
                fail(source, 'Parameter row outside a section')
            row = line.split()
            if section == 'defaults':
                if self.defaults is not None:
                    fail(source, 'Duplicate [defaults]')
                self.defaults = self._defaults(row, source)
                continue
            if section == 'atomtypes':
                key, values = self._atom(row, source)
            elif section in ('nonbond_params', 'pairtypes'):
                if len(row) != 5 or _integer(row[2], source) != 1:
                    fail(source, section+' expects: type_i type_j 1 V W')
                key, values = tuple(sorted(row[:2])), _numbers(row[3:], source)
                if min(values) < 0:
                    fail(source, 'Negative LJ parameters are not supported')
            else:
                members = {'bondtypes': 2, 'angletypes': 3, 'dihedraltypes': 4, 'constrainttypes': 2}[section]
                # GROMACS shorthand for proper torsions specifies only the middle types.
                if section == 'dihedraltypes' and len(row) >= 3 and re.fullmatch(r'\d+', row[2]):
                    if row[2] not in ('1', '3', '5', '9'):
                        fail(source, 'Two-type dihedral shorthand supports proper functions 1/3/5/9')
                    row = ['X', row[0], row[1], 'X', *row[2:]]
                if len(row) <= members:
                    fail(source, 'Incomplete '+section+' row')
                function = _integer(row[members], source)
                expected = ({1: 1, 2: 1} if section == 'constrainttypes' else
                            {1: 3, 3: 6, 4: 3, 5: 4, 9: 3} if section == 'dihedraltypes' else {1: 2})
                if function not in expected:
                    fail(source, 'Unsupported '+section+' function '+str(function))
                if len(row) != members+1+expected[function]:
                    fail(source, 'Wrong parameter count for '+section+' function '+str(function))
                values = _numbers(row[members+1:], source)
                if section == 'constrainttypes' and values[0] <= 0:
                    fail(source, 'Constraint length must be positive')
                if section == 'bondtypes' and (values[0] <= 0 or values[1] < 0):
                    fail(source, 'Bond length must be positive and k nonnegative')
                if section == 'angletypes' and (not 0 <= values[0] <= 180 or values[1] < 0):
                    fail(source, 'Angle must be in [0,180] degrees and k nonnegative')
                if section == 'dihedraltypes' and function in (1, 4, 9):
                    multiplicity = _integer(row[-1], source)
                    if not 1 <= multiplicity <= 6:
                        fail(source, 'Periodic multiplicity must be in [1,6]')
                key = (_canonical(row[:members]), function)
                if section == 'dihedraltypes' and function == 9:
                    # Repeated type-9 lines are additive, including equal multiplicities.
                    if key in tables[section]:
                        if last_key != (section, key):
                            fail(source, 'Function 9 terms for one type must be adjacent')
                        tables[section][key] += (values,)
                        continue
                    values = (values,)
            if key in tables[section] and tables[section][key] != values:
                warnings.warn('%s: redefining %s %s (previously %s); last definition wins' %
                              (source, section, key, sources[(section, key)]), UserWarning, stacklevel=2)
            tables[section][key] = values
            sources[(section, key)] = source
            last_key = (section, key)
        supplied = self._defaults(tuple(map(str, defaults)), 'defaults argument') if defaults is not None else None
        if self.defaults is None:
            self.defaults = supplied
        elif supplied is not None and self.defaults != supplied:
            fail(self.path, 'defaults argument conflicts with [defaults]')
        if self.defaults is None:
            fail(self.path, 'Missing [defaults]; include forcefield.itp or pass defaults explicitly')
        if not tables['atomtypes']:
            fail(self.path, 'Missing [atomtypes]')
        for name, table in tables.items():
            setattr(self, name, MappingProxyType(table))
        self.sources = MappingProxyType(sources)
        for name in ('nonbond_params', 'pairtypes'):
            for types in tables[name]:
                if any(t not in self.atomtypes for t in types):
                    fail(sources[(name, types)], 'Unknown atom type in '+name)
        for label, function in self.dihedral_functions.items():
            if isinstance(function, bool) or not isinstance(function, Integral) or function not in (1, 3, 4, 5, 9):
                fail(label, 'dihedral_functions requires function 1,3,4,5 or 9')

    @staticmethod
    def _defaults(row, source):
        if not 2 <= len(row) <= 6:
            fail(source, 'Expected nbfunc comb-rule [gen-pairs fudgeLJ fudgeQQ [N]]')
        nbfunc, rule = (_integer(x, source) for x in row[:2])
        if nbfunc != 1 or rule not in (1, 2, 3):
            fail(source, 'Only Lennard-Jones nbfunc=1 with combination rule 1/2/3 is supported')
        generate = row[2].lower() if len(row) > 2 else 'no'
        if generate not in ('yes', 'no'):
            fail(source, 'gen-pairs must be yes or no')
        lj, qq = _numbers((row[3] if len(row) > 3 else '1', row[4] if len(row) > 4 else '1'), source)
        if min(lj, qq) < 0:
            fail(source, 'fudgeLJ and fudgeQQ must be nonnegative')
        if len(row) == 6 and _numbers(row[5:], source)[0] != 12:
            fail(source, 'Only the 12-6 Lennard-Jones potential is supported')
        return itp_defaults(nbfunc, rule, generate == 'yes', lj, qq)

    @staticmethod
    def _atom(row, source):
        if len(row) not in (6, 7, 8) or row[-3] not in ('A', 'S', 'V', 'D'):
            fail(source, 'Expected name [bond_type] [atomic_number] mass charge ptype V W')
        prefix = row[:-5]
        alias = prefix[0]
        if len(prefix) == 3:
            alias = prefix[1]
            _integer(prefix[2], source)
        elif len(prefix) == 2:
            if re.fullmatch(r'\d+', prefix[1]):
                _integer(prefix[1], source)
            else:
                alias = prefix[1]
        mass, charge, v, w = _numbers([row[-5], row[-4], row[-2], row[-1]], source)
        if mass < 0 or min(v, w) < 0:
            fail(source, 'Mass and LJ parameters must be nonnegative')
        return row[0], atom_type(alias, mass, charge, v, w, row[-3])

    @property
    def counts(self):
        return {name: len(getattr(self, name)) for name in _SECTIONS if name != 'defaults'}

    def _coefficients(self, values):
        v, w = values
        if self.defaults.combination_rule == 1:
            c6, c12 = v, w
        else:
            try:
                c6, c12 = 4*w*v**6, 4*w*v**12
            except OverflowError:
                fail(self.path, 'Converted LJ coefficients exceed float32 range')
        return _numbers((c6, c12), self.path)

    def lj_coefficients(self, a, b, *, special=False):
        """Return C6,C12; special=True includes fudgeLJ exactly once.

        Explicit [pairtypes] overrides generated pairs and is already scaled.
        Generated pair coefficients use the regular LJ table, including
        [nonbond_params], as in GROMACS topio.cpp gen_pairs().
        """
        if a not in self.atomtypes or b not in self.atomtypes:
            fail(self.path, 'Missing atom type '+a+'/'+b)
        key = tuple(sorted((a, b)))
        if special:
            if key in self.pairtypes:
                return self._coefficients(self.pairtypes[key])
            if not self.defaults.gen_pairs:
                fail(self.path, 'Missing [pairtypes] for %s/%s with gen-pairs=no' % (a, b))
            return _numbers(tuple(v*self.defaults.fudge_lj for v in self.lj_coefficients(a, b)), self.path)
        if key in self.nonbond_params:
            return self._coefficients(self.nonbond_params[key])
        ai, aj = self.atomtypes[a], self.atomtypes[b]
        if self.defaults.combination_rule == 2:
            values = (.5*(ai.v+aj.v), math.sqrt(ai.w)*math.sqrt(aj.w))
        else:
            values = (math.sqrt(ai.v)*math.sqrt(aj.v), math.sqrt(ai.w)*math.sqrt(aj.w))
        return self._coefficients(values)

    @staticmethod
    def _lj_native(c6, c12):
        if c12 == 0:
            if c6 != 0:
                raise ValueError('Pure attractive C6 without C12 is unsupported by the native LJ kernel')
            return (0., 0., 1.)
        if c6 == 0:
            return (c12/4., 1., 0.)
        return _numbers((c6*(c6/c12)/4., (c12/c6)**(1./6.), 1.), 'Converted LJ parameters')

    def _match(self, kind, types, label):
        table = getattr(self, kind+'types')
        selected = self.dihedral_functions.get(label) if kind == 'dihedral' else None
        suffix = re.search(r'_F(\d+)$', label)
        if suffix:
            number = int(suffix[1])
            if selected is not None and number != selected:
                fail(label, 'Function suffix conflicts with dihedral_functions')
            selected = number
        if kind != 'dihedral':
            selected = 1 if selected is None else selected
            key = (_canonical(types), selected)
            if key not in table:
                fail(self.path, 'Missing '+kind+' parameters for '+label+' '+str(types))
            r0, k = table[key]
            return (k, r0)
        candidates = []
        for (pattern, function), values in table.items():
            if selected is not None and function != selected:
                continue
            if any(all(p == 'X' or p == t for p, t in zip(pattern, order)) for order in (types, types[::-1])):
                candidates.append((sum(p != 'X' for p in pattern), function, values))
        if not candidates:
            fail(self.path, 'Missing dihedral parameters for '+label+' '+str(types))
        if len({c[1] for c in candidates}) > 1:
            fail(label, 'Ambiguous dihedral function; use suffix _F<number> or dihedral_functions')
        specificity = max(c[0] for c in candidates)
        matches = [c for c in candidates if c[0] == specificity]
        values = {self._fourier(function, value) for _, function, value in matches}
        if len(values) != 1:
            fail(label, 'Ambiguous equally specific dihedral wildcard definitions')
        return values.pop()

    @staticmethod
    def _fourier(function, values):
        coefficients = [0.]*13
        if function == 3:
            # RB polynomial in cos(phi-pi), including its constant energy.
            for power, value in enumerate(values):
                for k in range(power+1):
                    coefficients[abs(power-2*k)] += value*(-1)**power*math.comb(power, k)/2**power
        elif function == 5:
            coefficients[0] = .5*sum(values)
            for n, value in enumerate(values, 1):
                coefficients[n] = .5*value*(-1)**(n+1)
        else:
            terms = values if function == 9 else (values,)
            for phase, amplitude, multiplicity in terms:
                n, phase = int(multiplicity), math.radians(phase)
                coefficients[0] += amplitude
                coefficients[n] += amplitude*math.cos(phase)
                coefficients[6+n] += amplitude*math.sin(phase)
        return _numbers(coefficients, 'Converted dihedral parameters')

    def resolve(self, info):
        """Resolve by actual topology atom types, not by splitting label strings."""
        names = {t: self.type_map.get(t, t) for t in info.typemap}
        missing = sorted({t for t in names.values() if t not in self.atomtypes})
        if missing:
            fail(self.path, 'Missing atom types: '+', '.join(missing))
        unsupported = sorted({t for t in names.values() if self.atomtypes[t].particle_type != 'A'})
        if unsupported:
            fail(self.path, 'Virtual sites/shell particles are unsupported in the snapshot: '+', '.join(unsupported))
        pairs = {tuple(sorted((a, b))): self._lj_native(*self.lj_coefficients(names[a], names[b]))
                 for a, b in combinations_with_replacement(info.typemap, 2)}
        atom_types = tuple(names[t] for t in info.data.type)
        tables, cache = {}, {}
        for kind, count in (('bond', 2), ('angle', 3), ('dihedral', 4), ('pair', 2)):
            table, explicit = {}, []
            seen_pairs = set()
            for row in getattr(info.data, kind, []):
                label, tags = row[0], row[1:]
                if len(tags) != count or any(not isinstance(i, Integral) or isinstance(i, bool)
                                             or not 0 <= i < len(atom_types) for i in tags):
                    fail(label, 'Invalid '+kind+' atom indices')
                if len(set(tags)) != count:
                    fail(label, 'Repeated atom in '+kind+' interaction')
                types = tuple(atom_types[i] for i in tags)
                if kind == 'pair':
                    key = tuple(sorted(tags))
                    if key in seen_pairs:
                        fail(label, 'Duplicate explicit pair '+str(key))
                    seen_pairs.add(key)
                    explicit.append(self.lj_coefficients(*types, special=True))
                    continue
                bonded = tuple(self.atomtypes[t].bonded_type for t in types)
                key = (kind, label, _canonical(bonded))
                if key not in cache:
                    cache[key] = self._match(kind, bonded, label)
                values = cache[key]
                if label in table and table[label] != values:
                    fail(label, 'One topology label maps to different parameters; split this topology type')
                table[label] = values
            tables[kind] = tuple(explicit) if kind == 'pair' else MappingProxyType(table)
        return resolved_parameters(MappingProxyType(pairs), tables['bond'], tables['angle'],
                                  tables['dihedral'], tables['pair'])

    def validate(self, info):
        self.resolve(info)
        return self

    def build(self, info, *, rcut, kappa, grid=None, mesh_spacing=.15, epsilonr=1.,
              exclusion=DEFAULT_EXCLUSIONS, energy_shift=False, coulomb_shift=False, r_switch=None):
        """Build six GPU force terms. ITP [defaults]/[pairtypes] control 1-4 scaling.

        energy_shift affects regular LJ only. Explicit 1-4 has no cutoff or
        shift. Charges must already be elementary charges; they are not changed.
        Exclusion connectivity must be complete in the supplied XML/MST.
        """
        resolved = self.resolve(info)
        rcut, kappa, epsilonr, mesh_spacing = (_positive(v, n) for v, n in
            ((rcut, 'rcut'), (kappa, 'kappa'), (epsilonr, 'epsilonr'), (mesh_spacing, 'mesh_spacing')))
        if grid is not None:
            grid = tuple(grid)
            if len(grid) != 3 or any(not isinstance(x, Integral) or isinstance(x, bool) or x < 4 for x in grid):
                raise ValueError('grid must contain three integers >= 4')
            grid = tuple(map(int, grid))
        if getattr(info, 'd_charge', None) is None:
            raise ValueError('LJ/Ewald forces require charges in the snapshot')
        from pygamd import force, plist
        exclusion = plist.normalize_exclusion(exclusion)
        if resolved.pair14_params and 'pair' not in exclusion:
            raise ValueError("ITP explicit pairs require 'pair' in exclusion to avoid double counting")
        pair_parameters = tuple((*values, 138.935*self.defaults.fudge_qq/epsilonr)
                                for values in resolved.pair14_params)
        for values in pair_parameters:
            _numbers(values, 'Converted special-pair parameters')
        real = _real(info, resolved, rcut, kappa, epsilonr, exclusion, energy_shift,
                     coulomb_shift, r_switch)
        reciprocal = force.pppm(info, grid=grid, mesh_spacing=mesh_spacing, kappa=kappa,
                                rcut=rcut, epsilonr=epsilonr, exclusion=exclusion)
        components = dict(real=real, reciprocal=reciprocal)
        for kind in ('bond', 'angle'):
            table = getattr(resolved, kind+'_params')
            if table:
                components[kind] = _bonded(info, kind, table)
        from ._opls_itp_gpu import make_dihedral, Pair14
        if resolved.dihedral_params:
            components['dihedral'] = make_dihedral(info, resolved.dihedral_params)
        if pair_parameters:
            components['pair14'] = Pair14(info, pair_parameters)
        return force_set(info, MappingProxyType(components))

    def add_to(self, app, **kwargs):
        return self.build(app.info, **kwargs).add_to(app)


def _resolve(info, filename):
    field = filename if isinstance(filename, itp_force_field) else itp_force_field(filename)
    return field.resolve(info)


def _real(info, resolved, rcut, kappa, epsilonr, exclusion, energy_shift,
          coulomb_shift=False, r_switch=None):
    pairs = ((a, b, values) for (a, b), values in resolved.pair_params.items())
    return _ewald_pairs(info, pairs, rcut, kappa, epsilonr, exclusion,
                        energy_shift, coulomb_shift, r_switch)


def _bonded(info, kind, parameters):
    from pygamd import force
    result = getattr(force, kind)(info, 'harmonic')
    for name, values in parameters.items():
        result.setParams(name, list(values))
    return result


def LJ_Ewald_force(info, filename, *, rcut, kappa, epsilonr=1.,
                 exclusion=DEFAULT_EXCLUSIONS, energy_shift=False, coulomb_shift=False, r_switch=None):
    return _real(info, _resolve(info, filename), _positive(rcut, 'rcut'), _positive(kappa, 'kappa'),
                 _positive(epsilonr, 'epsilonr'), exclusion, energy_shift, coulomb_shift, r_switch)


def bond_force_harmonic(info, filename):
    return _bonded(info, 'bond', _resolve(info, filename).bond_params)


def angle_force_harmonic(info, filename):
    return _bonded(info, 'angle', _resolve(info, filename).angle_params)


def dihedral_force_OPLS_cosine(info, filename):
    from ._opls_itp_gpu import make_dihedral
    return make_dihedral(info, _resolve(info, filename).dihedral_params)

# Compatibility aliases.
ItpForceField = itp_force_field
LJEwaldForce = LJ_Ewald_force
BondForceHarmonic = bond_force_harmonic
AngleForceHarmonic = angle_force_harmonic
DihedralForceOPLSCosine = dihedral_force_OPLS_cosine
