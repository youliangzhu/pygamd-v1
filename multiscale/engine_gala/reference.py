"""Independent double-precision equations for small numeric AA models.

This is a diagnostic evaluator, not a production MD implementation. Local
forward differentiation gives forces without using the target engine's
kernel or adapter coefficients. Input energies are kJ/mol, lengths nm, angles
degrees in coefficients and radians in potentials. Function 3 uses
sum(C[n] * cos(phi-pi)**n); periodic functions use k*(1+cos(n*phi-phase)).
"""
from __future__ import annotations

import math
import numpy as np


class _D:
    __slots__ = ("v", "g")

    def __init__(self, value, gradient):
        self.v = float(value)
        self.g = np.asarray(gradient, dtype=float)

    def __add__(self, other):
        if isinstance(other, _D):
            return _D(self.v + other.v, self.g + other.g)
        return _D(self.v + other, self.g)

    __radd__ = __add__

    def __neg__(self):
        return _D(-self.v, -self.g)

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return other + -self

    def __mul__(self, other):
        if isinstance(other, _D):
            return _D(self.v * other.v, self.g * other.v + other.g * self.v)
        return _D(self.v * other, self.g * other)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, _D):
            return _D(self.v / other.v,
                      (self.g * other.v - self.v * other.g) / (other.v * other.v))
        return _D(self.v / other, self.g / other)

    def __pow__(self, n):
        if n == 0:
            return _D(1.0, np.zeros_like(self.g))
        return _D(self.v ** n, n * self.v ** (n - 1) * self.g)


def _sqrt(x):
    if x.v <= 1e-28:
        raise ValueError("Degenerate distance/dihedral in nonzero interaction")
    s = math.sqrt(x.v)
    return _D(s, x.g / (2 * s))


def _cos(x):
    return _D(math.cos(x.v), -math.sin(x.v) * x.g)


def _acos(x):
    c = min(1.0, max(-1.0, x.v))
    if 1.0 - c * c <= 1e-24:
        raise ValueError("Collinear nonzero harmonic angle")
    return _D(math.acos(c), -x.g / math.sqrt(1.0 - c * c))


def _atan2(y, x):
    den = x.v * x.v + y.v * y.v
    if den <= 1e-28:
        raise ValueError("Degenerate nonzero torsion")
    return _D(math.atan2(y.v, x.v), (x.v * y.g - y.v * x.g) / den)


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def _sub(a, b, box):
    result = [x - y for x, y in zip(a, b)]
    if box is not None:
        result = [x - float(L) * math.floor(x.v / float(L) + 0.5)
                  for x, L in zip(result, box)]
    return result


def _phi(points, box):
    # 0 = cis, pi = trans; the order is the input quadruple, even for a star.
    x0, x1, x2, x3 = points
    axis = _sub(x2, x1, box)
    norm = _sqrt(_dot(axis, axis))
    unit = [a / norm for a in axis]
    left, right = _sub(x0, x1, box), _sub(x3, x2, box)
    left_proj, right_proj = _dot(left, unit), _dot(right, unit)
    a = [v - left_proj * u for v, u in zip(left, unit)]
    b = [v - right_proj * u for v, u in zip(right, unit)]
    return _atan2(_dot(_cross(unit, a), b), _dot(a, b))


def _local(points):
    n = len(points) * 3
    eye = np.eye(n)
    return [[_D(points[i][k], eye[3 * i + k]) for k in range(3)]
            for i in range(len(points))]


def _term_energy(kind, row, points, box):
    p = list(map(float, row["parameters"]))
    f = int(row["function"])
    zero = _D(0.0, np.zeros(len(points) * 3))
    if kind == "bonds":
        if f != 1 or len(p) != 2:
            raise ValueError("Only explicit harmonic bond function 1 is supported")
        if p[1] == 0:
            return zero
        d = _sub(points[0], points[1], box)
        return 0.5 * p[1] * (_sqrt(_dot(d, d)) - p[0]) ** 2
    if kind == "angles":
        if f != 1 or len(p) != 2:
            raise ValueError("Only explicit harmonic angle function 1 is supported")
        if p[1] == 0:
            return zero
        a, b = _sub(points[0], points[1], box), _sub(points[2], points[1], box)
        theta = _acos(_dot(a, b) / _sqrt(_dot(a, a) * _dot(b, b)))
        return 0.5 * p[1] * (theta - math.radians(p[0])) ** 2
    if f == 3:
        if len(p) != 6:
            raise ValueError("RB requires six coefficients")
        if not any(p[1:]):
            return zero + p[0]
        z = _cos(_phi(points, box) - math.pi)
        return sum(c * z ** n for n, c in enumerate(p))
    if f in (1, 4, 9):
        if len(p) != 3 or int(p[2]) != p[2] or p[2] < 1:
            raise ValueError("Periodic torsion requires phase, k and positive integer n")
        if p[1] == 0:
            return zero
        return p[1] * (1 + _cos(p[2] * _phi(points, box) - math.radians(p[0])))
    if kind == "impropers" and f == 2:
        if len(p) != 2:
            raise ValueError("Harmonic improper requires angle and k")
        if p[1] == 0:
            return zero
        delta = _phi(points, box) - math.radians(p[0])
        # Conventional principal difference, away from the discontinuity.
        delta = delta - 2 * math.pi * math.floor((delta.v + math.pi) / (2 * math.pi))
        return 0.5 * p[1] * delta ** 2
    raise ValueError(f"Unsupported interaction {kind} function {f}")


def evaluate(model, positions=None, *, cutoff_nm=None, ewald_kappa=None):
    """Return independent components, total potential and every Cartesian force.

    Ordinary nonbonded pairs use unshifted LJ + bare Coulomb within cutoff;
    explicitly listed 1-4 pairs have no cutoff. This diagnostic convention is
    deliberately not a production electrostatics prescription.
    """
    atoms = model["atoms"]
    xyz = np.asarray(model["positions_nm"] if positions is None else positions, dtype=float)
    if xyz.shape != (len(atoms), 3) or not np.isfinite(xyz).all():
        raise ValueError("Invalid reference coordinate array")
    box = model.get("box_nm")
    settings = model.get("settings", {})
    if settings.get("combination_rule", "geometric") != "geometric":
        raise ValueError("Unsupported mixing rule")
    C = float(settings.get("coulomb_constant", 138.935456))
    dielectric = float(settings.get("dielectric", 1.0))
    if dielectric <= 0:
        raise ValueError("Dielectric must be positive")
    cutoff_nm = float(cutoff_nm if cutoff_nm is not None else settings.get("cutoff_nm", 10.0))
    periodic = settings.get("electrostatics") == "periodic_pppm"
    if periodic and (ewald_kappa is None or ewald_kappa <= 0 or box is None):
        raise ValueError("Periodic reference needs the actual positive Ewald kappa and box")
    forces = np.zeros_like(xyz)
    energies = {k: 0.0 for k in ("bonds", "angles", "propers", "impropers", "LJ", "Coulomb", "LJ14", "Coulomb14")}
    for kind in ("bonds", "angles", "propers", "impropers"):
        for row in model.get("interactions", {}).get(kind, []):
            ids = list(map(int, row["atoms"]))
            if len(set(ids)) != len(ids):
                raise ValueError("Repeated atom in bonded record")
            energy = _term_energy(kind, row, _local(xyz[ids]), box)
            energies[kind] += energy.v
            for idx, grad in zip(ids, energy.g.reshape(-1, 3)):
                forces[idx] -= grad
    excluded = {tuple(sorted(map(int, r["atoms"] if isinstance(r, dict) else r)))
                for r in model.get("exclusions", [])}
    special = {}
    for r in model.get("pairs14", []):
        ids = tuple(sorted(map(int, r["atoms"] if isinstance(r, dict) else r)))
        if ids in special or ids[0] == ids[1]:
            raise ValueError("Duplicate/self special pair")
        special[ids] = (float(r.get("scale_lj", settings.get("fudge_lj", 0.5))),
                        float(r.get("scale_qq", settings.get("fudge_qq", 0.5))))
        if ids not in excluded:
            raise ValueError("Special pair is not excluded from the ordinary list")
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            pair = (i, j)
            scales = special.get(pair)
            if scales is None and pair in excluded:
                continue
            delta = xyz[i] - xyz[j]
            if box is not None:
                delta -= np.asarray(box) * np.floor(delta / np.asarray(box) + 0.5)
            r2 = float(np.dot(delta, delta))
            if r2 < 1e-28:
                raise ValueError("Overlapping interacting atoms")
            r = math.sqrt(r2)
            if scales is None and r >= cutoff_nm:
                continue
            s_lj, s_qq = scales if scales is not None else (1.0, 1.0)
            a, b = atoms[i], atoms[j]
            sigma = math.sqrt(float(a["sigma"]) * float(b["sigma"]))
            epsilon = math.sqrt(float(a["epsilon"]) * float(b["epsilon"]))
            s6 = (sigma / r) ** 6
            lj = s_lj * 4 * epsilon * (s6 * s6 - s6)
            qq = s_qq * C / dielectric * float(a["charge"]) * float(b["charge"]) / r
            qq_force_term = qq
            if periodic and scales is None:
                z = float(ewald_kappa) * r
                qq_force_term *= math.erfc(z) + 2.0 * z / math.sqrt(math.pi) * math.exp(-z * z)
                qq *= math.erfc(z)
            energies["LJ14" if scales is not None else "LJ"] += lj
            energies["Coulomb14" if scales is not None else "Coulomb"] += qq
            fvec = ((s_lj * 24 * epsilon * (2 * s6 * s6 - s6) + qq_force_term) / r2) * delta
            forces[i] += fvec
            forces[j] -= fvec
    if periodic:
        periodic_extra, periodic_force = _ewald_reciprocal_exclusions(
            xyz, np.asarray(box, dtype=float),
            np.array([float(a["charge"]) for a in atoms]),
            excluded, float(ewald_kappa), C / dielectric)
        energies.update(periodic_extra)
        forces += periodic_force
    total = math.fsum(energies.values())
    if not math.isfinite(total) or not np.isfinite(forces).all():
        raise ValueError("Nonfinite reference result")
    return {"components_kj_mol": energies, "potential_kj_mol": total,
            "forces_kj_mol_nm": forces.tolist()}


def _ewald_reciprocal_exclusions(x, box, q, excluded, alpha, constant):
    """Converged reciprocal sum with conducting boundary, no charge background.

    Neutrality is required for this independent small-system check. Pair-list
    exclusions remove the minimum-image intramolecular bare Coulomb interaction
    via the erf correction; special pairs are restored explicitly by evaluate.
    """
    if abs(float(q.sum())) > 1e-8:
        raise ValueError("Periodic diagnostic requires a neutral cell")
    volume = float(np.prod(box))
    # exp[-k²/(4 alpha²)] < 1e-14 beyond each component bound.
    limits = np.ceil(box * alpha * math.sqrt(-math.log(1e-14)) / math.pi).astype(int)
    if max(limits) > 80:
        raise ValueError("Reciprocal reference grid too large for a small-system check")
    axes = [np.arange(-n, n + 1) for n in limits]
    mesh = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    mesh = mesh[np.any(mesh != 0, axis=1)]
    energy = 0.0
    forces = np.zeros_like(x)
    for start in range(0, len(mesh), 4096):
        kv = mesh[start:start + 4096] * (2 * math.pi / box)
        k2 = np.einsum("ij,ij->i", kv, kv)
        weights = np.exp(-k2 / (4 * alpha * alpha)) / k2
        phases = x @ kv.T
        cs, sn = np.cos(phases), np.sin(phases)
        real, imag = q @ cs, q @ sn
        energy += float(np.sum(weights * (real * real + imag * imag))) * (2 * math.pi * constant / volume)
        amplitudes = q[:, None] * (cs * -imag[None, :] + sn * real[None, :]) * weights[None, :]
        forces += (4 * math.pi * constant / volume) * amplitudes @ kv
    self_energy = -constant * alpha / math.sqrt(math.pi) * float(q @ q)
    correction = 0.0
    for i, j in excluded:
        delta = x[i] - x[j]
        delta -= box * np.floor(delta / box + 0.5)
        r = float(np.linalg.norm(delta))
        if r <= 1e-14:
            raise ValueError("Overlapping Ewald exclusion")
        prefactor = constant * q[i] * q[j]
        erf = math.erf(alpha * r)
        correction -= prefactor * erf / r
        f = prefactor * (2 * alpha / math.sqrt(math.pi) * math.exp(-(alpha * r) ** 2) / r ** 2 - erf / r ** 3) * delta
        forces[i] += f
        forces[j] -= f
    return {"Ewald_reciprocal": energy, "Ewald_self": self_energy,
            "Ewald_exclusion_correction": correction}, forces


def check_force_difference(model, h=1e-6):
    """Central differences of the independent energy, useful for local unit tests."""
    x = np.asarray(model["positions_nm"], dtype=float)
    reference = evaluate(model)
    out = np.empty_like(x)
    for i in range(len(x)):
        for a in range(3):
            plus, minus = x.copy(), x.copy()
            plus[i, a] += h
            minus[i, a] -= h
            out[i, a] = -(evaluate(model, plus)["potential_kj_mol"] - evaluate(model, minus)["potential_kj_mol"]) / (2 * h)
    return float(np.max(np.abs(out - np.asarray(reference["forces_kj_mol_nm"]))))
