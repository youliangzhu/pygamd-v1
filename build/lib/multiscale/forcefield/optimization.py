"""Histogram targets and Gaussian-process proposals for harmonic CG bond fitting.

Parameter vectors are [equilibrium distance in nm, stiffness multiplier]. The
calling simulation supplies measured total-variation losses for previous trials.
"""

import numpy as np
from scipy.linalg import cho_factor, cho_solve


def bond_lengths(positions, box, ids):
    delta = positions[..., ids[:, 0], :] - positions[..., ids[:, 1], :]
    delta -= box * np.rint(delta / box)
    return np.linalg.norm(delta, axis=-1).ravel()


def distribution_probabilities(values, edges):
    if len(values) == 0 or not np.all(np.isfinite(values)):
        raise ValueError("Empty or nonfinite bond-length sample")
    # Keep tails in explicit bins so the score cannot hide out-of-range lengths.
    return np.histogram(values, np.r_[-np.inf, edges, np.inf])[0] / len(values)


def propose_bond_parameters(trials, bounds, baseline):
    if not trials:
        return baseline
    lo, hi = bounds.T
    locations = np.array([r["parameters"] for r in trials])
    scores = np.array([r["TV"] for r in trials])
    previous = (locations - lo) / (hi - lo)
    grid = np.array(np.meshgrid(np.linspace(0, 1, 21), np.linspace(0, 1, 15))).reshape(2, -1).T

    def kernel(a, b):
        d = a[:, None, :] - b[None, :, :]
        return np.exp(-np.sum(d * d, axis=2) / (2 * 0.24**2))

    covariance = kernel(previous, previous) + np.eye(len(previous)) * 0.015
    factor = cho_factor(covariance)
    cross = kernel(previous, grid)
    mean = scores.mean() + cross.T @ cho_solve(factor, scores - scores.mean())
    deviation = np.sqrt(np.maximum(0.0, 1 - np.sum(cross * cho_solve(factor, cross), axis=0)))
    criterion = mean - 0.15 * deviation
    criterion[
        np.min(np.linalg.norm(grid[:, None, :] - previous[None, :, :], axis=2), axis=1) < 1e-6
    ] = np.inf
    return lo + grid[np.argmin(criterion)] * (hi - lo)


def write_trial_bond_field(source, dest, label, stiffness, distance):
    section = None
    output = []
    matches = 0
    for line in source.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if stripped.startswith("<"):
            section = stripped
        elif section == "<bond_params>" and stripped and stripped.split()[0] == label:
            tokens = stripped.split()
            tokens[1:3] = [f"{stiffness:.10g}", f"{distance:.10g}"]
            line = " ".join(tokens)
            matches += 1
        output.append(line)
    if matches != 1:
        raise ValueError("Fit target must occur once in the bond parameter section")
    dest.write_text("\n".join(output) + "\n", encoding="utf-8")
