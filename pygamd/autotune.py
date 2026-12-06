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
import argparse
import contextlib
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import random
import statistics
import subprocess
import sys
import tempfile
import time


PREFIX = "PYGAMD_"
MODE = PREFIX + "PAIRLIST_MODE"
THRESHOLD = PREFIX + "CLUSTER_PAIR_THRESHOLD"
TPP = PREFIX + "PAIR_CHARGE_THREADS_PER_PARTICLE"
SKIN = PREFIX + "NLIST_RBUFF_SCALE"
CLUSTER = PREFIX + "CLUSTER_SIZE"
WIDTH = PREFIX + "CLUSTER_NLIST_INITIAL_WIDTH"
CHECK = PREFIX + "NLIST_CHECK_PERIOD"
KEYS = (MODE, THRESHOLD, TPP, SKIN, CLUSTER, WIDTH, CHECK)


def _write(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")
    tmp.replace(path)


@contextlib.contextmanager
def use_profile(filename):
    """Apply a completed profile while constructing an app, then restore the environment."""
    profile = json.loads(Path(filename).read_text(encoding="utf-8"))
    if profile.get("format") != "pygamd-nonbonded-v1":
        raise ValueError("Unsupported or incomplete PyGAMD tuning profile")
    settings = profile["selected"]
    if set(settings) != set(KEYS):
        raise ValueError("Incomplete or unknown tuning settings")
    previous = {k: os.environ.get(k) for k in KEYS}
    try:
        for key, value in settings.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = str(value)
        yield
    finally:
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def _load(name, path, package=False):
    locations = [str(path.parent)] if package else None
    spec = importlib.util.spec_from_file_location(name, path, submodule_search_locations=locations)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _worker(factory, reference, result_path, warmup, steps, make_reference):
    import numpy as np
    import cupy as cp

    package = Path(__file__).resolve().parent
    _load("pygamd", package / "__init__.py", True)
    sys.path.insert(0, str(factory.parent))
    app = _load("_pygamd_tune_factory", factory).build(Path.cwd())
    info = app.info
    if not app.integrations or not info.plist:
        raise ValueError("build(output_dir) must return a configured MD app with an integrator and a neighbor list")
    pairs = [f for f in app.forces if hasattr(f.data, "nlist")]
    if not pairs:
        raise ValueError("No neighbor-list force to validate")
    fingerprint = hashlib.sha256()
    for key in ("d_pos", "d_vel", "d_box", "d_tag", "d_charge"):
        array = getattr(info, key, None)
        if array is not None:
            fingerprint.update(cp.asnumpy(array).tobytes())
    fingerprint.update(str((info.timestep, info.dt)).encode())
    static = {}
    properties = info.compute_properties.copy()
    info.compute_properties.update(potential=True, pressure=True)
    for index, force in enumerate(pairs):
        info.d_force.fill(0)
        info.d_virial_potential.fill(0)
        force.compute(info.timestep)
        static[f"force{index}"] = cp.asnumpy(info.d_force)
        vp = cp.asnumpy(info.d_virial_potential)
        static[f"virial{index}"], static[f"energy{index}"] = vp.T
    info.compute_properties.clear()
    info.compute_properties.update(properties)
    info.d_force.fill(0)
    info.d_virial_potential.fill(0)
    # dynamics.run() can sort at its starting step. Permit all lists to
    # consume that invalidation even though validation used the same step.
    for neighbors in info.plist:
        neighbors.last_ts = None
    if not all(np.isfinite(a).all() for a in static.values()):
        raise ValueError("Nonfinite initial nonbonded output")
    digest = fingerprint.hexdigest()
    if make_reference:
        np.savez(reference, state=digest, **static)
        return
    errors = {}
    with np.load(reference) as ref:
        if digest != str(ref["state"]) or set(static) != set(ref.files) - {"state"}:
            raise ValueError("Factory did not reproduce initial state and force layout")
        for key, array in static.items():
            expected = ref[key].astype("float64")
            if expected.shape != array.shape:
                raise ValueError("Force layout changed")
            delta = array.astype("float64") - expected
            rms = np.sqrt(np.mean(delta**2))
            scale = np.sqrt(np.mean(expected**2))
            errors[key] = float(rms / max(scale, 1e-12))
            if rms > 2e-6 + 2e-5 * scale or not np.allclose(array, expected, atol=2e-5 + 5e-5*scale, rtol=1e-4):
                raise ValueError(f"{key}: failed scalar reference check (RMS {rms:g}, scale {scale:g})")
    lists = [p.data for p in info.plist]
    if any(p.check_period != 1 for p in lists):
        raise ValueError("Autotuning requires displacement checks every step")
    boundary = int(app.begin) + warmup
    normal_tps = app.tps_compute
    stamps, counts = [], []
    def timed_boundary(ts):
        normal_tps(ts)
        if ts == boundary or ts == boundary + steps:
            cp.cuda.runtime.deviceSynchronize()
            stamps.append(time.perf_counter())
            counts.append(sum(p.rebuild_count for p in lists))
    app.tps_compute = timed_boundary
    try:
        app.run(warmup + steps)
    finally:
        app.tps_compute = normal_tps
    elapsed = stamps[1] - stamps[0]
    if not all(cp.isfinite(a).all().item() for a in
               (info.d_pos, info.d_vel, info.d_box, info.d_force, info.d_virial_potential)):
        raise ValueError("Nonfinite state after trial dynamics")
    charged = [f.data for f in pairs if hasattr(f.data, "threads_per_particle")]
    device = cp.cuda.runtime.getDeviceProperties(cp.cuda.runtime.getDevice())
    _write(result_path, dict(seconds=elapsed, tps=steps/elapsed, steps=steps, atoms=int(info.npa),
          fingerprint=digest, gpu=device["name"].decode(), cupy=cp.__version__,
          driver=cp.cuda.runtime.driverGetVersion(), effective_modes=[p.algorithm for p in info.plist],
          neighbor_width=max(int(p.nmax) for p in lists), rebuilds=counts[1]-counts[0],
          tpp=[f.threads_per_particle for f in charged],
          builtin_charged=bool(charged) and all(f.param_style in
             ("lj_coulomb", "lj_coulomb_erfc", "lj_coulomb_shift", "coulomb_erfc") for f in charged),
          errors=errors))


def tune(factory, output, *, warmup=100, steps=200, confirm_steps=1000, repeats=3, min_gain=.03):
    """Measure a factory script in isolated processes. Return the completed profile."""
    if min(warmup, steps, confirm_steps) < 1 or repeats < 2 or not 0 <= min_gain < 1:
        raise ValueError("Positive step counts, repeats >= 2 and 0 <= min_gain < 1 required")
    factory = Path(factory).resolve(strict=True)
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    reference = output / "reference.npz"
    baseline = {key: os.environ.get(key) or None for key in KEYS}
    if baseline[CHECK] not in (None, "1"):
        raise ValueError("Set PYGAMD_NLIST_CHECK_PERIOD=1 before tuning")
    baseline[CHECK] = "1"
    records = []

    def measure(stage, settings, count):
        record = dict(stage=stage, settings=settings.copy())
        records.append(record)
        stem = f"{len(records):02d}-{stage}"
        logfile = output / (stem + ".log")
        datafile = output / (stem + ".json")
        env = os.environ.copy()
        for key, value in settings.items():
            if value is None:
                env.pop(key, None)
            else:
                env[key] = value
        cmd = [sys.executable, "-B", str(Path(__file__).resolve()), "_worker", str(factory),
               str(reference), str(datafile), str(warmup), str(count), str(int(stage=="reference"))]
        with tempfile.TemporaryDirectory(prefix="trial-", dir=output) as tmp, logfile.open("wb") as log:
            proc = subprocess.run(cmd, env=env, cwd=tmp, stdout=log, stderr=subprocess.STDOUT)
        record["log"] = logfile.name
        if proc.returncode:
            record["error"] = logfile.read_text(encoding="utf-8",errors="replace").strip().splitlines()[-1:] or ["worker failed"]
            print(stem, record["error"], flush=True)
        elif stage != "reference":
            record.update(json.loads(datafile.read_text(encoding="utf-8")))
            print(stem, round(record["tps"], 2), "TPS", flush=True)
        _write(output / "trials.json", records)
        return record

    def screen(settings):
        for row in records:
            if row["stage"] == "screen" and row["settings"] == settings:
                return row
        return measure("screen", settings, steps)

    def best(rows):
        return max((r for r in rows if "tps" in r), key=lambda r: r["tps"], default=None)

    def variants(row, key, values):
        if baseline[key] is not None:
            return [row]
        return [row] + [screen(dict(row["settings"], **{key:str(value)})) for value in values]

    ref = measure("reference", dict(baseline, **{MODE:"nlist", TPP:"1"}), 0)
    if "error" in ref:
        raise RuntimeError(f"Scalar reference failed: {ref['log']}")
    base = screen(baseline)
    if "error" in base:
        raise RuntimeError(f"Baseline failed: {base['log']}")
    mode = base["effective_modes"][0]
    if any(m != mode for m in base["effective_modes"]):
        raise ValueError("Mixed pair-list policies in the factory")
    controls = {mode:base["tps"]}
    branches = [base]
    if baseline[MODE] in (None, "auto") and baseline[THRESHOLD] is None:
        other = "cluster_pair" if mode == "nlist" else "nlist"
        row = screen(dict(baseline, **{MODE:other}))
        if "tps" in row:
            branches.append(row)
            controls[other] = row["tps"]
    finalists = []
    for row in branches:
        if row["effective_modes"][0] == "cluster_pair":
            row = best(variants(row, CLUSTER, (4, 8, 16)))
        row = best(variants(row, SKIN, (.05, .15, .20)))
        if row["builtin_charged"]:
            choices = [g for g in (1, 4, 8, 16, 32) if set(row["tpp"]) != {g}]
            row = best(variants(row, TPP, choices))
        if row["effective_modes"][0] == "cluster_pair":
            width = min(4096, max(8, 8*math.ceil(row["neighbor_width"]/8)))
            row = best(variants(row, WIDTH, (width, min(4096, width+max(8, 8*math.ceil(width/64))))))
        if row["settings"] != baseline:
            finalists.append(row["settings"])
    # Paired, order-balanced confirmation includes the baseline in every round.
    configs = [baseline, *finalists]
    timings = [[] for _ in configs]
    for rep in range(repeats):
        order = list(range(len(configs)))
        random.Random(731).shuffle(order)
        order = order[rep % len(order):] + order[:rep % len(order)]
        for i in order:
            sample = measure("confirm", configs[i], confirm_steps)
            timings[i].append(sample.get("tps"))
    if None in timings[0]:
        raise RuntimeError("Baseline confirmation failed; see trials.json")
    winner, gain = 0, 1.
    for i in range(1, len(configs)):
        if None in timings[i]:
            continue
        ratios = [x/y for x,y in zip(timings[i],timings[0])]
        median = statistics.median(ratios)
        if median >= 1+min_gain and median > gain and sum(r>1 for r in ratios)>repeats/2:
            winner, gain = i, median
    profile = dict(format="pygamd-nonbonded-v1", factory=str(factory), gpu=base["gpu"], driver=base["driver"],
                   cupy=base["cupy"], atoms=base["atoms"], fingerprint=base["fingerprint"],
                   warmup=warmup, screen_steps=steps, confirm_steps=confirm_steps, repeats=repeats,
                   min_gain=min_gain, route_controls=controls, baseline=baseline, selected=configs[winner],
                   baseline_tps=timings[0], selected_tps=timings[winner], paired_speedup=gain)
    _write(output/"profile.json", profile)
    return profile


def fit_cluster_threshold(paths):
    """Fit the strict N > threshold policy to paired route controls with equal workload weights."""
    points = [json.loads(Path(p).read_text(encoding="utf-8")) for p in paths]
    sizes = sorted({p["atoms"] for p in points})
    if len(sizes) < 2 or len({(p["gpu"],p["cupy"],p["driver"]) for p in points}) != 1:
        raise ValueError("Need at least two distinct sizes on the same GPU model and runtime")
    if any(set(p["route_controls"]) != {"nlist","cluster_pair"} for p in points):
        raise ValueError("Both list backends must have passed at every size")
    from pygamd.plist import _DEFAULT_CLUSTER_PAIR_THRESHOLD
    def penalty(threshold):
        costs = []
        for p in points:
            rates = p["route_controls"]
            chosen = "cluster_pair" if p["atoms"] > threshold else "nlist"
            costs.append(max(rates.values())/rates[chosen])
        return statistics.mean(costs)
    options = [_DEFAULT_CLUSTER_PAIR_THRESHOLD, 0, *sizes]
    threshold = min(options, key=penalty)
    return {MODE:"auto", THRESHOLD:str(threshold)}


if __name__ == "__main__":
    if sys.argv[1:2] == ["_worker"]:
        factory, ref, result, warmup, steps, make_ref = sys.argv[2:]
        _worker(Path(factory), Path(ref), Path(result), int(warmup), int(steps), bool(int(make_ref)))
    else:
        parser = argparse.ArgumentParser(description="Tune PyGAMD nonbonded parameters using MD throughput.")
        parser.add_argument("factory", help="Python script defining build(output_dir) -> configured dynamics")
        parser.add_argument("output", help="New directory for measurements and profile.json")
        parser.add_argument("--warmup", type=int, default=100)
        parser.add_argument("--steps", type=int, default=200)
        parser.add_argument("--confirm-steps", type=int, default=1000)
        parser.add_argument("--repeats", type=int, default=3)
        parser.add_argument("--min-gain", type=float, default=.03)
        print(json.dumps(tune(**vars(parser.parse_args())), indent=2))
