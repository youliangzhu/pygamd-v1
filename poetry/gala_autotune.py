"""Tune GALAMOST CUDA pair kernels using independent replicas of one simulation.

The model file defines build(config, output_directory) -> (application, all_info).
Use neighbor_list() in build, resolve input paths relative to the model, and use
the same initial snapshot and random seeds for every trial. Production calls
build(load_profile(profile_path), workdir). CuPy and NumPy are needed for tuning.
"""
import argparse
import importlib.util
import json
import math
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
import time

NATIVE = {"layout": "native", "threads": 1, "build_threads": None, "buffer_scale": None}
WIDTHS = (1, 2, 4, 8, 16, 32)


def neighbor_list(gala, info, rcut, rbuff, config=None):
    """Create the list before setting exclusions or per-type cutoffs."""
    cfg = dict(NATIVE, **(config or {}))
    if cfg.keys() != NATIVE.keys():
        raise ValueError("unknown pair tuning setting")
    scale = cfg["buffer_scale"]
    if scale is not None:
        if not math.isfinite(scale) or scale <= 0:
            raise ValueError("buffer_scale must be finite and positive")
        rbuff = rcut * scale
    nl = gala.NeighborList(info, rcut, rbuff)
    nl.setPairKernel(cfg["layout"], cfg["threads"])
    if cfg["build_threads"] is not None:
        if cfg["build_threads"] not in WIDTHS:
            raise ValueError("invalid neighbor-list build width")
        nl.setThreadsPerParticle(cfg["build_threads"])
    return nl


def load_profile(path):
    profile = json.loads(Path(path).read_text())
    if profile.get("format") != "galamost-cuda-pair-v1" or set(profile["selected"]) != set(NATIVE):
        raise ValueError("unsupported or incomplete GALAMOST tuning profile")
    return profile["selected"]


def write_json(path, value):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temp.replace(path)


def worker(factory, directory, config, reference, warmup, steps):
    import numpy as np
    import cupy as cp
    os.chdir(directory)
    sys.path.insert(0, str(factory.parent))
    spec = importlib.util.spec_from_file_location("galamost_tuning_model", factory)
    model = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = model
    spec.loader.exec_module(model)
    app, info = model.build(config, directory)
    basic = info.getBasicInfo()
    app.run(0)
    raw = basic.getParticleForce()
    positions = np.asarray(basic.getParticlePos())[:, :3]
    force = np.asarray(raw, dtype=np.float64)
    if not np.isfinite(force).all() or not np.isfinite(positions).all():
        raise ValueError("nonfinite initial state")
    if not reference.exists():
        if config != NATIVE:
            raise ValueError("missing native reference")
        np.savez(reference, positions=positions, force=force)
    with np.load(reference) as native:
        if not np.array_equal(positions, native["positions"]):
            raise ValueError("trial and reference initial coordinates differ")
        ref = native["force"]
    diff = force - ref
    metrics = {}
    for name, cols in (("force", slice(0, 3)), ("particle_energy", 3)):
        delta, baseline = diff[:, cols], ref[:, cols]
        rel = np.linalg.norm(delta) / max(np.linalg.norm(baseline), 1e-12)
        peak = float(np.max(np.abs(delta)))
        metrics[name + "_rel_l2"] = float(rel)
        metrics[name + "_max_abs"] = peak
        if (rel > 5e-5 and peak > 1e-5) or peak > 1e-4 * np.max(np.abs(baseline)) + 1e-3:
            raise ValueError(f"{name} differs from native: rel={rel:g}, max={peak:g}")
    metrics["energy_sum_delta"] = float(diff[:, 3].sum())
    sync = cp.cuda.runtime.deviceSynchronize
    app.run(warmup)
    sync()
    start = time.perf_counter()
    app.run(steps)
    sync()
    seconds = time.perf_counter() - start
    if not np.isfinite(basic.getParticleForce()).all() or not np.isfinite(
            np.asarray(basic.getParticlePos())[:, :3]).all():
        raise ValueError("nonfinite state after dynamics")
    dev = cp.cuda.runtime.getDeviceProperties(cp.cuda.runtime.getDevice())
    write_json(directory / "result.json", dict(tps=steps / seconds, seconds=seconds,
               particles=len(force), dtype=str(raw.dtype), gpu=dev["name"].decode(),
               module=sys.modules[type(app).__module__].__file__, **metrics))
    # BasicInfo owns device buffers. Release the Python reference while the
    # application still owns PerformConfig and its live CUDA context.
    del basic


def tune(factory, output, warmup=500, steps=1000, confirm_steps=3000, repeats=3, min_gain=0.03):
    """Screen layout/force width, then skin and builder width; confirm paired TPS."""
    factory, output = Path(factory).resolve(), Path(output).resolve()
    if warmup < 0 or min(steps, confirm_steps, repeats) <= 0 or min_gain < 0:
        raise ValueError("invalid tuning intervals or gain")
    output.mkdir(parents=True, exist_ok=True)
    # Exclusive creation prevents stale references/results or two overlapping runs.
    (output / "trials").mkdir()
    reference = output / "trials" / "reference.npz"
    results = []

    def trial(cfg, stage, length):
        folder = output / "trials" / f"{len(results):02d}-{stage}"
        folder.mkdir()
        row = dict(stage=stage, config=cfg, steps=length, folder=folder.name)
        with (folder / "console.log").open("w") as log:
            proc = subprocess.run([sys.executable, __file__, str(factory), str(folder),
                                   "--worker", json.dumps(cfg), "--reference", str(reference),
                                   "--warmup", str(warmup), "--steps", str(length)],
                                  stdout=log, stderr=subprocess.STDOUT)
        if proc.returncode == 0 and (folder / "result.json").exists():
            row.update(json.loads((folder / "result.json").read_text()))
        else:
            row["failed"] = proc.returncode
        results.append(row)
        write_json(output / "trials.json", results)
        print(stage, cfg, row.get("tps", "FAILED"), flush=True)
        return row

    baseline = trial(NATIVE, "screen", steps)
    if "tps" not in baseline:
        raise RuntimeError(f"native trial failed in {output / 'trials' / baseline['folder']}")
    for layout in ("rows", "tiles"):
        for width in (4, 8, 16, 32):
            trial(dict(NATIVE, layout=layout, threads=width), "screen", steps)

    def fastest():
        return max((r for r in results if "tps" in r), key=lambda r: r["tps"])["config"]

    tile_width = max((r for r in results if r["config"]["layout"] == "tiles" and "tps" in r),
                     key=lambda r: r["tps"], default=None)
    if tile_width:
        for layout in ("tiles4", "tiles8"):
            trial(dict(tile_width["config"], layout=layout), "cluster", steps)
    best = fastest()
    for cfg in ([NATIVE, best] if best != NATIVE else [NATIVE]):
        for scale in (0.05, 0.15, 0.2):
            trial(dict(cfg, buffer_scale=scale), "skin", steps)
    best = fastest()
    for width in (4, 16):
        trial(dict(best, build_threads=width), "builder", steps)

    challengers = [r for r in results if "tps" in r and r["config"] != NATIVE]
    contender = max(challengers, key=lambda r: r["tps"])["config"] if challengers else None
    native_tps, contender_tps = [], []
    for rep in range(repeats):
        configs = [NATIVE, contender] if rep % 2 == 0 else [contender, NATIVE]
        for cfg in configs:
            if cfg is None:
                continue
            row = trial(cfg, "confirm", confirm_steps)
            if "tps" in row:
                (native_tps if cfg == NATIVE else contender_tps).append(row["tps"])
    if len(native_tps) != repeats:
        raise RuntimeError("native confirmation failed")
    gain = median(contender_tps) / median(native_tps) - 1 if len(contender_tps) == repeats else None
    accept = gain is not None and gain >= min_gain and sum(
        b > a for a, b in zip(native_tps, contender_tps)) > repeats // 2
    profile = dict(format="galamost-cuda-pair-v1", selected=contender if accept else NATIVE, contender=contender,
                   native_tps=native_tps, contender_tps=contender_tps,
                   contender_gain=gain, min_gain=min_gain, factory=str(factory),
                   warmup=warmup, confirm_steps=confirm_steps, particles=baseline["particles"],
                   gpu=baseline["gpu"], dtype=baseline["dtype"], module=baseline["module"])
    write_json(output / "profile.json", profile)
    return profile


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("factory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--warmup", type=int, default=500)
    parser.add_argument("--steps", type=int, default=1000)
    parser.add_argument("--confirm-steps", type=int, default=3000)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    parser.add_argument("--reference", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        worker(args.factory.resolve(), args.output.resolve(), json.loads(args.worker),
               args.reference.resolve(), args.warmup, args.steps)
    else:
        tune(args.factory, args.output, args.warmup, args.steps, args.confirm_steps, args.repeats)
