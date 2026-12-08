"""Tune and run the Martini DPPC model using the neighboring PyGAMD checkout."""
import argparse
import importlib.util
import os
from pathlib import Path
import sys
from tempfile import mkdtemp
import time

HERE = Path(__file__).resolve().parent
# The source checkout is named pygamd-cupy, while its Python import name is pygamd.
source = HERE.parent / "pygamd-cupy" / "__init__.py"
if source.is_file() and "pygamd" not in sys.modules:
    spec = importlib.util.spec_from_file_location("pygamd", source)
    pygamd = importlib.util.module_from_spec(spec)
    sys.modules["pygamd"] = pygamd
    spec.loader.exec_module(pygamd)

import pygamd
from pygamd import autotune
from pygamd.forcefields import read_snapshot
from pygamd.tinkers import zero_momentum


def build(output_dir):
    # The copied XML stores GALAMOST-scaled charges; convert them once to e.
    all_info = read_snapshot(HERE / 'dppc_bilayer.xml', charge_units='galamost')
    app = pygamd.application.dynamics(info=all_info, dt=0.02, sort=True)
    app.psort.period = 500

    # Use the validated GALAMOST shifted potential and bond exclusions.
    # Check displacements every step while tuning the neighbor-list buffer.
    fn = pygamd.force.nonbonded_c(info=all_info, rcut=1.2, func='lj_coulomb_shift', exclusion=['bond'])
    fn.setParams(type_i='P4', type_j='P4', param=[4.99986405887, 0.470000564947, 1.0, 1.2, 0.9])
    fn.setParams(type_i='Na', type_j='Na', param=[3.99979176977, 0.470000696296, 1.0, 1.2, 0.9])
    fn.setParams(type_i='C1', type_j='C1', param=[3.50000431856, 0.47000041484, 1.0, 1.2, 0.9])
    fn.setParams(type_i='Qa', type_j='Qa', param=[4.99986405887, 0.470000564947, 1.0, 1.2, 0.9])
    fn.setParams(type_i='Q0', type_j='Q0', param=[3.50000431856, 0.47000041484, 1.0, 1.2, 0.9])
    fn.setParams(type_i='P4', type_j='Na', param=[3.99979176977, 0.470000696296, 1.0, 1.2, 0.9])
    fn.setParams(type_i='P4', type_j='C1', param=[1.99997049288, 0.470000499274, 1.0, 1.2, 0.9])
    fn.setParams(type_i='P4', type_j='Qa', param=[5.59977163138, 0.470001759455, 1.0, 1.2, 0.9])
    fn.setParams(type_i='P4', type_j='Q0', param=[5.59977163138, 0.470001759455, 1.0, 1.2, 0.9])
    fn.setParams(type_i='Na', type_j='C1', param=[2.70013873615, 0.469998985738, 1.0, 1.2, 0.9])
    fn.setParams(type_i='Na', type_j='Qa', param=[3.99979176977, 0.470000696296, 1.0, 1.2, 0.9])
    fn.setParams(type_i='Na', type_j='Q0', param=[3.99979176977, 0.470000696296, 1.0, 1.2, 0.9])
    fn.setParams(type_i='C1', type_j='Qa', param=[1.99999380085, 0.619999891705, 1.0, 1.2, 0.9])
    fn.setParams(type_i='C1', type_j='Q0', param=[1.99999380085, 0.619999891705, 1.0, 1.2, 0.9])
    fn.setParams(type_i='Qa', type_j='Q0', param=[4.49982791432, 0.470000623324, 1.0, 1.2, 0.9])
    fn.setCoulomb(rcut=1.2, rshift=0.9, epsilonr=15.0)
    app.add(fn)

    fb = pygamd.force.bond(info=all_info, func='harmonic')
    fb.setParams(bond_type='Q0-Qa', param=[1250.0, 0.47])  # [k, r0]
    fb.setParams(bond_type='Qa-Na', param=[1250.0, 0.47])
    fb.setParams(bond_type='Na-Na', param=[1250.0, 0.37])
    fb.setParams(bond_type='Na-C1', param=[1250.0, 0.47])
    fb.setParams(bond_type='C1-C1', param=[1250.0, 0.47])
    app.add(fb)

    fa = pygamd.force.angle(info=all_info, func='harmonic_cos')
    fa.setParams(angle_type='Qa-Na-Na', param=[25.0, 120.0])  # [k, theta0 in degrees]
    fa.setParams(angle_type='Qa-Na-C1', param=[25.0, 180.0])
    fa.setParams(angle_type='Na-C1-C1', param=[25.0, 180.0])
    fa.setParams(angle_type='C1-C1-C1', param=[25.0, 180.0])
    app.add(fa)

    Temp = 318.000 * 8.3143 / 1000.0
    nvt = pygamd.integration.nvt(info=all_info, group='all', method='nh', tau=0.5, temperature=Temp)
    app.add(nvt)

    zm = zero_momentum(info=all_info, period=100000)
    app.add(zm)

    # Write thermodynamic data every 1000 steps.
    dd = pygamd.dump.data(info=all_info, group='all', file=str(output_dir / 'data.log'), period=1000)
    app.add(dd)

    properties = ['position', 'velocity', 'image', 'type', 'mass', 'charge', 'bond', 'angle']
    xml = pygamd.dump.xml(info=all_info, group='all', file=str(output_dir / 'p'),
                          period=100000, properties=properties)
    app.add(xml)
    return app


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=10_000_000,
                        help="production steps (0 to tune only)")
    parser.add_argument("--profile", type=Path, default=HERE / "dppc-at-tuning" / "profile.json",
                        help="generate or reuse this profile for the current system and GPU")
    args = parser.parse_args()
    if args.steps < 0:
        parser.error("--steps must be nonnegative")
    profile = args.profile.resolve()
    os.environ.setdefault("CUPY_CACHE_DIR", str(profile.parent / "cupy-cache"))
    if not profile.is_file():
        profile.parent.mkdir(parents=True, exist_ok=True)
        attempt = Path(mkdtemp(prefix="tuning-", dir=profile.parent))
        start = time.perf_counter()
        autotune.tune(__file__, attempt / "results", warmup=1000, steps=2000, confirm_steps=10000)
        (attempt / "results" / "profile.json").replace(profile)
        print(f"Tuning took {time.perf_counter() - start:.2f} s", flush=True)
    print(f"Using {profile}", flush=True)
    if args.steps:
        with autotune.use_profile(profile):
            app = build(Path.cwd())
            app.run(args.steps)


if __name__ == "__main__":
    main()
