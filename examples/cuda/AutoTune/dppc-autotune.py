#!/usr/bin/python
import os
from pathlib import Path
from tempfile import mkdtemp

from poetry import cu_gala as gala
from poetry import gala_autotune as autotune

MODEL = Path(__file__).resolve()


def build(config, output_directory):
    filename = os.environ.get("DPPC_INPUT_XML", str(MODEL.with_name("dppc.xml")))
    build_method = gala.XMLReader(filename)
    perform_config = gala.PerformConfig(os.environ.get("DPPC_GPU", "0"))
    all_info = gala.AllInfo(build_method,perform_config)

    dt = 0.02
    app = gala.Application(all_info, dt)

    neighbor_list = autotune.neighbor_list(gala, all_info, 1.2, 0.12, config)
    neighbor_list.addExclusionsFromBonds()
    epsilon_r=15.0

    pf = gala.LJCoulombShiftForce(all_info, neighbor_list)
    pf.setParams('P4', 'P4', 4.99986405887, 0.470000564947, 1.0, 1.2, 0.9)
    pf.setParams('Na', 'Na', 3.99979176977, 0.470000696296, 1.0, 1.2, 0.9)
    pf.setParams('C1', 'C1', 3.50000431856, 0.47000041484,  1.0, 1.2, 0.9)
    pf.setParams('Qa', 'Qa', 4.99986405887, 0.470000564947, 1.0, 1.2, 0.9)
    pf.setParams('Q0', 'Q0', 3.50000431856, 0.47000041484,  1.0, 1.2, 0.9)
    pf.setParams('P4', 'Na', 3.99979176977, 0.470000696296, 1.0, 1.2, 0.9)
    pf.setParams('P4', 'C1', 1.99997049288, 0.470000499274, 1.0, 1.2, 0.9)
    pf.setParams('P4', 'Qa', 5.59977163138, 0.470001759455, 1.0, 1.2, 0.9)
    pf.setParams('P4', 'Q0', 5.59977163138, 0.470001759455, 1.0, 1.2, 0.9)
    pf.setParams('Na', 'C1', 2.70013873615, 0.469998985738, 1.0, 1.2, 0.9)
    pf.setParams('Na', 'Qa', 3.99979176977, 0.470000696296, 1.0, 1.2, 0.9)
    pf.setParams('Na', 'Q0', 3.99979176977, 0.470000696296, 1.0, 1.2, 0.9)
    pf.setParams('C1', 'Qa', 1.99999380085, 0.619999891705, 1.0, 1.2, 0.9)
    pf.setParams('C1', 'Q0', 1.99999380085, 0.619999891705, 1.0, 1.2, 0.9)
    pf.setParams('Qa', 'Q0', 4.49982791432, 0.470000623324, 1.0, 1.2, 0.9)
    pf.setCoulomb(1.2, 0.9, epsilon_r)
    app.add(pf)

    bondforce = gala.BondForceHarmonic(all_info)
    bondforce.setParams('Q0-Qa',  1250.000,  0.470)#(,K0, R0)
    bondforce.setParams('Qa-Na',  1250.000,  0.470)#(,K0, R0)
    bondforce.setParams('Na-Na',  1250.000,  0.370)#(,K0, R0)
    bondforce.setParams('Na-C1',  1250.000,  0.470)#(,K0, R0)
    bondforce.setParams('C1-C1',  1250.000,  0.470)#(,K0, R0)
    app.add(bondforce)

    angleforce = gala.AngleForceHarmonicCos(all_info)
    angleforce.setParams('Qa-Na-Na',   25.000, 120.000)#(,K0, t0(degree))
    angleforce.setParams('Qa-Na-C1',   25.000, 180.000)#(,K0, t0(degree))
    angleforce.setParams('Na-C1-C1',   25.000, 180.000)#(,K0, t0(degree))
    angleforce.setParams('C1-C1-C1',   25.000, 180.000)#(,K0, t0(degree))
    app.add(angleforce)

    group = gala.ParticleSet(all_info, "all")
    comp_info = gala.ComputeInfo(all_info, group)

    Temperature = 318.000  #k
    T = Temperature*8.3143/1000.0#reduced unit
    thermo = gala.NoseHooverNVT(all_info, group, comp_info, T, 0.5)
    app.add(thermo)

    sort_method = gala.Sort(all_info)
    sort_method.setPeriod(400)
    app.add(sort_method)

    ZeroMomentum = gala.ZeroMomentum(all_info)
    ZeroMomentum.setPeriod(100000)# (period)
    app.add(ZeroMomentum)

    DInfo = gala.DumpInfo(all_info, comp_info, str(output_directory / 'data.log'))
    DInfo.setPeriod(400)
    app.add(DInfo)

    prefix = str(output_directory / 'particles')
    mol2 = gala.MOL2Dump(all_info, prefix)
    mol2.setPeriod(0)# (period)
    app.add(mol2)

    dcd = gala.DCDDump(all_info, prefix,True)
    dcd.setPeriod(100000)# (period)
    app.add(dcd)

    xml = gala.XMLDump(all_info, prefix)
    xml.setPeriod(100000)# (period)
    xml.setOutputBond(True)
    xml.setOutputAngle(True)
    xml.setOutputVelocity(True)
    xml.setOutputMass(True)
    app.add(xml)
    return app, all_info


if __name__ == "__main__":
    from poetry import _options

    # Workers start in a trial directory and inherit the launcher's XML and GPU.
    snapshot = Path("dppc.xml")
    if not snapshot.is_file():
        snapshot = MODEL.with_name("dppc.xml")
    os.environ["DPPC_INPUT_XML"] = str(snapshot.resolve())
    os.environ["DPPC_GPU"] = _options.gpu

    workdir = Path("dppc_autotune")
    workdir.mkdir(parents=True, exist_ok=True)
    profile = workdir / "profile.json"
    if not profile.is_file():
        trials = Path(mkdtemp(prefix="tuning-", dir=workdir))
        print(f"Tuning CUDA pair and neighbor list in {trials}", flush=True)
        autotune.tune(MODEL, trials)
        (trials / "profile.json").replace(profile)

    config = autotune.load_profile(profile)
    print(f"Using {profile}: {config}", flush=True)
    app, all_info = build(config, Path.cwd())
    app.run(  1000000)#(How many steps to run)
