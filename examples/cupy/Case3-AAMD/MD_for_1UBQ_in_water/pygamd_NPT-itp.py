import pygamd
from pathlib import Path
from pygamd.forcefields.force_field_amber_itp import (
    itp_force_field, read_snapshot, LJ_Ewald_force, bond_force_harmonic,
    angle_force_harmonic, dihedral_force_amber_cosine,
)

ROOT = Path(__file__).resolve().parent
all_info = read_snapshot(ROOT / 'eq_NPT.xml', charge_units='galamost')
app = pygamd.application.dynamics(info=all_info, dt=0.001, sort=True)
app.psort.period = 1000

field = itp_force_field([ROOT / 'forcefield.itp', ROOT / 'ffnonbonded.itp', ROOT / 'ffbonded.itp']).validate(all_info)
exclusion = ['bond', 'angle', 'dihedral']
grid = [41, 41, 41]
kappa = 2.6803460121154785

fn = LJ_Ewald_force(all_info, field, rcut=1.0, kappa=kappa,
                    exclusion=exclusion, energy_shift=True)
app.add(fn)

fp = pygamd.force.pppm(info=all_info, grid=grid, kappa=kappa, rcut=1.0, exclusion=exclusion)
app.add(fp)

fb = bond_force_harmonic(all_info, field)
app.add(fb)

fa = angle_force_harmonic(all_info, field)
app.add(fa)

fd = dihedral_force_amber_cosine(all_info, field)
app.add(fd)

fpair = pygamd.force.lj_coulomb_pair(info=all_info, nonbonded=fn)
fpair.set_divided_factor_VDWELEC('p1', 1.0 / field.defaults.fudge_lj, 1.0 / field.defaults.fudge_qq)
app.add(fpair)

# Isotropic NPT; preserve the original temperature/pressure unit conventions.
Temp = 298.000 * 8.3143 / 1000.0
Pressure = 1.0 / 16.3882449645417
npt = pygamd.integration.npt(info=all_info, group='all', method='mtk', tau=0.2, tauP=2.0,
                             temperature=Temp, pressure=Pressure)
app.add(npt)

zm = pygamd.tinkers.zero_momentum(info=all_info, period=1000)
app.add(zm)

dd = pygamd.dump.data(info=all_info, group='all', file='data_NPT.log', period=100)
app.add(dd)

properties = ['position', 'velocity', 'image', 'type', 'mass', 'charge',
              'bond', 'angle', 'dihedral', 'pair']
xml = pygamd.dump.xml(info=all_info, group='all', file='NPT', period=100000, properties=properties)
app.add(xml)

app.run(200000)
