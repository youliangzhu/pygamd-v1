import pygamd
from pathlib import Path
from pygamd.forcefields.force_field_martini_itp import (
    itp_force_field, read_snapshot, LJ_coulomb_shift_force,
    bond_force_harmonic, angle_force_harmonic_cos,
)

ROOT = Path(__file__).resolve().parent
all_info = read_snapshot(ROOT / 'dppc_bilayer.xml', charge_units='galamost')
app = pygamd.application.dynamics(info=all_info, dt=0.02, sort=True)
app.psort.period = 500

field = itp_force_field([ROOT / 'martini_v2.0.itp', ROOT / 'martini_v2.0_lipids.itp'], molecules=['DPPC', 'W']).validate(all_info)
fn = LJ_coulomb_shift_force(all_info, field, rcut=1.2, rshift=0.9, epsilonr=15.0, exclusion=['bond'])
app.add(fn)

fb = bond_force_harmonic(all_info, field)
app.add(fb)

fa = angle_force_harmonic_cos(all_info, field)
app.add(fa)

Temp = 318.000 * 8.3143 / 1000.0
nvt = pygamd.integration.nvt(info=all_info, group='all', method='nh', tau=0.5, temperature=Temp)
app.add(nvt)

zm = pygamd.tinkers.zero_momentum(info=all_info, period=100000)
app.add(zm)

dd = pygamd.dump.data(info=all_info, group='all', file='data.log', period=1000)
app.add(dd)

properties = ['position', 'velocity', 'image', 'type', 'mass', 'charge', 'bond', 'angle']
xml = pygamd.dump.xml(info=all_info, group='all', file='p', period=100000, properties=properties)
app.add(xml)

app.run(1000000)
