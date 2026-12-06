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

# [CuPy-native MVP] device-data PRODUCER: CuInfo (CuPy).  read(..., backend="cupy")
# (the default and only supported backend) parses the XML/MST on host (NumPy) and
# builds the CuPy-native CuInfo layer (info.cu); info.d_* alias the CuInfo CuPy
# buffers.  No numba.  Topology (bond/angle/dihedral) and multipole device data
# are not part of the MVP and raise NotImplementedError.
from pygamd import snapshots
import numpy as np

# read a snapshot file with certain format
class read:
	# backend="cupy" (default) builds the CuPy-native CuInfo device-data layer
	# (info.cu) and is the only supported runtime backend in this package.
	# Legacy backend="numba" has been removed instead of kept as a fallback.
	def __init__(self, filename, backend="cupy"):
		file_array=filename.split(".")
		if file_array[len(file_array)-1]=="mst":
			self.data = snapshots.read_mst.read_mst(filename)
		elif file_array[len(file_array)-1]=="xml":
			self.data = snapshots.read_xml.read_xml(filename)
		self.compute_properties = {'temperature':False, 'pressure':False, 'momentum':False, 'potential':False, 'stress_tensor':False}
		self.variant = {'position':True, 'velocity':True, 'type':False, 'mass':False, 'image':True, 'box':False, 
						'charge':False, 'body':False, 'diameter':False, 'init':True, 'cris':True,
						'force':True, 'potential':True, 'virial':True, 'pair':False, 'bond':False, 'angle':False, 'dihedral':False}
		# system information
		self.npa = int(self.data.num_particles)
		self.pitch = (self.npa + (16 - (self.npa & 15)))
		self.dt=0.001
		self.timestep = self.data.timestep
		self.dimension = self.data.dimension
		
		self.particle_set = []
		self.comp_info = []
		self.plist = []
		self.typemap=[]
		
		self.charge = None
		self.body = None
		self.diameter = None
		self.molecule = None
		self.init = None
		self.cris = None
		self.orientation = None
		self.quaternion = None
		self.inert = None
		
		
		self.pair = None
		self.bond = None
		self.angle = None
		self.dihedral = None
		self.vsite = None
		self.multipole=None
		
		
		# host arrays		
		self.pos = np.zeros([self.npa, 4], dtype=np.float32)
		self.vel = np.zeros([self.npa, 4], dtype=np.float32)
		self.image = np.zeros([self.npa, 3], dtype=np.int32)
		self.box = np.asarray(self.data.box, dtype=np.float32)
		self.tag = np.zeros(self.npa, dtype=np.int32)
		self.rtag = np.zeros(self.npa, dtype=np.int32)
		
		
		for i in range(0, self.npa):
			pix = self.data.position[i][0]
			piy = self.data.position[i][1]
			piz = self.data.position[i][2]

			if self.dimension == 3:
				if pix<-self.box[0]/2.0:
					pix += 0.0001
					print("Warning, correct the coordinate of particle "+str(i)+" with "+str(pix)+" outside box in x diction!")
				elif pix>=self.box[0]/2.0:
					pix -= 0.0001
					print("Warning, correct the coordinate of particle "+str(i)+" with "+str(pix)+" outside box in x diction!")
				elif piy<-self.box[1]/2.0:
					piy += 0.0001
					print("Warning, correct the coordinate of particle "+str(i)+" with "+str(piy)+" outside box in y diction!")
				elif piy>=self.box[1]/2.0:
					piy -= 0.0001
					print("Warning, correct the coordinate of particle "+str(i)+" with "+str(piy)+" outside box in y diction!")
				elif piz<-self.box[2]/2.0:
					piz += 0.0001
					print("Warning, correct the coordinate of particle "+str(i)+" with "+str(piz)+" outside box in z diction!")
				elif piz>=self.box[2]/2.0:
					piz -= 0.0001
					print("Warning, correct the coordinate of particle "+str(i)+" with "+str(piz)+" outside box in z diction!")

				if pix<-self.box[0]/2.0 or pix>=self.box[0]/2.0 or piy<-self.box[1]/2.0 or piy>=self.box[1]/2.0 or piz<-self.box[2]/2.0 or piz>=self.box[2]/2.0:
					raise RuntimeError('Error, particle '+str(i)+' out of box!')
			elif self.dimension == 2:
				if pix<-self.box[0]/2.0:
					pix += 0.0001
					print("Warning, correct the coordinate of particle "+str(i)+" with "+str(pix)+" outside box in x diction!")
				elif pix>=self.box[0]/2.0:
					pix -= 0.0001
					print("Warning, correct the coordinate of particle "+str(i)+" with "+str(pix)+" outside box in x diction!")
				elif piy<-self.box[1]/2.0:
					piy += 0.0001
					print("Warning, correct the coordinate of particle "+str(i)+" with "+str(piy)+" outside box in y diction!")
				elif piy>=self.box[1]/2.0:
					piy -= 0.0001
					print("Warning, correct the coordinate of particle "+str(i)+" with "+str(piy)+" outside box in y diction!")
				elif piz != 0.0:
					piz = 0.0
					print("Warning, correct the coordinate of particle "+str(i)+" with "+str(piz)+" not zero in z diction!")

				if pix<-self.box[0]/2.0 or pix>=self.box[0]/2.0 or piy<-self.box[1]/2.0 or piy>=self.box[1]/2.0:
					raise RuntimeError('Error, particle '+str(i)+' out of box!')

			self.pos[i][0] = pix
			self.pos[i][1] = piy
			self.pos[i][2] = piz

			type_i = self.data.type[i]
			type_id = self.add_name_to_id(type_i)
			self.pos[i][3] = np.float32(type_id)
			self.tag[i] = i 
			self.rtag[i] = i

		for i in range(0, self.npa):
			if len(self.data.velocity)==self.npa:
				self.vel[i][0] = self.data.velocity[i][0]
				self.vel[i][1] = self.data.velocity[i][1]
				self.vel[i][2] = self.data.velocity[i][2]
			if len(self.data.mass)==self.npa:
				self.vel[i][3] = self.data.mass[i]
			else:
				self.vel[i][3] = 1.0

		if len(self.data.image)==self.npa:
			for i in range(0, self.npa):
				self.image[i][0] = self.data.image[i][0]
				self.image[i][1] = self.data.image[i][1]
				self.image[i][2] = self.data.image[i][2]
				
		if len(self.data.charge)==self.npa:
			self.charge = np.zeros(self.npa, dtype=np.float32)
			for i in range(0, self.npa):
				self.charge[i] = self.data.charge[i]

		if len(self.data.body)==self.npa:
			self.body = np.zeros(self.npa, dtype=np.int32)
			for i in range(0, self.npa):
				self.body[i] = self.data.body[i]

		if len(self.data.diameter)==self.npa:
			self.diameter = np.zeros(self.npa, dtype=np.float32)
			for i in range(0, self.npa):
				self.diameter[i] = self.data.diameter[i]

		if len(self.data.molecule)==self.npa:
			self.molecule = np.zeros(self.npa, dtype=np.int32)
			for i in range(0, self.npa):
				self.molecule[i] = self.data.molecule[i]

		if len(self.data.init)==self.npa:
			self.init = np.zeros(self.npa, dtype=np.int32)
			for i in range(0, self.npa):
				self.init[i] = self.data.init[i]				

		if len(self.data.cris)==self.npa:
			self.cris = np.zeros(self.npa, dtype=np.int32)
			for i in range(0, self.npa):
				self.cris[i] = self.data.cris[i]
				
		if len(self.data.orientation)==self.npa:
			self.orientation = np.zeros([self.npa, 3], dtype=np.float32)
			for i in range(0, self.npa):
				self.orientation[i][0] = self.data.orientation[i][0]
				self.orientation[i][1] = self.data.orientation[i][1]
				self.orientation[i][2] = self.data.orientation[i][2]

		if len(self.data.quaternion)==self.npa:
			self.quaternion = np.zeros([self.npa, 4], dtype=np.float32)
			for i in range(0, self.npa):
				self.quaternion[i][0] = self.data.quaternion[i][0]
				self.quaternion[i][1] = self.data.quaternion[i][1]
				self.quaternion[i][2] = self.data.quaternion[i][2]
				self.quaternion[i][3] = self.data.quaternion[i][3]

		if len(self.data.inert)==self.npa:
			self.inert = np.zeros([self.npa, 3], dtype=np.float32)
			for i in range(0, self.npa):
				self.inert[i][0] = self.data.inert[i][0]
				self.inert[i][1] = self.data.inert[i][1]
				self.inert[i][2] = self.data.inert[i][2]
				
		self.force = np.zeros([self.npa, 3], dtype=np.float32)
		self.virial_potential = np.zeros([self.npa, 2], dtype=np.float32)
		self.ntypes=len(self.typemap)
		
		# --- core particle device arrays (CuPy-native CuInfo) -----------------
		# The canonical particle buffers are CuPy device arrays owned by a CuInfo
		# device-data layer (host NumPy -> cupy.asarray, dtype-normalized).
		# info.d_* alias the CuInfo CuPy buffers; RawPair / RawNVT / clist / nlist /
		# chare / dump all consume CuPy directly.  "numba" backend is unsupported.
		if backend != "cupy":
			raise NotImplementedError(
				"pygamd.snapshot.read only supports backend='cupy' (CuInfo CuPy-native "
				"device data) in this MVP; the Numba uploader was removed.  Got %r." % (backend,))
		self.backend = "cupy"
		from pygamd.backend.cupy.info import CuInfo
		self.cu = CuInfo(self.npa, pos=self.pos, vel=self.vel,
		                 force=self.force, virial_potential=self.virial_potential,
		                 image=self.image, box=self.box, tag=self.tag, rtag=self.rtag)
		self.is_cuinfo = True
		_cp = self.cu.cp
		# info.d_* are the CuInfo CuPy arrays (same device buffers).
		self.d_pos = self.cu.d_pos
		self.d_box = self.cu.d_box
		self.d_image = self.cu.d_image
		self.d_vel = self.cu.d_vel
		self.d_force = self.cu.d_force
		self.d_virial_potential = self.cu.d_virial_potential
		self.d_tag = self.cu.d_tag
		self.d_rtag = self.cu.d_rtag
		self.d_velo = None

		self.d_charge = None
		self.d_body = None
		self.d_diameter = None
		self.d_molecule = None
		self.d_init = None
		self.d_cris = None
		self.d_orientation = None
		self.d_quaternion = None
		self.d_inert = None
        
        
		self.d_multipole = None

		# Optional per-particle fields: registered as first-class CuInfo fields
		# (info.cu.d_<name>) AND aliased onto the snapshot (info.d_<name>) for
		# dump compatibility.  All CuPy-native (cu.add_field), no Numba.
		if len(self.data.charge)==self.npa:
			self.d_charge = self.cu.add_field("charge", self.charge)

		if len(self.data.body)==self.npa:
			self.d_body = self.cu.add_field("body", self.body)

		if len(self.data.diameter)==self.npa:
			self.d_diameter = self.cu.add_field("diameter", self.diameter)

		if len(self.data.molecule)==self.npa:
			self.d_molecule = self.cu.add_field("molecule", self.molecule)

		if len(self.data.init)==self.npa:
			self.d_init = self.cu.add_field("init", self.init)

		if len(self.data.cris)==self.npa:
			self.d_cris = self.cu.add_field("cris", self.cris)

		if len(self.data.orientation)==self.npa:
			self.d_orientation = self.cu.add_field("orientation", self.orientation)

		if len(self.data.quaternion)==self.npa:
			self.d_quaternion = self.cu.add_field("quaternion", self.quaternion)

		if len(self.data.inert)==self.npa:
			self.d_inert = self.cu.add_field("inert", self.inert)

		# --- topology (bond / angle / dihedral): CuPy-native data layer -------
		# Stored in CuInfo as tag-based AND index-based int32 arrays + type ids
		# (see backend/cupy/info.py CuTopology).  info.bond/.angle/.dihedral keep
		# the raw host entry lists (.bonds/.angles/.dihedrals) for dump roundtrip.
		# NOTE: this is data only -- RawBond/RawAngle/RawDihedral forces are a
		# later migration step.  vsite is parsed but kept host-only this round.
		if len(self.data.pair) > 0:
			self.pair = self.cu.add_topology("pair", self.data.pair, self.rtag)
			self.pair.pairs = self.data.pair
		if len(self.data.bond) > 0:
			self.bond = self.cu.add_topology("bond", self.data.bond, self.rtag)
			self.bond.bonds = self.data.bond
		if len(self.data.angle) > 0:
			self.angle = self.cu.add_topology("angle", self.data.angle, self.rtag)
			self.angle.angles = self.data.angle
		if len(self.data.dihedral) > 0:
			self.dihedral = self.cu.add_topology("dihedral", self.data.dihedral, self.rtag)
			self.dihedral.dihedrals = self.data.dihedral
		if len(getattr(self.data, "vsite", [])) > 0:
			# vsite parsed but not yet a device topology block (noted in inventory)
			self.vsite = self.data.vsite

	# add type name and convert it to type index		
	def add_name_to_id(self, typename):
		for i in range(0, len(self.typemap)):
			if self.typemap[i] == typename:
				return i
		self.typemap.append(typename)
		return len(self.typemap)-1

	# convert type name to type index		
	def convert_name_to_id(self, typename):
		for i in range(0, len(self.typemap)):
			if self.typemap[i] == typename:
				return i
		raise RuntimeError('Error! type '+typename+' is not existed')
		

	def find_particle_set(self, group):
		for i in self.particle_set:
			if i.group==group:
				return i
			
	# find an existed comp_info with same group
	def find_comp_info(self, group):
		for i in self.comp_info:
			if i.group==group:
				return i
			
	def find_plist(self, rcut, exclusion, *, tiles=False):
		for i in self.plist:
			if i.rcut>=rcut and i.exclusion==exclusion and getattr(i, 'tiles', False) == tiles:
				return i

	def init_multipole_data(self):
		# multipole is DEFERRED to the multipole-force stage (Plan B): it is
		# derived data (computed from type+position by the archived Numba
		# multipole_data builder), not a stored per-particle field, and there is
		# no multipole force in the CuPy main line yet.  Not restored this round.
		raise NotImplementedError(
			"multipole is deferred to the multipole force stage "
			"(not part of the CuInfo full-fields data layer).")


# CuPy-native read entry point (== read(filename, backend="cupy")).  Returns a
# snapshot whose core particle data is a CuInfo CuPy device-data layer (info.cu);
# this is the dynamics main line consumed by RawPair / RawNVT.
def read_cupy(filename):
	return read(filename, backend="cupy")

