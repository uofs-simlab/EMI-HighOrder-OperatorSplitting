from firedrake import *
import firedrake.utils as utils

class FixAtPointBC(DirichletBC):
	def __init__(self, V, g, sub_domain, bc_point):
		super().__init__(V, g, sub_domain)
		self.bc_point = bc_point

	@utils.cached_property
	def nodes(self):
		V = self.function_space()

		x_sc = SpatialCoordinate(V.mesh())
		point_dist = interpolate(sqrt(dot(x_sc - self.bc_point, x_sc - self.bc_point)), V)

		with point_dist.dat.vec as v:
			min_index, min_value = v.min()
			assert min_value < 1e-14

			v.zeroEntries()
			v.setValue(min_index, 1.0)

		nodes, = np.nonzero(point_dist.dat.data_ro_with_halos)
		assert len(nodes) <= 1
		nodes = np.asarray([nodes[0]] if (len(nodes) > 0) else [], dtype=int)

		nodes_lgmap = V.dof_dset.lgmap.applyInverse([min_index])
		nodes_lgmap = nodes_lgmap[nodes_lgmap >= 0]
		assert len(nodes_lgmap) <= 1

		assert set(nodes) == set(nodes_lgmap)
		return nodes
