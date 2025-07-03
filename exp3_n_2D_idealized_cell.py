## General EMI code for any number of cells

from firedrake import *
from irksome import *
from utils.irksome_methods import *
import fractional_step as fs
import time
import os
tsfc_interface.clear_cache()
os.environ["OMP_NUM_THREADS"] = "1"
start_time = time.time()


"""
------------------
Parameters
------------------
"""
# Tissue model
Cm = 1e-8  #(uF/um2)
Cgap = 0.5e-8 #(uF/um2)
Rgap = 45e4 #(KOhm*um2)
sigmai = 4e-4 # (mS/um)
sigmae = 20e-4 # (mS/um)

# Cell model
#Switch the cell model desired.
celullar_model, len_s = ('FHN', 1)
#celullar_model, len_s = ('TTP', 18)

# Simulation
ti = 0
tf = 2
N = 10240
sub_steps = 5
save_steps = N/2

# ti = 0
# tf = 10
# N = 2000
# sub_steps = 5

# OS method
# OS_method="Godunov"
# integrator_1 = 'FE'
# integrator_2 = BackwardEuler()
OS_method="Strang"
integrator_1 = 'Heun'
integrator_2 = PareschiRusso(1 + 1/sqrt(2))

# Change to the target mesh
mesh_lc = '1'
mesh_cells = '2x2'
mesh = Mesh(f"meshes/{mesh_cells}_2D_idealized_cells_lca_{mesh_lc}.msh")
mesh.init()

"""
------------------
Mesh definition
------------------
"""
N_cells = 4
cell1 = 3
dirichlet_bc = 1
dirichlet_bc2 = 2

## Determine gap junctions
cells = [cell1 + i for i in range(N_cells)]
extracellular = 1
boundary_map = {}
cell_map = {}
f = mesh.cell_to_facets

for i in cells:
	s = mesh.cell_subset(i)
	boundaries = set(f.data[s.indices][:,:,1].flatten())
	boundaries.discard(-1)
	for b in boundaries:
		if b not in boundary_map:
			boundary_map[b] = []
		boundary_map[b].append(i)
	cell_map[i] = boundaries

gap_map = {}
lowest_idx = 0
for bound in boundary_map:
	c = boundary_map[bound]
	if len(c) == 1:
		continue
	gap_map[bound] = (lowest_idx, min(c), max(c))
	lowest_idx += 1

n_cells = N_cells
n_gaps = len([x for x in boundary_map if len(boundary_map[x]) > 1])


"""
------------------
Function spaces
------------------
"""
Ue = FunctionSpace(mesh, 'CG', 1)
Ui = VectorFunctionSpace(mesh, 'CG', 1, dim=n_cells)
J = FunctionSpace(mesh, 'CG', 1)
V = VectorFunctionSpace(mesh, 'CG', 1, dim=n_cells)
Wi = VectorFunctionSpace(mesh, 'CG', 1, dim=max(2, n_gaps))
S = TensorFunctionSpace(mesh, 'CG', 1, shape=(n_cells, len_s))
W = MixedFunctionSpace([Ue, Ui, J, V, Wi, S])
w = Function(W, name="w")
ue, ui, j , vn, wn, s= split(w)
pe, pi, tj, t_v, t_w, t_s = TestFunctions(W)
ui = split(ui)
vi = split(vn)
wi = split(wn)
t_v = split(t_v)
pi = split(pi)
t_w = split(t_w)


"""
------------------
EMI equations
------------------
"""
Fpe = inner(sigmae * grad(ue), grad(pe)) * dx(extracellular)
for k in cells:
	Fpe -= inner(j, pe)('+') * dS(k)

Fpi = 0
for k in cells:
	Fpi += inner(sigmai * grad(ui[k - cell1]), grad(pi[k - cell1])) * dx(k)
	Fpi += inner(j, pi[k-cell1])('+') * dS(k)

for bound in gap_map:
	idx, celli, cell2 = gap_map[bound]
	Fpi += inner(j, pi[celli-cell1])('+') * dS(bound) - inner(j, pi[cell2 - cell1])('+') * dS(bound)

Fmem = 0
for k in cells:
	Fmem += ((ui[k-cell1] - ue - vi[k-cell1]) * t_v[k-cell1])('+') * dS(k)
	Fmem += (Dt(vi[k-cell1]) * tj)('+') * dS(k) - (j / Cm * tj)('+') * dS(k)

Fgap = 0
for bound in gap_map:
	idx, celli, cell2 = gap_map[bound]
	Fgap += ((ui[celli - cell1] - ui[cell2 - cell1] - wi[idx]) * t_w[idx])('+') * dS(bound)
	Fgap += (Dt(wi[idx]) * tj)('+') * dS(bound) - (j / Cgap * tj)('+') * dS(bound)


"""
------------------
Boundary conditions
------------------
"""
bc = DirichletBC(W.sub(0), 0, [dirichlet_bc])
bc2 = DirichletBC(W.sub(0), 0, [dirichlet_bc2])


"""
------------------
Cell model
------------------
"""
if celullar_model == 'FHN':
	from utils.cell_models.fitzhugh_nagumo_1961 import fhn as cell, ic_v, ic_s, stim_amplitude
elif celullar_model == 'TTP':
	from utils.cell_models.ten_tusscher_panfilov_2006_endo import ttp as cell, ic_v, ic_s, stim_amplitude
else:
	raise ValueError(f"Unknown cell model: {celullar_model}")

stim_amplitude = [stim_amplitude] * N_cells
# if desired, modify stim_amplitude below here.
stim_amplitude[1:] = [0] * (N_cells - 1)

def cell_model(t, w):
	ti = t.values()[0]
	N_var = w.sub(5).ufl_shape[1]
	out = Function(w)
	for i in range(N_cells):
		subset = mesh.cell_subset(cell1 + i)
		vi = w.sub(3).sub(i)
		Si = w.sub(5)
		si = Function(Si)
		for j in range(N_var):
			si.sub(j).assign(w.sub(5).sub(i*N_var + j))
		dv, ds = cell(ti, vi, si, stim_amplitude[i])
		dv.interpolate(dv, subset=subset)
		out.sub(3).sub(i).assign(dv)
		s2 = Function(si.sub(0))
		for j in range(N_var):
			s2.interpolate(ds.sub(j), subset=subset)
			out.sub(5).sub(i*N_var + j).assign(s2)
	return out

## Initial conditions (from cell model)
w.sub(3).assign(ic_v)
for j in range(n_cells):
	for i in range(len_s):
		w.sub(5).sub(j*len_s + i).assign(ic_s[i])

## Cell model and gap junction equations:
def f_explicit(t, w):
	dw = cell_model(t, w)
	dw.sub(4).assign(-1/Cgap / Rgap * w.sub(4))
	print("--------- CELL MODEL -----------")
	print("t is ", t)
	return dw


"""
------------------
OS implementation
------------------
"""

t = Constant(ti)
dt = Constant((tf-ti)/N)
delta_t = (tf-ti)/N

path_save = "results/data"
fname = (path_save + "/exp3_"+ 
	OS_method+ "_" + 
	celullar_model+ "_" + 
	mesh_cells + 
	"_tf_" + str(tf) + 
	"_dt_" + str(delta_t) + 
	"_N_" + str(N) + 
	"_sub_steps_" + str(sub_steps) +
	".h5"
)

fs.fractional_step(
	[f_explicit, Fpe + Fpi + Fmem + Fgap], 
	dt, w, t, tf, OS_method, {(2,): integrator_2, (1,): integrator_1}, 
	solver_parameters={
		1: {'n_steps': sub_steps}, 
		2: {'solver_parameters': {
			'snes_type': 'ksponly', 
			'ksp_rtol': 1e-7, 
			'pc_type': 'ilu', 
			'pc_factor_shift_type': 'nonzero'}, 
			'bcs': [bc, bc2]
		}},
	save_steps=save_steps,
	fname=fname)

end_time = time.time()
print(f"Time taken: {end_time - start_time:.6f} seconds")


