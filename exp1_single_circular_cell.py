from firedrake import *
from irksome import *
from utils.irksome_methods import *
import fractional_step as fs
import argparse
from pathlib import Path
import time
import os
os.environ["OMP_NUM_THREADS"] = "1"

start_time = time.time()

parser = argparse.ArgumentParser(description="Run the single circular-cell experiment.", allow_abbrev=False)
parser.add_argument("--steps", type=int, default=160)
parser.add_argument("--strang", action="store_true", help="use the published Strang/Heun/PR methods")
parser.add_argument("--mesh", type=Path)
parser.add_argument("--output", type=Path)
# Firedrake reads PETSc options from the same command line.
args, _ = parser.parse_known_args()

mesh_lc = '0.05'
mesh = Mesh(str(args.mesh or f"meshes/single_circular_cell_lca_{mesh_lc}.msh"))


N = args.steps
ti = 1/2
tf = 3

"""
------------------
Parameters
------------------
"""
# Cell model
v_rest = 0
Rm = 1
Cm = 1
# Tissue model
sigmae = 1
sigmai = 1

"""
------------------
Function spaces
------------------
"""
Ue = FunctionSpace(mesh, 'CG', 1)
Ui = FunctionSpace(mesh, 'CG', 1)
I = FunctionSpace(mesh, 'CG', 1)
V = FunctionSpace(mesh, 'CG', 1)
W = Ue * Ui * I * V
w = Function(W, name="w")
ue, ui, i, vn = split(w)
t_ue, t_ui, t_i, t_v = TestFunctions(W)

"""
------------------
Mesh definition
------------------
"""
boundary = 2
ec_space = 1
cell1 = 3
ic_boundary = 4

t = Constant(ti)
x, y = SpatialCoordinate(mesh)
radius = sqrt(x**2 + y**2)

"""
------------------
EMI equations
------------------
"""
F_emi = inner(sigmae * grad(ue), grad(t_ue)) * dx(ec_space) - inner(i, t_ue)('-') * dS(cell1) + \
	inner(sigmai * grad(ui), grad(t_ui)) * dx(cell1) + inner(i, t_ui)('-') * dS(cell1) + \
	((ui - ue - vn) * t_v)('-') * dS(cell1) + \
	(Dt(vn) * t_i)('-') * dS(cell1) - ((i / Cm) * t_i)('-') * dS(cell1)

"""
------------------
Initial conditions
------------------
"""
w.sub(3).assign(-(1/2)*exp(-ti)*(-6 + sin(ti**2))) #V
w.sub(2).assign(-exp(-ti)*ti*cos(ti**2)) #i
w.sub(1).interpolate((1/2)*exp(-ti)*(6 + 6*ti*cos(ti**2)*ln(radius) - sin(ti**2))) #Ui
w.sub(0).interpolate(3*exp(-ti)*ti*cos(ti**2)*ln(radius)) #Ue

"""
------------------
Boundary conditions
------------------
"""
# Ue
r_boundary = 4
r2_bc = 3*exp(-t)*t*cos(t**2)*ln(r_boundary)
bc = DirichletBC(W.sub(0), r2_bc, [boundary])

# Ui1
r_inner = 1
r0_bc = (1/2)*exp(-t)*(6 + 6*t*cos(t**2)*ln(r_inner) - sin(t**2))
bc1 = DirichletBC(W.sub(1), r0_bc, [ic_boundary])

"""
------------------
Cell model
------------------
"""
def f_explicit(t, w):
	dw = Function(w)
	dw.assign(0)
	dw.sub(3).assign((-1/(Cm *Rm))*(w.sub(3)- v_rest))
	return dw

"""
------------------
OS implementation
------------------
"""

# Implicit Methods
irksome_IM ={
	'BE' : BackwardEuler(),
	'PR' : PareschiRusso(1 + 1/sqrt(2)), # 'SDIRK2O2 L-stable'
	'PR2' : PareschiRusso(1 - 1/sqrt(2)),
	'AP' : AscherPetzold(1 - 1/sqrt(2)), # 'SDIRK2O2' S-stable L-stable
	'AP2' : AscherPetzold(1 + 1/sqrt(2)),
	'Alex' : Alexander(), # 'SDIRK3O3 S-stable - L-stable'
	'HNW' : HairerNorsettWanner(), # 'SDIRK2O3 - L-stable'
	'PRO3': PareschiRusso3(), # 'SDIRK4O3 L-stable'
	'HW' : HairerWanner(), # 'SDIRK5O4 L-stable'
	'Cor': Crouzeix(), # 'SDIRK3O4 A-stable'
}

OS_method="Godunov"
integrator_1 = 'FE'
integrator_2 = 'BE'

if args.strang:
	OS_method="Strang"
	integrator_1 = 'Heun'
	integrator_2 = 'PR'

# #integrator_2 = 'Alex'
# #integrator_2 = 'AP'
# integrator_2 = 'AP2'

#OS_method="R3"
#integrator_1 = 'RK3'
#integrator_2 = 'PRO3'
#integrator_2 = 'HNW'
#integrator_2 = 'Alex'

# OS_method="Y4"
# integrator_1 = 'RK4'
# integrator_2 = 'HW'

dt = Constant((tf-ti)/N)
delta_t = (tf-ti)/N #For print purposes
path_save="results/data/"
fname = path_save+ f"/exp1_{OS_method}_{integrator_1}_{integrator_2}_tf_{tf}_dt_{delta_t}_Mesh_{mesh_lc}_N_{N}.h5"

if args.output is not None:
	fname = str(args.output)

#GMRES for general linear systems
solver_parameters = {
	'snes_type': 'ksponly',
	'ksp_rtol': 1e-12,
	'ksp_atol': 1e-10,
	'pc_type': 'ilu',
	'pc_factor_shift_type': 'nonzero',}

# solver_parameters = {
# 	'snes_type': 'ksponly',
# 	'ksp_type': 'preonly',
# 	'pc_type': 'lu',}

fs.fractional_step(
	[f_explicit, F_emi],
	dt, w, t, tf, OS_method, {(2,): irksome_IM[integrator_2], (1,): integrator_1}, 
	solver_parameters={2: {'solver_parameters': solver_parameters, 
		'bcs': [bc, bc1]}},
	fname=fname)

end_time = time.time()
print(f"Time taken: {end_time - start_time:.6f} seconds")
