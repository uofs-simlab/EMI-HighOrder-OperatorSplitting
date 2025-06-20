from firedrake import *
from firedrake_bc_utils import *
from irksome import *
from irksome_methods import *
import fractional_step as fs
import time
import os
os.environ["OMP_NUM_THREADS"] = "1"

start_time = time.time()

# Change to the target mesh
mesh_lc = '0.05'
mesh = Mesh(f"meshes/two_semicircular_cells_{mesh_lc}.msh")

"""
------------------
Parameters
------------------
"""
#Cell model
v_rest = 0
Rm = 1
Cm = 1
C12 =1
Rgap =1
#Tissue model
sigmae = 1
sigmai = 1

"""
------------------
Function spaces
------------------
"""
Ue = FunctionSpace(mesh, 'CG', 1)
Ui = VectorFunctionSpace(mesh, 'CG', 1, dim=2)
J = VectorFunctionSpace(mesh, 'CG', 1, dim=3)
V = VectorFunctionSpace(mesh, 'CG', 1, dim=2)
Wi = FunctionSpace(mesh, 'CG', 1)
W = Ue * Ui * J * V * Wi
w = Function(W, name="w")
ue, ui, j, vn, wn = split(w)
t_ue, t_ui, t_j, t_v, t_w = TestFunctions(W)
ui1, ui2 = split(ui)
t_ui1, t_ui2 = split(t_ui)
v1, v2 = split(vn)
t_v1, t_v2 = split(t_v)
j1, j2, j12 = split(j)
t_j1, t_j2, t_j12 = split(t_j)

"""
------------------
Mesh definition
------------------
"""
boundary = 2
ec_space = 1
cell1 = 3
cell2 = 4
gap = 5
ic_boundary_cell1 = 6
ic_boundary_cell2 = 7

ti = 1/5
t = Constant(ti)
x, y = SpatialCoordinate(mesh)
radius = sqrt(x**2 + y**2)

"""
------------------
EMI equations
------------------
"""
F_emi = inner(sigmae * grad(ue), grad(t_ue)) * dx(ec_space) - inner(j1, t_ue)('-') * dS(cell1) - inner(j2, t_ue)('-') * dS(cell2) + \
	inner(sigmai * grad(ui1), grad(t_ui1)) * dx(cell1) + inner(j1, t_ui1)('-')  * dS(cell1) + inner(j12, t_ui1)('-') * dS(gap) + \
	inner(sigmai * grad(ui2), grad(t_ui2)) * dx(cell2) + inner(j2, t_ui2)('-')  * dS(cell2) - inner(j12, t_ui2)('-') * dS(gap) + \
	((ui1 - ue - v1) * t_v1)('-') * dS(cell1) + \
	((ui2 - ue - v2) * t_v2)('-') * dS(cell2) + \
	((ui1 - ui2 - wn) * t_w)('-') * dS(gap) + \
	(Dt(v1) * t_j1)('-') *dS(cell1) - (j1 / Cm * t_j1)('-') * dS(cell1) + \
	(Dt(v2) * t_j2)('-') * dS(cell2) - (j2 / Cm * t_j2)('-') * dS(cell2) + \
	(Dt(wn) * t_j12)('-') * dS(gap) - (j12 / C12 * t_j12)('-') * dS(gap)

"""
------------------
Initial conditions
------------------
"""
def sech(x):
	return 1 / cosh(x)

w.sub(4).assign(-10*exp(-ti)) #W
w.sub(3).interpolate(as_vector([
		(10/3)*exp(-ti)*(3 + exp(1)*ln(1 +exp(2)) + exp(5)*ln(1 + exp(10)) - exp(1)*(ln(exp(2) + exp(2*ti)) + exp(4)*ln(exp(10) + exp(2*ti)))),
		(10/3)*exp(-ti)*(6 + exp(1)*ln(1 +exp(2)) + exp(5)*ln(1 + exp(10)) - exp(1)*(ln(exp(2) + exp(2*ti)) + exp(4)*ln(exp(10) + exp(2*ti))))
	])) #V1, V2
w.sub(2).interpolate(as_vector([(1/3)*(-10*sech(1 - ti) - 10*sech(5 - ti)), (1/3)*(-10*sech(1 - ti) - 10*sech(5 - ti)), 0])) #Im1 Im2 Im12
w.sub(1).interpolate(as_vector([
		(10/3)*exp(-ti)*(3 + exp(1)*ln(1 +exp(2)) + exp(5)*ln(1 + exp(10)) - exp(1)*(ln(exp(2) + exp(2*ti)) + exp(4)*ln(exp(10) + exp(2*ti))) + 3*exp(ti)*ln(radius)*(sech(1 - ti) + sech(5 - ti))),
		(10/3)*exp(-ti)*(6 + exp(1)*ln(1 +exp(2)) + exp(5)*ln(1 + exp(10)) - exp(1)*(ln(exp(2) + exp(2*ti)) + exp(4)*ln(exp(10) + exp(2*ti)))) + 10*ln(radius)*(sech(1 - ti) + sech(5 - ti))
	])) #Ui1, Ui2
w.sub(0).interpolate(10*ln(radius)*(sech(1 - ti) + sech(5 - ti)))#Ue

"""
------------------
Boundary conditions
------------------
"""
r_boundary = 4
r2_bc = 10*ln(r_boundary)*(sech(1 - t) + sech(5 - t))
r_inner = 1
r01_bc = as_vector([(10/3)*exp(-t)*(3 + exp(1)*ln(1 +exp(2)) + exp(5)*ln(1 + exp(10)) - exp(1)*(ln(exp(2) + exp(2*t)) + exp(4)*ln(exp(10) + exp(2*t))) + 3*exp(t)*ln(r_inner)*(sech(1 - t) + sech(5 - t))), 0])
r02_bc = as_vector([0, (10/3)*exp(-t)*(6 + exp(1)*ln(1 +exp(2)) + exp(5)*ln(1 + exp(10)) - exp(1)*(ln(exp(2) + exp(2*t)) + exp(4)*ln(exp(10) + exp(2*t)))) + 10*ln(r_inner)*(sech(1 - t) + sech(5 - t))])
bc = DirichletBC(W.sub(0), r2_bc, [boundary])
bc1 = DirichletBC(W.sub(1), r01_bc, [ic_boundary_cell1])
bc2 = DirichletBC(W.sub(1), r02_bc, [ic_boundary_cell2])

bc3 = FixAtPointBC(W.sub(4), -10*exp(-t), [gap], [0, 1])
bc4 = FixAtPointBC(W.sub(4), -10*exp(-t), [gap], [0, -1])

"""
------------------
Cell model
------------------
"""
def f_explicit(t, w):
	dw = Function(w)
	dw.assign(0)
	dw.sub(3).interpolate((-1/(Cm *Rm))*(w.sub(3)- as_vector([v_rest,v_rest])))
	dw.sub(4).assign((-1/(C12*Rgap))*w.sub(4))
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

# OS_method="Strang"
# integrator_1 = 'Heun'
# #integrator_2 = 'Alex'
# #integrator_2 = 'PR2'
# #integrator_2 = 'AP'
# integrator_2 = 'AP2'

# OS_method="R3"
# integrator_1 = 'RK3'
# integrator_2 = 'PRO3'
# #integrator_2 = 'HNW'
# #integrator_2 = 'Alex'

# OS_method="Y4"
# integrator_1 = 'RK4'
# integrator_2 = 'HW'

N = 160
tf = 5
dt = Constant((tf-ti)/N)
delta_t = (tf-ti)/N #For print purposes

path_save="results/data/"
fname = path_save+ f"/exp2_{OS_method}_{integrator_1}_{integrator_2}_tf_{tf}_dt_{delta_t}_Mesh_{mesh_lc}_N_{N}.h5"

#GMRES for general linear systems
solver_parameters = {
	'snes_type': 'ksponly',
	'ksp_rtol': 1e-12,
	'ksp_atol': 1e-10,
	'pc_type': 'ilu',
	'pc_factor_shift_type': 'nonzero',}

fs.fractional_step(
    [f_explicit, F_emi],
    dt, w, t, tf, OS_method, {(2,): irksome_IM[integrator_2], (1,): integrator_1}, 
    solver_parameters={2: {'solver_parameters': solver_parameters, 
        'bcs': [bc, bc1, bc2, bc3, bc4]}},
    fname=fname)

end_time = time.time()
print(f"Time taken: {end_time - start_time:.6f} seconds")
