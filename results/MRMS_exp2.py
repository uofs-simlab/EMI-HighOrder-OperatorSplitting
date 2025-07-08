from firedrake import *
import math
import csv

def format_scientific(value):
	return "{:.3e}".format(value)

def sech(x):
	return 1 / cosh(x)

def get_error(fname, n):
	path_save = "data/exp2/"
	error_list=[fname, n, 0, '-', 0, '-', 0, '-', 0, '-', 0, '-', 0, '-', 0, '-']
	fname_path= path_save+fname
	T=10
	with CheckpointFile(fname_path, 'r') as afile:
		mesh = afile.load_mesh()
		timestepping_history = afile.get_timestepping_history(mesh, "w")
		num_times = len(timestepping_history['index'])
		
		#Mesh definitions
		boundary = 2
		ec_space = 1
		cell1 = 3
		cell2 = 4
		internal_cell_boundary = 4
		gap = 5
		# Define the radius
		x, y = SpatialCoordinate(mesh)
		radius = (x**2 + y**2)**0.5
		annular_region = conditional(And(radius >= 2, radius <= 3.0), 1.0, 0)

		for i in range(T):
			ind = round((i+1)*n/T)
			w = afile.load_function(mesh, "w", idx=ind)
			t = afile.get_attr("/times", str(ind))

			ueExact_expr = 10*ln(radius)*(sech(1 - t) + sech(5 - t))
			ui1Exact_expr = (10/3)*exp(-t)*(3 + exp(1)*ln(1 +exp(2)) + exp(5)*ln(1 + exp(10)) - exp(1)*(ln(exp(2) + exp(2*t)) + exp(4)*ln(exp(10) + exp(2*t))) + 3*exp(t)*ln(radius)*(sech(1 - t) + sech(5 - t)))
			ui2Exact_expr = (10/3)*exp(-t)*(6 + exp(1)*ln(1 +exp(2)) + exp(5)*ln(1 + exp(10)) - exp(1)*(ln(exp(2) + exp(2*t)) + exp(4)*ln(exp(10) + exp(2*t)))) + 10*ln(radius)*(sech(1 - t) + sech(5 - t))
			v1Exact_expr = (10/3)*exp(-t)*(3 + exp(1)*ln(1 +exp(2)) + exp(5)*ln(1 + exp(10)) - exp(1)*(ln(exp(2) + exp(2*t)) + exp(4)*ln(exp(10) + exp(2*t))))
			v2Exact_expr = (10/3)*exp(-t)*(6 + exp(1)*ln(1 +exp(2)) + exp(5)*ln(1 + exp(10)) - exp(1)*(ln(exp(2) + exp(2*t)) + exp(4)*ln(exp(10) + exp(2*t))))
			w12Exact_expr = -10*exp(-t)

			#For ueAprox
			ueAprox = w.sub(0)
			ueExact = Function(ueAprox.function_space()).interpolate(ueExact_expr)
			ue_error = ((ueExact-ueAprox)/(1 + abs(ueExact)))**2
			MRMS_ue_error = assemble(ue_error * dx(ec_space))/assemble(w.sub(0).interpolate(1)* dx(ec_space))
			error_list[2] += (MRMS_ue_error)

			#For ui1Aprox
			u1Aprox = w.sub(1)[0]
			ui1Exact = Function(ueAprox.function_space()).interpolate(ui1Exact_expr)
			ui1_error = ((ui1Exact-u1Aprox)/(1 + abs(ui1Exact)))**2
			MRMS_ui1_error = assemble(annular_region*ui1_error * dx(cell1))/assemble(annular_region*w.sub(0).interpolate(1)* dx(cell1))
			error_list[4] += (MRMS_ui1_error)

			#For ui2Aprox
			u2Aprox = w.sub(1)[1]
			ui2Exact = Function(ueAprox.function_space()).interpolate(ui2Exact_expr)
			ui2_error = ((ui2Exact-u2Aprox)/(1 + abs(ui2Exact)))**2
			MRMS_ui2_error = assemble(annular_region*ui2_error * dx(cell2))/assemble(annular_region*w.sub(0).interpolate(1)* dx(cell2))
			error_list[6] += (MRMS_ui2_error)

			# For v1Aprox
			v1Aprox = w.sub(3)[0]
			v1Exact = Function(ueAprox.function_space()).interpolate(v1Exact_expr)
			v_error = ((v1Exact-v1Aprox)/(1 + abs(v1Exact)))**2
			MRMS_v1_error = assemble(v_error * dS(cell1))/assemble(w.sub(0).interpolate(1)* dS(cell1))
			error_list[8] += (MRMS_v1_error)

			# For vAprox
			v2Aprox = w.sub(3)[1]
			v2Exact = Function(ueAprox.function_space()).interpolate(v2Exact_expr)
			v2_error = ((v2Exact-v2Aprox)/(1 + abs(v2Exact)))**2
			MRMS_v2_error = assemble(v2_error * dS(cell2))/assemble(w.sub(0).interpolate(1)* dS(cell2))
			error_list[10] += (MRMS_v2_error)

			w12Aprox = w.sub(4)
			w12Exact = Function(w12Aprox.function_space()).interpolate(w12Exact_expr)
			w12_error = ((w12Exact-w12Aprox)/(1 + abs(w12Exact)))**2
			MRMS_w12_error = assemble(annular_region*w12_error * dS(gap))/assemble(annular_region*w.sub(0).interpolate(1)* dS(gap))
			error_list[12] += (MRMS_w12_error)

		for i in range(2,13,2):
			error_list[i]=sqrt(error_list[i]/T)

		e_total=0
		for i in range(2,13,2):
			e_total+=(error_list[i]**2)
		error_list[14]=sqrt(e_total)

	return error_list


# Params
mesh_lc = '0.05'
ti = 1/5
tf = 5
#num_steps = [40, 80, 160]
num_steps = [4, 8, 16]

# OS_method="Godunov"
# integrator_1 = 'FE'
# integrator_2 = 'BE'

OS_method='Strang'
integrator_1 = 'Heun'
integrator_2 = 'PR'

h5names = {}
for N in num_steps:
	delta_t = (tf-ti)/N
	filename = f"exp2_{OS_method}_{integrator_1}_{integrator_2}_tf_{tf}_dt_{delta_t}_Mesh_{mesh_lc}_N_{N}.h5"
	h5names[N] = filename

csv_file = f"MRMS_{OS_method}_{integrator_1}_{integrator_2}_exp2.csv"

data = [["File_name", "n", "e_ue","p_ue", "e_u1", "p_u1", "e_u2", 
		"p_u2", "e_v1", "p_v1", "e_v2", "p_v2", "w_12", "p_w12", "e_total", "p_total"]]

for n, fname in h5names.items():
	data_i= get_error(fname, n)
	data.append(data_i)

#Calculate order
for d in range(2, len(h5names)+1):
	for k in range(3, len(data[0]), 2):
		data[d][k] = math.log(data[d][k-1]/data[d-1][k-1])/math.log(data[d-1][1]/data[d][1])

# Format scientific notation for errors
for d in range(1, len(h5names)+1):
	for k in range(2, len(data[d]), 2):
		if data[d][k] != '-':
			data[d][k] = format_scientific(data[d][k])

with open(csv_file, mode='w', newline='') as file:
	writer = csv.writer(file)
	writer.writerows(data)

print("Error CSV file created successfully")
