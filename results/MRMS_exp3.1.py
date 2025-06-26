from firedrake import *
import math
import csv

def format_scientific(value):
	return "{:.3e}".format(value)

def get_error(fname, n):
	path_save = "data/"
	error_list = [fname, n, 0, '-', 0, '-', 0, '-', 0, '-', 0, '-', 0, '-', 0, '-']
	fname_path = path_save+fname
	ref_fname_path = path_save + "exp3_Godunov_FHN_2x1_tf_2_dt_0.0001953125_N_10240_sub_steps_5.h5"
	N_ref=10240
	T=10

	with CheckpointFile(fname_path, 'r') as ref_file:
		mesh = ref_file.load_mesh()
		timestepping_history_ref_file = ref_file.get_timestepping_history(mesh, "w")
		num_times_ref_file = len(timestepping_history_ref_file['index'])
		
	with CheckpointFile(fname_path, 'r') as test_file:
		timestepping_history = test_file.get_timestepping_history(mesh, "w")
		num_times = len(timestepping_history['index'])
		
		#Mesh definitions
		N_cells = 2
		cell1 = 3
		dirichlet_bc = 1
		dirichlet_bc2 = 2
		# Define the radius
		x, y = SpatialCoordinate(mesh)

		for i in range(T):
			ind = round((i+1)*n/T)
			w = test_file.load_function(mesh, "w", idx=ind)
			t = test_file.get_attr("/times", str(ind))

			ueExact_expr = 3*exp(-t)*t*cos(t**2)*ln(radius)
			uiExact_expr = (1/2)*exp(-t)*(6 + 6*t*cos(t**2)*ln(radius) - sin(t**2))
			vExact_expr = -(1/2)*exp(-t)*(-6 + sin(t**2))
			iExact_expr = -exp(-t)*t*cos(t**2)

			#For ueAprox
			ueAprox = w.sub(0)
			ueExact_expr = 3*exp(-t)*t*cos(t**2)*ln(radius)
			ueExact = Function(ueAprox.function_space()).interpolate(ueExact_expr)
			ue_error = ((ueExact-ueAprox)/(1 + abs(ueExact)))**2
			MRMS_ue_error = assemble(ue_error * dx(ec_space))/assemble(w.sub(0).interpolate(1)* dx(ec_space))
			error_list[2] += (MRMS_ue_error)

			#For uiAprox
			uiAprox = w.sub(1)
			uiExact = Function(uiAprox.function_space()).interpolate(uiExact_expr)
			ui_error = ((uiExact-uiAprox)/(1 + abs(uiExact)))**2
			MRMS_ui_error = assemble(ui_error * dx(cell1))/assemble(w.sub(0).interpolate(1)* dx(cell1))
			error_list[4] += (MRMS_ui_error)

			# For vAprox
			vAprox = w.sub(3)
			vExact = Function(vAprox.function_space()).interpolate(vExact_expr)
			v_error = ((vExact-vAprox)/(1 + abs(vExact)))**2
			MRMS_v_error = assemble(v_error * dS(cell1))/assemble(w.sub(0).interpolate(1)* dS(cell1))
			error_list[6] += (MRMS_v_error)

		for i in range(2,7,2):
			error_list[i]=sqrt(error_list[i]/T)

		e_total=0
		for i in range(2,7,2):
			e_total+=(error_list[i]**2)
		error_list[8]=sqrt(e_total)

	return error_list


# Params
mesh_lc = '0.05'
ti=1/2
tf=7/2
num_steps = [10, 20, 40, 80, 160, 320]

OS_method="Godunov"
integrator_1 = 'FE'
integrator_2 = 'BE'

# OS_method='Strang'
# integrator_1 = 'Heun'
# #integrator_2 = 'Alex'
# integrator_2='AP'
# #integrator_2 = 'PR2'

h5names = {}
for N in num_steps:
	delta_t = (tf-ti)/N
	filename = f"exp2_{OS_method}_{integrator_1}_{integrator_2}_tf_{tf}_dt_{delta_t}_Mesh_{mesh_lc}_N_{N}.h5"
	h5names[N] = filename

csv_file = f"MRMS_{OS_method}_{OS_method}_{integrator_1}_{integrator_2}_exp1.csv"

data = [["File_name", "n", "e_ue","p_ue", "e_u1", "p_u1", "e_u2", 
		"p_u2", "e_v1", "p_v1", "e_v2", "p_v2", "w_12", "p_w12", "e_total", "p_total"]]

for n, fname in h5names.items():
	data_i= get_error(fname, n)
	data.append(data_i)

#Calculate order
for d in range(2,len(h5names)+1):
	data[d][3] = math.log(data[d][2]/data[d-1][2])/math.log(data[d-1][1]/data[d][1]) #ue
	data[d][5] = math.log(data[d][4]/data[d-1][4])/math.log(data[d-1][1]/data[d][1]) #ui
	data[d][7] = math.log(data[d][6]/data[d-1][6])/math.log(data[d-1][1]/data[d][1]) #v
	data[d][9] = math.log(data[d][8]/data[d-1][8])/math.log(data[d-1][1]/data[d][1]) #v


with open(csv_file, mode='w', newline='') as file:
	writer = csv.writer(file)
	writer.writerows(data)

print("Error CSV file created successfully")
