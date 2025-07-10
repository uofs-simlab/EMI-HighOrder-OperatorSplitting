from firedrake import *
import math
import csv

def format_scientific(value):
	return "{:.3e}".format(value)

def get_MRMS_error(fname, n, N_cells, celullar_model, len_s, mesh_lc, mesh_cells, 
	fref, N_ref, mesh, gap_map, n_gaps, cell1, cells, dirichlet_bc, dirichlet_bc2, extracellular, data_label):
	path_save = "data/exp3/"
	error_list =[fname, n]
	for i in range(1, len(data_label)//2):
		error_list.append(0)
		error_list.append('-')
	fname_path = path_save+fname
	ref_fname_path = path_save + fref
	T=10
	print(N_cells)
	Ue = FunctionSpace(mesh, 'CG', 1)
	Ui = VectorFunctionSpace(mesh, 'CG', 1, dim=N_cells)
	J = FunctionSpace(mesh, 'CG', 1)
	V = VectorFunctionSpace(mesh, 'CG', 1, dim=N_cells)
	Wi = VectorFunctionSpace(mesh, 'CG', 1, dim=max(2, n_gaps))
	S = TensorFunctionSpace(mesh, 'CG', 1, shape=(N_cells, len_s))
	W = MixedFunctionSpace([Ue, Ui, J, V, Wi, S])
	w = Function(W, name="w")

	with CheckpointFile(ref_fname_path, 'r') as ref_file, \
		CheckpointFile(fname_path, 'r') as test_file:

		mesh_ref = ref_file.load_mesh()
		mesh_test = test_file.load_mesh()
		#print("Meshes loaded")
		for i in range(T):
			ind = round((i + 1) * n / T)
			ind_ref = round((i + 1) * (N_ref/1) / T) # N_ref/1 is used to ensure the reference file has the same time steps as the test file

			# Load functions
			w_ref = ref_file.load_function(mesh_ref, "w", idx=ind_ref)
			w_test = test_file.load_function(mesh_test, "w", idx=ind)

			ue_ref = Function(Ue).interpolate(w_ref.sub(0))
			ui_ref = Function(Ui)
			v_ref  = Function(V)
			wi_ref = Function(Wi)

			ue_test = Function(Ue).interpolate(w_test.sub(0))
			ui_test = Function(Ui)
			v_test  = Function(V)
			wi_test = Function(Wi)

			for i in range(N_cells):
				ui_ref.sub(i).interpolate(w_ref.sub(1)[i])
				ui_test.sub(i).interpolate(w_test.sub(1)[i])
				v_ref.sub(i).interpolate(w_ref.sub(3)[i])
				v_test.sub(i).interpolate(w_test.sub(3)[i])
			for i in range(max(2, n_gaps)):
				wi_ref.sub(i).interpolate(w_ref.sub(4)[i])
				wi_test.sub(i).interpolate(w_test.sub(4)[i])

			
			# Get time
			t_ref = ref_file.get_attr("/times", str(ind_ref))
			t_test = test_file.get_attr("/times", str(ind))
			#print(f"t_ref = {t_ref}, t_test = {t_test}")
			#break

			#For ueAprox
			ue_error = ((ue_test-ue_ref)/(1 + abs(ue_ref)))**2
			MRMS_ue_error = assemble(ue_error * dx(extracellular))/assemble(w.sub(0).interpolate(1)* dx(extracellular))
			error_list[2] += (MRMS_ue_error)
			for k in cells:
				#For uiAprox
				ui_test_i = ui_test[k-cell1]
				ui_ref_i = ui_ref[k-cell1]
				ui_error = ((ui_test_i-ui_ref_i)/(1 + abs(ui_ref_i)))**2
				MRMS_ui_error = assemble(ui_error * dx(k))/assemble(w.sub(0).interpolate(1)* dx(k))
				error_list[2 * (k-cell1) + 4] += (MRMS_ui_error)

				# For vAprox
				v_test_i = v_test[k-cell1]
				v_ref_i = v_ref[k-cell1]
				v_error = ((v_test_i-v_ref_i)/(1 + abs(v_ref_i)))**2
				MRMS_v_error = assemble(v_error * dS(k))/assemble(w.sub(0).interpolate(1)* dS(k))
				error_list[2 * (k-cell1) + 4 +2*N_cells] += (MRMS_v_error)
				
			# For wAprox
			for bound in gap_map:
				idx, celli, cell2 = gap_map[bound]
				w_test_i = wi_test[idx]
				w_ref_i = wi_ref[idx]
				w_error = ((w_test_i-w_ref_i)/(1 + abs(w_ref_i)))**2
				MRMS_w_error = assemble(w_error * dS(bound))/assemble(w.sub(0).interpolate(1)* dS(bound))
				error_list[2 * idx + 4 +4*N_cells] += (MRMS_w_error)

	for i in range(2, len(error_list), 2):
		error_list[i]=sqrt(error_list[i]/T)

	e_total=0
	for i in range(2, len(error_list), 2):
		e_total+=(error_list[i]**2)
	error_list[len(error_list)-2]=sqrt(e_total)

	return error_list

#Modify the following parameters as needed
# h5names = {
# 	160:"exp3_Godunov_FHN_2x1_tf_2_dt_0.0125_N_160_sub_steps_5.h5",
# 	320:"exp3_Godunov_FHN_2x1_tf_2_dt_0.00625_N_320_sub_steps_5.h5",
# 	640:"exp3_Godunov_FHN_2x1_tf_2_dt_0.003125_N_640_sub_steps_5.h5"
# }

# OS_method="Godunov"
# integrator_1 = 'FE'
# integrator_2 = 'BE'

h5names = {
	1280:"exp3_Strang_FHN_2x1_tf_2_dt_0.0015625_N_1280_sub_steps_5.h5",
	2560:"exp3_Strang_FHN_2x1_tf_2_dt_0.00078125_N_2560_sub_steps_5.h5",
	5120:"exp3_Strang_FHN_2x1_tf_2_dt_0.000390625_N_5120_sub_steps_5.h5"
}

OS_method="Strang"
integrator_1 = 'Heun'
integrator_2 = 'PR'


N_cells = 2
celullar_model, len_s = ('FHN', 1)
mesh_lc = '1'
mesh_cells = '2x1'
# fref = "exp3_Godunov_FHN_2x1_tf_2_dt_0.0001953125_N_10240_sub_steps_5.h5"
# N_ref = 10240
fref = "exp3_Strang_FHN_2x1_tf_2_dt_0.0001953125_N_10240_sub_steps_5.h5"
N_ref = 10240

# Mesh definitions
mesh = Mesh(f"../meshes/{mesh_cells}_2D_idealized_cells_lca_{mesh_lc}.msh")
mesh.init()
cell1 = 3
dirichlet_bc = 1
dirichlet_bc2 = 2
extracellular = 1

## Determine gap junctions
cells = [cell1 + i for i in range(N_cells)]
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
n_gaps = len([x for x in boundary_map if len(boundary_map[x]) > 1])


csv_file = f"MRMS_{mesh_cells}_{celullar_model}_{OS_method}_{integrator_1}_{integrator_2}_exp3.csv"
data_label=["File_name", "n", "e_ue","p_ue"]

for i in range(1, N_cells + 1):
	data_label.append(f"e_u{i}")
	data_label.append(f"p_u{i}")
for i in range(1, N_cells + 1):
	data_label.append(f"e_v{i}")
	data_label.append(f"p_v{i}")
for bound in gap_map:
	idx, celli, cell2 = gap_map[bound]
	data_label.append(f"w_{celli-cell1+1}{cell2-cell1+1}")
	data_label.append(f"p_w{celli-cell1+1}{cell2-cell1+1}")
data_label += ["e_total", "p_total"]

data = [data_label]

for n, fname in h5names.items():
	data_i= get_MRMS_error(fname, n, N_cells, celullar_model, len_s, mesh_lc, mesh_cells, 
					fref, N_ref, mesh, gap_map, n_gaps, cell1, cells, dirichlet_bc, dirichlet_bc2, extracellular, data_label)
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
