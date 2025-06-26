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
	
	#Mesh definitions
	N_cells = 2
	celullar_model, len_s = ('FHN', 1)
	mesh_lc = 0.1
	mesh_lc = '1'
	mesh_cells = '2x1'
	mesh = Mesh(f"../meshes/{mesh_cells}_2D_idealized_cells_lca_{mesh_lc}.msh")
	mesh.init()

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

	Ue = FunctionSpace(mesh, 'CG', 1)
	Ui = VectorFunctionSpace(mesh, 'CG', 1, dim=n_cells)
	J = FunctionSpace(mesh, 'CG', 1)
	V = VectorFunctionSpace(mesh, 'CG', 1, dim=n_cells)
	Wi = VectorFunctionSpace(mesh, 'CG', 1, dim=max(2, n_gaps))
	S = TensorFunctionSpace(mesh, 'CG', 1, shape=(n_cells, len_s))
	W = MixedFunctionSpace([Ue, Ui, J, V, Wi, S])
	w = Function(W, name="w")

	with CheckpointFile(ref_fname_path, 'r') as ref_file, \
		CheckpointFile(fname_path, 'r') as test_file:

		mesh_ref = ref_file.load_mesh()
		mesh_test = test_file.load_mesh()
		print("Meshes loaded")
		for i in range(T):
			ind = round((i + 1) * n / T)
			ind_ref = round((i + 1) * N_ref / T)

			# Load functions
			w_ref = ref_file.load_function(mesh_ref, "w", idx=ind_ref)
			w_test = test_file.load_function(mesh_test, "w", idx=ind)

			ue_ref = Function(Ue).interpolate(w_ref.sub(0))
			ui_ref = Function(Ui).interpolate(w_ref.sub(1))
			j_ref  = Function(J).interpolate(w_ref.sub(2))
			v_ref  = Function(V).interpolate(w_ref.sub(3))
			wi_ref = Function(Wi).interpolate(w_ref.sub(4))
			s_ref  = Function(S).interpolate(w_ref.sub(5))

			ue_test = Function(Ue).interpolate(w_test.sub(0))
			ui_test = Function(Ui).interpolate(w_test.sub(1))
			j_test  = Function(J).interpolate(w_test.sub(2))
			v_test  = Function(V).interpolate(w_test.sub(3))
			wi_test = Function(Wi).interpolate(w_test.sub(4))
			s_test  = Function(S).interpolate(w_test.sub(5))

			# Get time
			t_ref = ref_file.get_attr("/times", str(ind_ref))
			t_test = test_file.get_attr("/times", str(ind))

			#print(f"t_ref={t_ref}, t_test={t_test}")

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


	for i in range(2, len(error_list), 2):
		error_list[i]=sqrt(error_list[i]/T)

	e_total=0
	for i in range(2, len(error_list), 2):
		e_total+=(error_list[i]**2)
	error_list[len(error_list)-1]=sqrt(e_total)

	return error_list

OS_method="Godunov"
integrator_1 = 'FE'
integrator_2 = 'BE'

h5names = {
	20:"exp3_Godunov_FHN_2x1_tf_2_dt_0.1_N_20_sub_steps_40.h5",
	40:"exp3_Godunov_FHN_2x1_tf_2_dt_0.05_N_40_sub_steps_20.h5",
	80:"exp3_Godunov_FHN_2x1_tf_2_dt_0.025_N_80_sub_steps_10.h5",
	160:"exp3_Godunov_FHN_2x1_tf_2_dt_0.0125_N_160_sub_steps_5.h5",
	640:"exp3_Godunov_FHN_2x1_tf_2_dt_0.003125_N_640_sub_steps_5.h5",
	1280:"exp3_Godunov_FHN_2x1_tf_2_dt_0.0015625_N_1280_sub_steps_5.h5",
	5120:"exp3_Godunov_FHN_2x1_tf_2_dt_0.000390625_N_5120_sub_steps_5.h5"
}

csv_file = f"MRMS_{OS_method}_{integrator_1}_{integrator_2}_exp3.1.csv"

data = [["File_name", "n", "e_ue","p_ue", "e_u1", "p_u1", "e_u2", 
		"p_u2", "e_v1", "p_v1", "e_v2", "p_v2", "w_12", "p_w12", "e_total", "p_total"]]

for n, fname in h5names.items():
	data_i= get_error(fname, n)
	data.append(data_i)

N_cells=2

#Calculate order
for d in range(2, len(h5names)+1):
	data[d][3] = math.log(data[d][2]/data[d-1][2])/math.log(data[d-1][1]/data[d][1]) #ue
	for k in range(N_cells):
		#ui
		data[d][2 *k + 5] = math.log(data[d][ 2 *k + 4]/data[d-1][ 2 *k + 4])/math.log(data[d-1][1]/data[d][1])
		#v
		data[d][2 * k + 5 +2*N_cells] = math.log(data[d][2 * k + 4 + 2*N_cells]/data[d-1][2 * k + 4 + 2*N_cells])/math.log(data[d-1][1]/data[d][1])
# 	data[d][9] = math.log(data[d][8]/data[d-1][8])/math.log(data[d-1][1]/data[d][1]) #v


with open(csv_file, mode='w', newline='') as file:
	writer = csv.writer(file)
	writer.writerows(data)

print("Error CSV file created successfully")
