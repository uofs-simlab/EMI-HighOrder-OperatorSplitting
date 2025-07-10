import csv
import numpy as np
from firedrake import *

path_save = "data/exp4/"
point = [212, 10]
h5names = {
	"exp3_Godunov_TTP_healthy_2x1_tf_500_dt_0.1_N_5000_sub_steps_150.h5",
	"exp3_Godunov_TTP_brugada_2x1_tf_500_dt_0.1_N_5000_sub_steps_150.h5",
	"exp3_Godunov_TTP_lqt1_2x1_tf_500_dt_0.1_N_5000_sub_steps_150.h5"
}

n=5000
csv_filename = f"plot_data_exp4/data.csv"
with open(csv_filename, mode='w', newline='') as csvfile:
	writer = csv.writer(csvfile)
	writer.writerow(["Time", "V_healthy", "V_brugada", "V_lqt1"])  # Writing header

	Data = []

	add_timestep = True

	for fname in h5names:
		fname_path = path_save + fname
		with CheckpointFile(fname_path, 'r') as afile:
			mesh = afile.load_mesh()
			timestepping_history = afile.get_timestepping_history(mesh, "w")
			num_times = len(timestepping_history['index'])

			times_aprox = [afile.get_attr("/times", str(i)) for i in range(num_times)]
			if add_timestep:
				for i in range(num_times):
					w = afile.load_function(mesh, "w", idx=i)
					Data.append((times_aprox[i], w.sub(3).at(point)[1]))
				add_timestep = False
			else:
				for i in range(num_times):
					w = afile.load_function(mesh, "w", idx=i)
					Data[i] += (w.sub(3).at(point)[1],)
		print("Done")


	for i in range(1, len(Data)):
		writer.writerow(Data[i])

print(f"Data for n={n} saved to {csv_filename}")
