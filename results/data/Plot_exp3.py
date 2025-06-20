import os
os.environ["OMP_NUM_THREADS"] = "1"

from firedrake import *
from irksome import *
#tsfc_interface.clear_cache()

path_save="data/"
fname = "exp3_Godunov_FHN_2x1_tf_2_dt_0.01_N_200.h5"

potential_monitoring_INPUT=[]
potential_monitoring_OUTPUT=[]


with CheckpointFile(fname, 'r') as afile:
	mesh = afile.load_mesh()

	#get number of times
	timestepping_history = afile.get_timestepping_history(mesh, "w")
	num_times = len(timestepping_history['index'])

	print("Number of times issss: ", num_times)

	for i in range(num_times):
		w = afile.load_function(mesh, "w", idx=i)
		#print(afile.has_attr("/times", str(i)))
		t = afile.get_attr("/times", str(i))
		# print("--------- CELL MODEL -----------")
		print("t is ", t)
		# print("t is ", t,"Voutput is ", w.sub(3).at([212e-4, 10e-4])[1])
		# print("t is ", t,"Vinput is ", w.sub(3).at([-4e-4, 10e-4])[0])
		potential_monitoring_INPUT.append((t, w.sub(3).at([-4e-4, 10e-4])[0]))
		potential_monitoring_OUTPUT.append((t, w.sub(3).at([212e-4, 10e-4])[1]))


import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path

# Create the plot
x_I, y_I = zip(*potential_monitoring_INPUT)
plt.plot(x_I, y_I, label='Input', color='b')
x_O, y_O = zip(*potential_monitoring_OUTPUT)
plt.plot(x_O, y_O, label='Output', color='r')

# Add titles and labels
plt.title('Action potential V')
plt.ylabel('Membrane potential [mV]')
plt.xlabel('time [ms]')
plt.legend()

plt.savefig(f'{fname}.png')

