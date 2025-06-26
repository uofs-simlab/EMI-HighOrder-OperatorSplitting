import os
os.environ["OMP_NUM_THREADS"] = "1"

from firedrake import *
from irksome import *
import math

path_save="data/"
fname = path_save+"exp1_Direct_Solver_R3_RK3_PRO3_tf_3.5_dt_0.0375_Mesh_nonuniform_N_80.h5"

vValue_monitoring_OUTPUT=[]
ueValue_monitoring_OUTPUT = []
uiValue_monitoring_OUTPUT = []

with CheckpointFile(fname, 'r') as afile:
    mesh = afile.load_mesh()
    #get number of times
    timestepping_history = afile.get_timestepping_history(mesh, "w")
    num_times = len(timestepping_history['index'])
    print("Number of times is: ", num_times)
    for i in range(num_times):
        w = afile.load_function(mesh, "w", idx=i)
        t = afile.get_attr("/times", str(i))
        vValue = w.sub(3).at([0, 3])
        ueValue = w.sub(0).at([0, 3])
        uiValue = w.sub(1).at([0, 3])
        vValue_monitoring_OUTPUT.append((t, vValue))
        ueValue_monitoring_OUTPUT.append((t, ueValue))
        uiValue_monitoring_OUTPUT.append((t, uiValue))

import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path

x_I, y_I = zip(*vValue_monitoring_OUTPUT)
x_2, y_2 = zip(*ueValue_monitoring_OUTPUT)
x_3, y_3 = zip(*uiValue_monitoring_OUTPUT)

plt.figure()

plt.plot(x_I, y_I, label='V', color='b')
plt.plot(x_2, y_2, label='Ue', color='r')
plt.plot(x_3, y_3, label='Ui', color='orange')

# Agregar títulos y etiquetas
N=80
plt.title('Action potential - N steps '+str(N))
plt.ylabel('Membrane potential')
plt.xlabel('Time')
plt.legend()

# Guardar la figura
plt.savefig('Exp1_Approx_Solution_RUTH'+str(N)+'_nonuniform.png')

