import matplotlib.pyplot as plt
import csv
import numpy as np

# Set plot style
plt.rcParams.update({
    "text.usetex": True,
    "font.family": "serif",
    "font.serif": ["Times New Roman"],
    "axes.labelsize": 14,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 12,
})

# File name
filename = 'plot_data_exp4/data.csv'  # replace with your path

# Read CSV data
time, healthy, brugada, lqt1 = [], [], [], []
with open(filename, 'r') as csvfile:
    reader = csv.reader(csvfile)
    next(reader)  # Skip header
    for row in reader:
        time.append(float(row[0]))
        healthy.append(float(row[1]))
        brugada.append(float(row[2]))
        lqt1.append(float(row[3]))

# Convert to NumPy arrays
time = np.array(time)
healthy = np.array(healthy)
brugada = np.array(brugada)
lqt1 = np.array(lqt1)

# Zoom window
t_zoom = 10  # time around which to zoom (ms)
dt_zoom = 10  # width of zoom window

# Plot with zoom subplot
fig, (ax_main, ax_zoom) = plt.subplots(1, 2, figsize=(12, 5), gridspec_kw={'width_ratios': [3, 1]}, dpi=300)

color_healthy = '#DE3163'
color_brugada = '#6495ED'
color_lqt1    = '#FFBF00'

# --- Main Plot ---
ax_main.plot(time, healthy, label='Healthy', color=color_healthy)
ax_main.plot(time, brugada, label='Brugada', color=color_brugada)
ax_main.plot(time, lqt1, label='LQT1', color=color_lqt1)
ax_main.set_xlabel(r'Time (ms)')
ax_main.set_ylabel(r'Membrane Potential (mV)')
ax_main.set_title('Action Potentials')
ax_main.legend()

# --- Zoomed Plot ---
ax_zoom.plot(time, healthy, color=color_healthy)
ax_zoom.plot(time, brugada, color=color_brugada)
ax_zoom.plot(time, lqt1, color=color_lqt1)
ax_zoom.set_xlim(t_zoom - dt_zoom, t_zoom + dt_zoom)

# Autoscale Y based on window
mask = (time >= t_zoom - dt_zoom) & (time <= t_zoom + dt_zoom)
all_vals = np.concatenate([healthy[mask], brugada[mask], lqt1[mask]])
ax_zoom.set_ylim(all_vals.min() - 5, all_vals.max() + 5)

ax_zoom.set_title(r'Zoom around $t={}$ ms'.format(t_zoom))
ax_zoom.set_xlabel(r'Time (ms)')

# Layout and Save
plt.tight_layout()
plt.savefig('action_potentials_with_zoom.pdf')
