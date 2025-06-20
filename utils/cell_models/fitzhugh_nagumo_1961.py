# https://models.cellml.org/exposure/cf32346a9e5c4b2cdb559b11da5f1ae1/fitzhugh_1961.cellml/cellml_math
# FitzHugh-Nagumo cell model 1961

# Model constants
alpha = -0.08 #(dimensionless)
gamma = 3 #(dimensionless)
epsilon = 0.005 #(dimensionless)

stim_amplitude = -80 #(dimensionless)
stim_start = 0 #(millisecond)
stim_duration = 1 #(millisecond)

stim_amplitude = stim_amplitude
from firedrake import *

ic_v = 0 #(dimensionless)
ic_s = as_vector([
		0 # w (dimensionless)
	])

def fhn(t, v, s, stim_amplitude):
	w = s.sub(0)

	i_Stim = Function(v)
	t = float(t)

	if t >= stim_start and t <= stim_duration:
		i_Stim.assign(-stim_amplitude)
	else:
		i_Stim.assign(0)

	dv = Function(v)
	dv.interpolate(((v*(v-alpha)*(1-v))-w)+ i_Stim)

	ds = Function(w)
	ds.interpolate(epsilon*(v-gamma*w))

	return (dv, ds)
