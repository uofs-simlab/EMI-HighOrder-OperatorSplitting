#https://models.cellml.org/e/80d/ten_tusscher_model_2006_endo.cellml/cellml_math
# Ten Tussher-Panfilov cell model 2006 - Endocardial

# Model constants
Cm = 185 #(picoF)
k2_prime = 0.045 #(per_millimolar_per_millisecond)
k4 = 0.005 #(per_millisecond)
K_o = 5.4 #(millimolar)
max_sr = 2.5 #(dimensionless)
min_sr = 1 #(dimensionless)
EC = 1.5 #(millimolar)
Buf_c = 0.2 #(millimolar)
K_buf_c = 0.001 #(millimolar)
V_leak = 0.00036 #(per_millisecond)
V_sr = 1094 #(micrometre3)
V_c = 16404 #(micrometre3)
Vmax_up = 0.006375 #(millimolar_per_millisecond)
K_up = 0.00025 #(millimolar)
V_xfer = 0.0038 #(per_millisecond)
R = 8.314 #(joule_per_mole_kelvin)
T = 310 #(kelvin)
F = 96.485 #(coulomb_per_millimole)
Ca_o = 2 #(millimolar)
g_bca = 0.000592 #(nanoS_per_picoF)
g_pCa = 0.1238 #(picoA_per_picoF)
K_pCa = 0.0005 #(millimolar)
K_NaCa = 1000 #(picoA_per_picoF)
K_sat = 0.1 #(dimensionless)
alpha = 2.5 #(dimensionless)
gamma = 0.35 #(dimensionless)
Km_Ca = 1.38 #(millimolar)
Km_Nai = 87.5 #(millimolar)
Na_o = 140 #(millimolar)
Buf_sr = 10 #(millimolar)
K_buf_sr = 0.3 #(millimolar)
V_rel = 0.102 #(per_millisecond)
k1_prime = 0.15 #(per_millimolar2_per_millisecond)
k3 = 0.06 #(per_millisecond)
Buf_ss = 0.4 #(millimolar)
K_buf_ss = 0.00025 #(millimolar)
g_CaL = 0.0398 #(litre_per_farad_second)
V_ss = 54.68 #(micrometre3)
g_Na = 14.838 #(nanoS_per_picoF)
g_bna = 0.00029 #(nanoS_per_picoF)
P_NaK = 2.724 #(picoA_per_picoF)
K_mk = 1 #(millimolar)
K_mNa = 40 #(millimolar)
g_K1 = 5.405 #(nanoS_per_picoF)
g_to = 0.073 #(nanoS_per_picoF)
g_Ks = 0.392 #(nanoS_per_picoF)
P_kna = 0.03 #(dimensionless)
g_pK = 0.0146 #(nanoS_per_picoF)
g_Kr = 0.153 #(nanoS_per_picoF)
g_CaL = 0.0398 #(litre_per_farad_second)
V_sr = 1094 #(micrometre3)

stim_amplitude = 52 #(picoA_per_picoF)
stim_period = 1000 #(millisecond)
stim_start = 0 #(millisecond)
stim_duration = 1 #(millisecond)

stim_amplitude = stim_amplitude
from firedrake import *
import math

ic_v = -86.709 #(millivolt)
ic_s = as_vector([
		0.00448, # Xr1 (dimensionless)
		0.476, # Xr2 (dimensionless)
		0.0087, # Xs(dimensionless)
		0.00155, # m (dimensionless)
		0.7573, # h (dimensionless)
		0.7225, # j (dimensionless)
		3.164e-5, # d (dimensionless)
		0.8009, # f (dimensionless)
		0.9778, # f2 (dimensionless)
		0.9953, # fCass (dimensionless)
		0.3212, # s (dimensionless)
		2.235e-8, # r (dimensionless)
		0.9068, # R_prime (dimensionless)
		0.00013, # Ca_i (millimolar)
		3.715, # Ca_Sr (millimolar)
		0.00036, # Ca_Sr (millimolar)
		10.355, # Na_i (millimolar)
		138.4 # K_i (millimolar)
	])

def ttp(t, v, c, stim_amplitude, mode='healthy'):
	Xr1 = c.sub(0)
	Xr2 = c.sub(1)
	Xs = c.sub(2)
	m = c.sub(3)
	h = c.sub(4)
	j = c.sub(5)
	d = c.sub(6)
	f = c.sub(7)
	f2 = c.sub(8)
	fCass = c.sub(9)
	s = c.sub(10)
	r = c.sub(11)
	R_prime = c.sub(12)
	Ca_i = c.sub(13)
	Ca_Sr = c.sub(14)
	Ca_ss = c.sub(15)
	Na_i = c.sub(16)
	K_i = c.sub(17)

	global g_Na, g_Ks
	if mode == 'lqt1':
		g_Ks = 0.392*0.13  # ↓ 87%
	elif mode == 'brugada':
		g_Na = 14.838*0.2  # ↓ 80%

	i_Stim = Function(v)
	t = float(t)

	if (t- math.floor(t/stim_period)*stim_period) >= stim_start and (t - math.floor(t/stim_period)*stim_period) <= stim_start + stim_duration :
		i_Stim.interpolate(-stim_amplitude)
	else:
		i_Stim.assign(0)

	dXr1 = Function(v)
	dXr1.interpolate(((1 + exp((-26-v)/7))**-1 - Xr1) / ((450 / (1+exp((-45-v)/10)))*(6 / (1+exp((v+30)/11.5)))))

	dXr2 = Function(v)
	dXr2.interpolate(((1 + exp((v+88)/24))**-1 - Xr2) / ((3 / (1+exp((-60-v)/20)))*(1.12 / (1+exp((v-60)/20)))))

	dXs = Function(v)
	dXs.interpolate(((1 + exp((-5-v)/14))**-1 - Xs) / ((1400 / (1+exp((5-v)/6))**0.5)*(1 / (1+exp((v-35)/15))) + 80))

	dm = Function(v)
	dm.interpolate(((1 + exp((-56.86-v)/9.03))**-2 - m) / ((1 / (1+exp((-60-v)/5)))*(0.1 / (1+exp((v+35)/5)) + 0.1 / (1+exp((v-50)/200)))))

	tau_h = Function(v)
	tau_h.interpolate(conditional(le(v, -40), 0.057*exp(-(v+80)/6.8) +2.7*exp(0.079*v) + 310000*exp(0.3485*v), 0.77 / 0.13 / (1 + exp((v + 10.66)/-11.1)))**-1)
	dh = Function(v)
	dh.interpolate(((1 + exp((v+71.55)/7.43))**-2 - h) / tau_h)

	tau_j = Function(v)
	tau_j.interpolate(conditional(le(v, -40), (-25428 * exp(0.2444*v) - 6.948e-6 * exp(-0.04391 * v)) * (v + 37.78) / (1 + exp(0.311 * (v + 79.23))) + 0.02424 * exp(-0.01052 * v) / (1 + exp(-0.1378 * (v + 40.14))),  0.6 * exp(0.057 * v) / (1 + exp(-0.1 * (v + 32))))**-1)
	dj = Function(v)
	dj.interpolate(((1 + exp((v + 71.55) / 7.43))**-2 - j) / tau_j)

	dd = Function(v)
	dd.interpolate(((1 + exp((-8-v) / 7.5))**-1 - d) / ((1.4 / (1 + exp((-35-v)/13)) + 0.25) * (1.4 / (1 + exp((v + 5)/5))) + (1 + exp((50 - v) / 20))**-1))

	df = Function(v)
	df.interpolate(((1 + exp((v + 20)/7))**-1 - f) / (1102.5 * exp(-(v+27)**2/225) + 200 / (1 + exp((13 - v)/10)) + 180 / (1 + exp((v + 30) / 10)) + 20))

	df2 = Function(v)
	df2.interpolate((0.67 / (1 + exp((v + 35)/7)) + 0.33 - f2) / (562 * exp(-(v + 27)**2 / 240) + 31 / (1 + exp((25 - v)/10)) + 80 / (1 + exp((v + 30) / 10))))

	dfCass = Function(v)
	dfCass.interpolate((0.6 / (1 + (Ca_ss/0.05)**2) + 0.4 - fCass) / (80 / (1 + (Ca_ss / 0.05) **2) + 2))

	ds = Function(v)
	ds.interpolate(((1 + exp((v+28)/5))**-1 -s) / (1000 * exp(-(v+67)**2/1000) + 8))

	dr = Function(v)
	dr.interpolate(((1 + exp((20-v)/6))**-1 - r) / (9.5 * exp(-(v + 40)**2 / 1800) + 0.8))

	kcasr = max_sr - ((max_sr - min_sr) / (1 + (EC / Ca_Sr)**2))
	k2 = k2_prime * kcasr
	dR_prime = Function(v)
	dR_prime.interpolate(-k2 * Ca_ss * R_prime + k4 * (1 - R_prime))

	Ca_i_bufc = (1 + Buf_c*K_buf_c / (Ca_i + K_buf_c)**2)**-1

	i_leak = V_leak * (Ca_Sr - Ca_i)

	i_up = Vmax_up / (1 + K_up**2 / Ca_i**2)

	i_xfer = V_xfer * (Ca_ss - Ca_i)

	E_Ca = 0.5 * R * T / F * ln(Ca_o / Ca_i)

	i_b_Ca = g_bca * (v - E_Ca)

	i_p_Ca = g_pCa * Ca_i / (Ca_i + K_pCa)

	i_NaCa = K_NaCa * (exp(gamma * v * F / (R*T)) * Na_i **3 * Ca_o - (exp((gamma-1)*v*F/(R*T)) * Na_o**3 * Ca_i * alpha)) / (Km_Nai**3 + Na_o**3) / (Km_Ca + Ca_o) / (1 + K_sat * exp((gamma - 1) * v * F / (R*T)))

	dCa_i = Function(v)
	dCa_i.interpolate( Ca_i_bufc * ((i_leak - i_up) * V_sr / V_c + i_xfer - (i_b_Ca + i_p_Ca - 2 * i_NaCa) * Cm / (2 * V_c *F)))

	Ca_sr_bufsr = (1 + Buf_sr * K_buf_sr / (Ca_Sr + K_buf_sr)**2)**-1

	k1 = k1_prime / kcasr

	O = k1 * Ca_ss**2 * R_prime / (k3 + k1 * Ca_ss**2)

	i_rel = V_rel * O * (Ca_Sr - Ca_ss)

	dCa_Sr = Function(v)
	dCa_Sr.interpolate(Ca_sr_bufsr * (i_up - (i_rel + i_leak)))

	Ca_ss_bufss = (1 + (Buf_ss * K_buf_ss) / (Ca_ss + K_buf_ss)**2)**-1

	i_CaL = g_CaL * d * f * f2 * fCass * 4 *(v-15) * F**2 / (R*T) * (0.25 * Ca_ss * exp(2*(v-15)*F / (R*T)) - Ca_o) / (exp(2*(v-15)*F/(R*T)) - 1)

	dCa_ss = Function(v)
	dCa_ss.interpolate(Ca_ss_bufss * (-i_CaL * Cm / (2 * V_ss*F) + i_rel * V_sr / V_ss - i_xfer *V_c / V_ss))

	E_Na = R*T/F * ln(Na_o / Na_i)
	i_Na = g_Na * m**3 * h * j * (v - E_Na)

	i_b_Na = g_bna * (v - E_Na)

	i_NaK = (P_NaK * K_o) / (K_o + K_mk) * Na_i / (Na_i + K_mNa) / (1 + 0.1245 * exp(-0.1 * v*F/(R*T)) + 0.0353 * exp(-v * F / (R*T)))

	dNa_i = Function(v)
	dNa_i.interpolate( -(i_Na + i_b_Na + 3*i_NaK + 3*i_NaCa) * Cm / (V_c * F))

	E_K = R*T/F * ln(K_o / K_i)

	alpha_K1 = 0.1 / (1 + exp(0.06 * (v - E_K - 200)))

	beta_K1 = (3 * exp(0.0002 * (v - E_K + 100)) + exp(0.1*(v-E_K-10))) / (1 + exp(-0.5 * (v-E_K)))

	i_K1 = g_K1 * (alpha_K1 / (alpha_K1 + beta_K1)) * (K_o / 5.4)**0.5 * (v - E_K)

	i_t0 = g_to * r * s * (v - E_K)

	E_Ks = R * T / F * ln((K_o + P_kna * Na_o) / (K_i + P_kna * Na_i))

	i_Ks = g_Ks * Xs**2 * (v-E_Ks)

	i_p_K = g_pK * (v - E_K) / (1 + exp((25-v)/5.98))

	i_Kr = g_Kr * (K_o/5.4)**0.5 * Xr1*Xr2 *(v-E_K)

	dK_i=Function(v)
	dK_i.interpolate(-(i_K1 + i_t0 + i_Kr + i_Ks + i_p_K + i_Stim - 2*i_NaK) * Cm / (V_c * F))

	dv = Function(v)
	dv.interpolate(-(i_K1 + i_t0 + i_Kr + i_Ks + i_CaL + i_NaK + i_Na + i_b_Na + i_NaCa + i_b_Ca + i_p_K + i_p_Ca + i_Stim))

	dc = Function(c)
	dc.sub(0).assign(dXr1)
	dc.sub(1).assign(dXr2)
	dc.sub(2).assign(dXs)
	dc.sub(3).assign(dm)
	dc.sub(4).assign(dh)
	dc.sub(5).assign(dj)
	dc.sub(6).assign(dd)
	dc.sub(7).assign(df)
	dc.sub(8).assign(df2)
	dc.sub(9).assign(dfCass)
	dc.sub(10).assign(ds)
	dc.sub(11).assign(dr)
	dc.sub(12).assign(dR_prime)
	dc.sub(13).assign(dCa_i)
	dc.sub(14).assign(dCa_Sr)
	dc.sub(15).assign(dCa_ss)
	dc.sub(16).assign(dNa_i)
	dc.sub(17).assign(dK_i)

	return (dv, dc)
