# Physical parameters
import numpy as np

L = 60          # cm
alfa = 0.0335   # cm^-1, inverse of air entry suction
theta_s = 0.368 # Saturated water content
theta_r = 0.102 # Residual water content
n = 2           # Pore size distribution index
m = 0.5         # 1 - 1/n
Ks = 9.22e-5*3600*24 # Hydraulic conductivity at saturation, cm/day

# Parámetros de simulación
Nz = 100
z_grilla = np.linspace(0,L,Nz)
dt = 0.001
dz = L/(Nz-1)
t_0 = 0 # tiempo inicial
t_f = 40 # tiempo final