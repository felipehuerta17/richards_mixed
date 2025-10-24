from parameters import *
import matplotlib.pyplot as plt

# Import functions
from algebraic_eqs import theta_h1, K_h1, dtheta1

# Initial and boundary conditions based on Celia's paper
from init_IBVP_celia import * 

# Test functions
theta_test = theta_h1(h, theta_s, theta_r, alfa, n, m)
print("Theta test:", theta_test) 

# Plotting
plt.figure(figsize=[5,5])
plt.scatter(h, theta_test)
plt.savefig("theta_vs_h.png")
