from parameters import *
import matplotlib.pyplot as plt
from init_IBVP_celia import * 
import numpy as np
h_previo=h.copy()

# Import functions
from algebraic_eqs import theta_h1, K_h1, dtheta1

# Initial and boundary conditions based on Celia's paper
from init_IBVP_celia import * 
from residuo_jacobiano import *
from implementacion import *


# Test functions








t=0
tf=40
tolerancia=1e-10
while t<tf:
    h_prev = h.copy()
    
    K_h=K_h1 (h,alfa, n,m, Ks)
    dthetha=dtheta1(h, theta_s,theta_r,m,n, alfa)
    dkdh=dkh1(h,alfa, n,m, Ks)
    R1=residuo (K_h,h_previo, h, dthetha,dt,dz,h_inferior_celia,h_superior_celia, Nz)
    J1=Jacobiano (K_h, h, dthetha,dt,dz,Nz,dkdh)
    dh=h_guess(J1, R1)
    error=1000000
    for i in range(len(h)):
        error=1000000
        al=1
            
        h_posible=h_previo+dh*al
        error=False
        

        while error is not True:
            al=al*0.1
            h_posible=h_previo+dh*al
            error=np.closeall(h_posible,h)
    
        

    t+=dt
    print(h)


            

    
    
    
    
    
    


