import numpy as np
from init_IBVP_celia import * 
from init_IBVP_celia import h
from parameters import *
from algebraic_eqs import *
from residuo_jacobiano import *
from implementacion import *
import matplotlib.pyplot as plt

h_prev=h.copy()


# Test functions
#Graficos


h_grilla= np.linspace(-1000, 0, 500)  

K_evaluado = dkh1(h_grilla, alfa, n, m, Ks,Nz)

plt.figure()
plt.plot(h_grilla, K_evaluado)
plt.xlabel("h (potencial matricial)")
plt.ylabel("dK(h)")
plt.title("Curva de conductividad hidráulica K(h)")
plt.grid(True)
plt.show()

#inicio del cálculo y 
tolerancia = 1e-5    # Tolerancia
beta_init  = 1.0
beta_min   = 0.001
t = 0
tf = 500
h_tiempo=[]
t_tiempo=[]
K_h    = K_h1(h, alfa, n, m, Ks,Nz)
dtheta = dtheta1(h, theta_s, theta_r, m, n, alfa,Nz)
dkdh   = dkh1(h, alfa, n, m, Ks,Nz)
theta_previo=theta_h1(h_prev, theta_s, theta_r, alfa, n, m, Nz)
theta_actual=theta_h1(h, theta_s, theta_r, alfa, n, m,Nz)
tolerancia=1e-6

    
R = residuo(K_h, h_prev, h, dtheta, dt, dz,
                h_inferior_celia, h_superior_celia, Nz)
print(R)



while t < tf:
    h_prev = h.copy()
    

   
    h[0]=h_inferior_celia
    h[-1]=h_superior_celia

    
    K_h    = K_h1(h, alfa, n, m, Ks,Nz)
    dtheta = dtheta1(h, theta_s, theta_r, m, n, alfa,Nz)
    dkdh   = dkh1(h, alfa, n, m, Ks,Nz)

    
    R = residuo(K_h, h_prev, h, dtheta, dt, dz,
                h_inferior_celia, h_superior_celia, Nz)
    
    
    
    
    J = Jacobiano(K_h, h, dtheta, dt, dz, Nz, dkdh)
    dh = np.linalg.solve(J, -R) 
   

   
    
    
    
    for i in range(1, Nz-1):
        beta = beta_init
        h_aceptado = False
        dt_init=dt

        while beta >= beta_min:
            
            h_temporal_i = h_prev[i] + beta * dh[i]
            h_temporal=h.copy()
            h_temporal[i]=h_temporal_i
            

          
            K_temporal = K_h1(h_temporal, alfa, n, m, Ks,Nz)
            dtheta_temporal = dtheta1(h_temporal, theta_s, theta_r, m, n, alfa,Nz)
            R_temporal = residuo(K_temporal, h_prev, h_temporal, dtheta_temporal, dt, dz,
                             h_inferior_celia, h_superior_celia, Nz)
            
            
            
            
            if R[i]==0:
                h[i]=h_temporal[i]
                
                R[i] =R_temporal[i]
                

                h_aceptado= True
                break

            
            elif np.abs(R_temporal[i]-R[i]) <tolerancia:

                h[i]=h_temporal[i]
                
                R[i] =R_temporal[i]
                
                h_aceptado= True
                break
            else:
                
                beta *= 0.5
            

        
        if not h_aceptado:
            print("NO")
            
            
   
    t += dt
    print(f"t = {t},h = {h}")
    K_h    = K_h1 (h,alfa, n,m, Ks,Nz)
    dtheta = dtheta1(h, theta_s, theta_r, m, n, alfa,Nz)
    dkdh   = dkh1(h, alfa, n, m, Ks, Nz)
    h_tiempo.append(h.copy())
    t_tiempo.append(t)














# tolerancia = 1e-9    # Tolerancia
# beta_init    = 1.0
# beta_min     =1e-5
# t=0
# tf=10
# h_tiempo=[]
# t_tiempo=[]
# while t < tf:
#     h_prev = h.copy() 

    
        
#     h[-1]  = h_superior_celia
#     h[0] = h_inferior_celia

        
#     K_h    = K_h1(h, alfa, n, m, Ks)
#     dtheta = dtheta1(h, theta_s, theta_r, m, n, alfa)
#     dkdh   = dkh1(h, alfa, n, m, Ks)

       
#     R = residuo(K_h, h_prev, h, dtheta, dt, dz,
#                     h_inferior_celia, h_superior_celia, Nz)
#     R_int=R[1:-1]
#     norm_R=np.linalg.norm(R[1:-1], np.inf)
        
#     J  = Jacobiano(K_h, h, dtheta, dt, dz, Nz, dkdh)
#     dh = h_guess(J, -R)   #crea el dh
#     beta = beta_init
   
   
    
#     while beta > beta_min:
#         h_posible = h + beta * dh
#         #print(f"El h_posible evaluado es:{h_posible}")

#         K_posible = K_h1(h_posible, alfa, n, m, Ks)
#         dtheta_tr = dtheta1(h_posible, theta_s, theta_r, m, n, alfa)
#         R_posible = residuo(K_posible, h_prev, h_posible, dtheta_tr, dt, dz,
#                                  h_inferior_celia, h_superior_celia, Nz)
#         norm_R_posible = np.linalg.norm(R_posible[1:-1], np.inf)
        
#         if norm_R_posible < norm_R:  
#             h = h_posible.copy()
            
#             print(f"{t}:tiempo de ejecución. H calculado:{h}")
#             break

#         beta *= 0.1

        
            

#     if beta < beta_min:
        
#         break   
                  
#     t += dt
#     print(t)
#     K_h3 = K_h1(h, alfa, n, m, Ks)
    
#     print("h =", h[:])




# #t=0
# #tf=40
# #h_posible  = h_prev + beta * dh
# #while t<tf:
#     #h_prev = h.copy() 
#     #error=np.ones (len(h))
#     #K_h=K_h1 (h,alfa, n,m, Ks)
#     #dthetha=dtheta1(h, theta_s,theta_r,m,n, alfa)
#     #dkdh=dkh1(h,alfa, n,m, Ks)
#     #R1=residuo (K_h,h_prev, h, dthetha,dt,dz,h_inferior_celia,h_superior_celia, Nz)
#     #J1=Jacobiano (K_h, h, dthetha,dt,dz,Nz,dkdh)
#     #dh=h_guess(J1, -R1)
#     #print(dh)
#     #h[0]=h_inferior_celia
#     #h[-1]=h_superior_celia
#     #tolerancia = 1e-5
#     #beta= 1/9
#     #print(beta)
#     #h_posible  = h_prev + beta * dh
#     #print(h_posible)
#     #error=(h-h_posible)
#     #h[0]=h_inferior_celia
#     #h[-1]=h_superior_celia

#     #for i in range(1,len(h)-1):
#         #beta= 1/9
#         #while np.abs(error[i]) > tolerancia:
#             #if h_posible[i]>h[i]:
#                 #beta *= 0.1
#                 #h_posible[i] = h_prev[i] + beta * dh[i]
#                 #error[i]     = np.abs(h_posible[i] - h[i])
#                 #print(error[i])
                

#             #elif h_posible[i]<h[i]:
#                 #beta *= 1.1
#                 #h_posible[i] = h_prev[i] + beta * dh[i]
#                 #error[i]     = np.abs(h_posible[i] - h[i])
#                 #h[0]=h_inferior_celia
#                 #h[-1]=h_superior_celia
#                 #print(error[i])
#         #else:
#             #h[i]=h_posible[i]
#             #h_prev[i]=h[i]
#     #h[0]=h_inferior_celia
#     #h[-1]=h_superior_celia          


#     #h = h_posible.copy()
#     #K_h3=K_h1 (h,alfa, n,m, Ks)
#     #print(K_h3)
#     #t += dt

    

#     #print(h[1])


            

    
    
    
    
    
    


