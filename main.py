import numpy as np
from init_IBVP_celia import * 
from init_IBVP_celia import h
from parameters import *
from algebraic_eqs import *
from residuo_jacobiano import *
from implementacion import *
from calculo_norma import*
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
beta_min   = 0.01
t = 0
tf = 17560
h_tiempo=[]
t_tiempo=[]
K_h    = K_h1(h, alfa, n, m, Ks,Nz)
dtheta = dtheta1(h, theta_s, theta_r, m, n, alfa,Nz)
dkdh   = dkh1(h, alfa, n, m, Ks,Nz)
theta_previo=theta_h1(h_prev, theta_s, theta_r, alfa, n, m, Nz)
theta_actual=theta_h1(h, theta_s, theta_r, alfa, n, m,Nz)
tolerancia=1e-6

    
R= residuo(K_h, h_prev, h, dtheta, dt, dz,
                h_inferior_celia, h_superior_celia, Nz)

print(calculo_norma (R))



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

h_tiempo1 = np.array(h_tiempo)   
t_tiempo1 = np.array(t_tiempo)   
     
Z = np.array(z_grilla)      

Tg, Zg = np.meshgrid(t_tiempo1, Z, indexing='ij')  

plt.figure()
cont = plt.contourf(Tg, Zg, h_tiempo1, levels=50) 
plt.xlabel("Tiempo (s)")
plt.ylabel("Profundidad z (cm)")
plt.title("Evolución del cabezal de presión h(z,t)")
plt.gca().invert_yaxis()  
cbar = plt.colorbar(cont)
cbar.set_label("h (cm)")
plt.show()

Nz=300
z_grilla = np.linspace(0,L,Nz)#número de puntos divisiones
dt = 5 #diferencial del tiempo
dz = L/(Nz)
tolerancia = 1e-5    # Tolerancia
beta_init  = 1.0
beta_min   = 0.01
t = 0
tf = 6000
h_tiempo=[]
t_tiempo=[]
K_h    = K_h1(h, alfa, n, m, Ks,Nz)
dtheta = dtheta1(h, theta_s, theta_r, m, n, alfa,Nz)
dkdh   = dkh1(h, alfa, n, m, Ks,Nz)
theta_previo=theta_h1(h_prev, theta_s, theta_r, alfa, n, m, Nz)
theta_actual=theta_h1(h, theta_s, theta_r, alfa, n, m,Nz)
tolerancia=1e-6
h = np.ones(Nz) *h_inicial_celia
h[0]=h_inferior_celia
h[-1]=h_superior_celia
h_prev = h.copy()
K_h    = K_h1(h, alfa, n, m, Ks,Nz)
dtheta = dtheta1(h, theta_s, theta_r, m, n, alfa,Nz)
dkdh   = dkh1(h, alfa, n, m, Ks,Nz)
    
R= residuo(K_h, h_prev, h, dtheta, dt, dz,
                h_inferior_celia, h_superior_celia, Nz)

print(calculo_norma (R))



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

h_tiempo1 = np.array(h_tiempo)   
t_tiempo1 = np.array(t_tiempo)   
     
Z = np.array(z_grilla)      

Tg, Zg = np.meshgrid(t_tiempo1, Z, indexing='ij')  

plt.figure()
cont = plt.contourf(Tg, Zg, h_tiempo1, levels=50) 
plt.xlabel("Tiempo (s)")
plt.ylabel("Profundidad z (cm)")
plt.title("Evolución del cabezal de presión h(z,t)")
plt.gca().invert_yaxis()  
cbar = plt.colorbar(cont)
cbar.set_label("h (cm)")
plt.show()




        


            

    
    
    
    
    
    


