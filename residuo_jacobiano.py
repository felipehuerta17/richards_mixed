
import numpy as np
from parameters import *
from init_IBVP_celia import *
from algebraic_eqs import *
from init_IBVP_celia import * 
from parameters import *

K_h=K_h1 (h,alfa, n,m, Ks,Nz)
dthetha=dtheta1(h, theta_s,theta_r,m,n, alfa,Nz)
dkdh=dkh1(h,alfa, n,m, Ks,Nz)
R=np.zeros(Nz)
J=np.zeros((Nz,Nz))
h_previo=h.copy()

def residuo (K_h,h_previo, h, dthetha,dt,dz,h_inferior,h_superior, N_z):
    '''Función que calcula el residuo de la expresión de la ecuación de Richards Mixta
    Parametros:
    K_h: lista. Conductividad hidráulica (cm/s)
     h: lista. Cabezal de presión (cm)
     dtheta:lista. Derivada del theta en funcion del tiempo
     h_previo:lista. Representa el cabezal de presión (cm) previo. El que se encuentra registrado en el tiempo anterior'''
    
    R=np.zeros(N_z)
    theta_previo=theta_h1(h_previo, theta_s, theta_r, alfa, n, m, N_z)
    theta_actual=theta_h1(h, theta_s, theta_r, alfa, n, m,N_z)
    for i in range(1,N_z-1):
        caras_internas_k_h_derivada_doble= (K_h[i+1]-2*K_h[i]+K_h[i-1])/(dz)**2#doble derivada de K (h) en función de z
        doble_derivda_h=(h[i+1]-2*h[i]+h[i-1])/(dz)**2 #doble derivada de h en función de z
        k_h_interno=(K_h[i+1]-K_h[i])/dz# derivada de K(h) en función de z.
        R[i]=-theta_previo[i]+theta_actual[i]-dt*(caras_internas_k_h_derivada_doble+doble_derivda_h+k_h_interno)
    #R[0]=h[0]-h_inferior_celia
    #R[-1]= h[-1]-h_superior_celia
    R[0]=theta_actual[0]-theta_evaluar(h_inferior_celia, theta_s, theta_r, alfa, n, m, N_z)
    R[-1]= theta_actual[-1]-theta_evaluar(h_superior_celia, theta_s, theta_r, alfa, n, m, N_z)
    
    return R

def Jacobiano (K_h, h, dthetha,dt,dz,N_z,dkdh):
    '''Función para calcular el jacobiano.
    párametros:
    K_h: lista. Conductividad hidráulica (cm/s)
     h: lista. Cabezal de presión (cm)
     dtheta:lista. Derivada del theta en funcion del tiempo
    dkdh: lista. Derivada de K en función de h
    dz:número (cm). Diferencia de un punto vertical a otro. '''
    
    J=np.zeros((N_z,N_z))

    for i in range (1,N_z-1):
        #Nodo de la izquierda
        J[i,i-1]=- dt*(dkdh[i-1]+1)/((dz)**(2))
        #Nodo central
        J[i,i]=dthetha[i]+dt*(((2*dkdh[i])+2)/((dz)**(2))+dkdh[i]/((dz)**(1)))
        #Nodo derecha
        J[i,i+1]=-dt*((dkdh[i+1])/((dz)**(2))+(1/((dz)**(2)))+dkdh[i+1]/dz)
    J[0,0]=dthetha[0]
    J[-1,-1]=dthetha[-1]
    return J


Rbueno=residuo (K_h,h_previo, h, dthetha,dt,dz,h_inferior_celia,h_superior_celia, Nz)
Jbueno=Jacobiano (K_h, h, dthetha,dt,dz,Nz,dkdh)