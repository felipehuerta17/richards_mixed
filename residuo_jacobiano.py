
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
        doble_derivda_h=(h[i+1]-2*h[i]+h[i-1])/(dz)**2 #doble derivada de h en función de z
        k_h_interno=(K_h[i+1]-K_h[i])/dz# derivada de K(h) en función de z.
        h_interno=(h[i+1]-h[i])/dz
        R[i]=(-theta_previo[i]+theta_actual[i])/dt-(k_h_interno*h_interno+doble_derivda_h*K_h[i]+k_h_interno)
    #R[0]=h[0]-h_inferior_celia
    #R[-1]= h[-1]-h_superior_celia
    R[0]=(theta_actual[0]-theta_evaluar(h[0], theta_s, theta_r, alfa, n, m, N_z))/dt-(-K_h[0]*((-h[1]+h[0])/dz+1))/dz
    R[-1]= (theta_actual[-1]-theta_evaluar(h[-1], theta_s, theta_r, alfa, n, m, N_z))/dt-(-K_h[-1]*((-h[-2]+h[-1])/dz+1))/dz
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
        doble_derivda_h=(h[i+1]-2*h[i]+h[i-1])/(dz)**2 #doble derivada de h en función de z
        k_h_interno=(K_h[i+1]-K_h[i])/dz# derivada de K(h) en función de z.
        h_interno=(h[i+1]-h[i])/dz
        #Nodo de la izquierda
        J[i,i-1]=-(K_h[i])/((dz)**(2))
        #Nodo central
        J[i,i]=dthetha[i]/dt-(((-dkdh[i]))*h_interno/((dz) )+k_h_interno/dz-2*K_h[i]/((dz)**2)+doble_derivda_h*dkdh[i]+dkdh[i]/dz)
        #Nodo derecha
        J[i,i+1]=-((dkdh[i+1]*h_interno)/((dz))+(k_h_interno)/dz+K_h[i]/(dz)**(2)-dkdh[i+1]/dz)
    J[0,0]=dthetha[0]/dt+(dkdh[0]*((-h[0]+h[1])/dz+1)-K_h[0]/dz)/dz
    J[-1,-1]=dthetha[-1]/dt+(dkdh[-1]*((-h[-2]+h[-1])/dz+1)-K_h[-1]/dz)/dz
    J[-1,-2]=-K_h[-1]*h[-2]/(dz)**2
    J[0,1]=-K_h[0]*h[-2]/(dz)**2
    return J
   


Rbueno=residuo (K_h,h_previo, h, dthetha,dt,dz,h_inferior_celia,h_superior_celia, Nz)
Jbueno=Jacobiano (K_h, h, dthetha,dt,dz,Nz,dkdh)