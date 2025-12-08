import numpy as np
from parameters import *
from init_IBVP_celia import *

def theta_h1(h, theta_s, theta_r, alfa, n, m,N_z):
    '''
    Calculate the volumetric water content theta(h) based on the soil water retention curve.
        Parameters: 
        h : array-like
            Soil water pressure head (cm)
        theta_s : float
            Saturated water content
        theta_r : float
            Residual water content
        alfa : float
            Inverse of air entry suction (cm^-1)
        n : float
            Pore size distribution index
        m : float
            1 - 1/n
    '''
    theta_h=np.zeros(N_z)#inicializar el vector de los thethas
    for i in range(len(h)):
        if h[i]<0:
            theta_h[i] = theta_r + (theta_s - theta_r) / (1.0 + (alfa*-h[i])**n)**m
        else: #si el h es positivo, el suelo se satura
            theta_h[i]=theta_s
    return theta_h

def K_h1 (h,alfa, n,m, Ks,N_z):
  '''Conductividad hidráulica en función del cabezal de presión (cm/s)
  Parameters: 
        h : array-like
            Soil water pressure head (cm)
    
        alfa : float
            Inverse of air entry suction (cm^-1)
        n : float
            Pore size distribution index
        m : float
            1 - 1/n
    '''
  
  k_h_evaluado=np.zeros(N_z)# Iniciar el vector que lo contiene
  for i in range(len(h)):
    if h[i]>=0:
      k_h_evaluado[i]=Ks#si h es positivo o cero, la conductividad hidráulica es equivalente a la conductividad de saturación.
    else:
      numerador=(1.0 - (alfa*-h[i])**(n-1) * (1.0 + (alfa*-(h[i]))**(n) )**(-m) )**2
      denominador= (1.0 + (alfa*-(h[i]))**n )**(m/2.0)
      k_h_evaluado[i]=Ks*numerador/denominador #general balance mass_conservative
  return k_h_evaluado

def dtheta1(h, theta_s,theta_r,m,n, alpha,N_z):
    '''Derivada de thetha en función del tiempo
  Parameters: 
        h : array-like
            Soil water pressure head (cm)
        theta_s : float
            Saturated water content
        theta_r : float
            Residual water content
        alfa : float
            Inverse of air entry suction (cm^-1)
        n : float
            Pore size distribution index
        m : float
            1 - 1/n
    '''

    dthetat12 = np.zeros(N_z)
    for i in range(len(h)):
        if h[i] >= 0:
            termino_1=(theta_s-theta_r) 
            termino_2=-m*((alpha*+h[i])**(n)+1)**(-m-1)
            termino_3=n*(alpha)**(n)*(h[i])**(n-1)

            dthetat12[i]= termino_1*termino_2*termino_3

            
        elif h[i]<0:
            termino_1=(theta_s-theta_r) 
            termino_2=m*(1+(alpha*-h[i])**(n))**(-m-1)
            termino_3=n*(alpha)**(n)*(-h[i])**(n-1)

            dthetat12[i]= termino_1*termino_2*termino_3
    return dthetat12

def dkh1(h,alfa, n,m, Ks,N_z):
    '''
    Calcula la derivada de la conductividad hidráulica con respecto a 
    l cabezal de presión h
    '''

   
    dtkh=np.zeros(len(h))


    for i in range(len(h)):
        if h[i] < 0:
              
        
            
            term1= 1/2 *alfa* (-alfa* h[i])**( n-1)


            term2=(1 + (-alfa* h[i])**n)**(-1 - m/2)

            term3= Ks* m *n*(1 - (-alfa* h[i])**(-1 + n)*(1 + (-alfa* h[i])**n)**(-m))**(2)
            term4=2 *((1 + (-alfa* h[i])**n)**(-m/2)) *(1 - (-alfa* h[i])**(-1 + n)* (1 + (-alfa *h[i])**n)**(-m)) 

            term5=Ks*(alfa* (-alfa* h[i])**(-2 + n)* (1 + (-alfa* h[i])**n)**(-m) *(-1 + n)-
            alfa *(-alfa *h[i])**(-2 + 2 *n)* (1 + (-alfa* h[i])**n)**(-1 - m) * m * n)
           
            dtkh[i]=term1*term2*term3 + term4*term5  

    

            
    

        elif h[i]>=0 :
            
           
            dtkh[i]=0
          

    return dtkh
def theta_evaluar(h, theta_s, theta_r, alfa, n, m,N_z):
    if h<0:
        theta_h = theta_r + (theta_s - theta_r) / (1.0 + (alfa*-h)**n)**m
    else: #si el h es positivo, el suelo se satura
        theta_h=theta_s
    return theta_h




    
        