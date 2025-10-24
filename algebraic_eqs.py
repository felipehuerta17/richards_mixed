import numpy as np

def theta_h1(h, theta_s, theta_r, alfa, n, m):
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
    theta_h=np.zeros(len(h))
    for i in range(len(h)):
        if h[i]<0:
            theta_h[i] = theta_r + (theta_s - theta_r) / (1.0 + (alfa*np.abs(h[i]))**n)**m
        else:
            theta_h[i]=theta_s
    return theta_h

def K_h1 (h,alfa, n,m, Ks):
  '''Conductividad hidráulica en función del cabezal de presión'''
  
  k_h_evaluado=np.zeros(len(h))
  # Iniciar el vector que lo contiene
  for i in range(len(h)):
    if h[i]>=0:
      k_h_evaluado[i]=Ks
    else:
      numerador=(1.0 - (alfa*-h[i])**(n-1) * (1.0 + (alfa*-(h[i]))**n )**(-m) )**2
      denominador= (1.0 + (alfa*-(h[i]))**n )**(m/2.0)
      k_h_evaluado[i]=Ks*numerador/denominador #general balance mass_conservative
  return k_h_evaluado

def dtheta1(h, theta_s,theta_r,m,n, alpha):

    dthetat12 = np.zeros(len(h))
    for i in range(len(h)):
        if h[i] >= 0:
            dthetat12[i]=0
        elif h[i]<0:
            termino_1=alpha*(-alpha* h[i])**(-1 + n) 
            termino_2=(1 + (-alpha* h[i])**n)**(-1 -m) 
            termino_3=m* n *(-theta_r + theta_s)

            dthetat12[i]= termino_1*termino_2*termino_3
    return dthetat12