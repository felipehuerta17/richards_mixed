import numpy as np
from parameters import Nz
#Condiciones bordes en el paper de Celia. Ahí, se describe la ecuación de K(h)
h_inicial_celia= -1000 #cm, h(z,t=0)=-1000 cm
h_inferior_celia= - 75 #cm, h(z=0 cm,t)=-75 cm
h_superior_celia=-1000 #cm, h(z=60cm,t)=-1000cm

# metros, h(z=0 cm,t)=-1000 cm}
h = np.ones(Nz) *h_inicial_celia
h[0] = h_inicial_celia
h[0]=h_inferior_celia
h[-1]=h_superior_celia
h_previo=h.copy()
