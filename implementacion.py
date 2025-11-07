from residuo_jacobiano import *
import numpy as np

def h_guess(J, R):

    '''Funcion que permite saber el delta de h que resuelve el sistema J*delta_h=-R '''
    #J*delta_h=-R
    dh=np.linalg.solve(J,-R)
    return dh







