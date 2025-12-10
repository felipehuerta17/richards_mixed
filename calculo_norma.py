import numpy as np
from init_IBVP_celia import * 
from init_IBVP_celia import h
from parameters import *
from algebraic_eqs import *
from residuo_jacobiano import *
from implementacion import *
import matplotlib.pyplot as plt
#función que permite calcular la norma
def calculo_norma (R):
    contador_normal_R=0
    for i in range(len(R)):
        contador_normal_R+=(R[i])**2
    norma=(contador_normal_R)**(1/2)
    return norma