#HW5 file as seperate py for import to main 

import numpy as np 
from scipy.optimize import brentq 


#MachFromArea function takes in the Area ratio, gamma, type
def MachFromArea (A_ratio, gamma, type):
    
    #This is the 'sub-function' that returns Area ratio subtracted by the given Area ratio to be optimized by Brentq, where solution will be zero.  
    def f (m_i):
        Relation = (1/(m_i ** 2)) * ((2/(gamma +1)) * (1 + ((gamma - 1)/2 * (m_i ** 2)))) ** ((gamma+1)/(gamma-1))
        return Relation - A_ratio ** 2
    
    if type == "subsonic":
        return brentq(f, 0.001, 1)
    else:
        return brentq(f, 1, 10)


# I verified Using the NASA Isentropic Flow calculator : https://www.grc.nasa.gov/www/k-12/airplane/isentrop.html
print(MachFromArea(1.1, 1.4, "subsonic"))   
print(MachFromArea(2.0, 1.4, "supersonic"))  


#The function finds Mach number from the given pressure ratio. It sweeps only from 0.528 to 1, to not account for the supersonic case. 
def MachFromPressure(P_ratio, gamma): 
    def f(m_i): 
        M = m_i ** 2 
        Relation = (1 + ((gamma-1)/2)*M) **((-gamma)/(gamma-1))
        return Relation - P_ratio
    return brentq(f,0, 100)


def PressureRatio(A_ratio, gamma, type): 
    m = MachFromArea(A_ratio, gamma, type)
    M = m * m
    P_ratio = (1 + ((gamma -1)/2) * M) ** (-gamma / (gamma - 1))
    return P_ratio

def AreaRatio(m_i, gamma): 
    M = m_i ** 2 
    A_ratio = np.sqrt(1/M * ((2/(gamma+1))*(1 + ((gamma-1)/2) * M)) ** ((gamma+1)/(gamma-1)))
    return A_ratio

# This function calculates the mach after the normal shock using the Normal Shock relations
def NSMach(m_1, gamma): 
    M = m_1 ** 2 
    Mach = ((gamma -1) * M + 2)/(2 * gamma * M - (gamma - 1))
    return np.sqrt(Mach)

#This function calculates the pressure ratio P2/P1 after the normal shock using the Normal Shock relations
def NSPressure(m_1, gamma): 
    M = m_1 **2 
    return (2* gamma * M - (gamma -1)) / (gamma + 1)

#This function calculates the stag pressure ratio
def NSStagPressure(m_1, gamma): 
    M = m_1 ** 2
    relation = ((((gamma + 1) * M)/((gamma -1)*M + 2)) ** (gamma/(gamma -1))) * ((gamma +1)/((2*gamma*M)-(gamma-1))) ** (1/(gamma-1))
    return relation
