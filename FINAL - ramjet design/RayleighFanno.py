import numpy as np


def stagTemp(m, gamma, T): 
    M = m ** 2
    T_stag = (1 + ((gamma - 1)/2 ) * M) * T
    return T_stag

def T_Ostar_ratio(m, gamma): 
    M = m ** 2
    return ((gamma + 1)*M)/((1+gamma*M)**2) * (2 + (gamma - 1)* M)


def RayleighFlow(m_i, m_2, gamma, T_i):
    
    T_O1star_ratio = T_Ostar_ratio(m_i, gamma)
    T_O2star_ratio = T_Ostar_ratio(m_2, gamma)
   
    T_O1 = stagTemp(m_i, gamma, T_i)
    T_Ostar = T_O1/T_O1star_ratio
    T_O2 = T_O2star_ratio * T_Ostar

    q = 1.005 * (T_O2 - T_O1)

    return q

def FannoFlow(m, gamma, D, f): 
    M = m ** 2 
    fanno = ((1-M)/(gamma * M)) + (((gamma + 1)/(2 * gamma))) * np.log(((gamma + 1)*M)/(2 + (gamma -1)*M))
    Lstar = (fanno * D)/(4 * f)
    return(fanno, Lstar)