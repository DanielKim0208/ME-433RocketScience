import numpy as np 
from scipy.optimize import brentq 

def BetaFromTheta (m, gamma, theta):
    Theta = np.deg2rad(theta)
    M = m ** 2
    L = np.sqrt(((M-1) ** 2 - 3 * (1 + ((gamma - 1)/2)*M) * (1 + ((gamma + 1)/2)*M) * np.tan(Theta) ** 2))
    X = ((M - 1) ** 3 - 9*(1 + ((gamma - 1)/2)*M)* (1 + ((gamma - 1)/2)*M + ((gamma+1)/4)* M**2) * (np.tan(Theta) **2))/ (L** 3)

    tanBeta_numerator_weak = M - 1 + 2 * L * np.cos((4*np.pi + np.arccos(X)) / 3)
    tanBeta_numerator_strong = M - 1 + 2 * L * np.cos((np.arccos(X)) / 3)
    tanBeta_denominator = 3 * (1 + ((gamma - 1)/ 2) * M)* np.tan(Theta)
    tanBeta_strong = tanBeta_numerator_strong/tanBeta_denominator
    tanBeta_weak = tanBeta_numerator_weak/tanBeta_denominator
    return np.rad2deg(np.arctan(tanBeta_strong)), np.rad2deg(np.arctan(tanBeta_weak))

def ThetaFromBeta (m, gamma, beta):
    M = m **2
    Beta = np.deg2rad(beta)
    tanTheta = 2 * (1/ np.tan(Beta)) * (M * np.sin(Beta)**2 -1)/(M*(gamma + np.cos(2*Beta))+2)
    return np.rad2deg(np.atan(tanTheta))

def ObliqueShock(M_1,gamma, theta):
    #Function that takes incoming Mach Number(M_1), ratio of specific heats(gamma), and turning angle(theta)
    #to return pressure ratio(P), temperature ratio(T), and outgoing Mach number(M_2)
    # In the process, calculate normal element of M_1 denoted M_1_n
    # In the process, calculate density ratio Rho
    beta_strong, beta_weak = BetaFromTheta(M_1, gamma, theta)


    # M_1_n and Rho calculation
    M_1_n = M_1 * np.sin(np.deg2rad(beta_weak))
    Rho = ((gamma + 1) * (M_1_n * M_1_n)) / ((gamma - 1) * (M_1_n * M_1_n)+2)
    P = 1 + (((2 * gamma) / (gamma + 1)) * (M_1_n * M_1_n - 1))
    T = (1 / Rho) * P
    M_2_n_squared = ((M_1_n * M_1_n) + (2 / (gamma - 1))) / ((((2 * gamma) / (gamma - 1)) * (M_1_n * M_1_n)) - 1)
    M_2_n = np.sqrt(M_2_n_squared)
    M_2 = M_2_n / np.sin(np.deg2rad(beta_weak - theta))


    # The stagnation pressure loss for the case of oblique shock should be calculated in the form of stagnation pressure loss in the normal element of M1
    M = M_1_n ** 2
    stagLoss_pt1 = (((gamma + 1) * M )/((gamma - 1) * M + 2)) ** (gamma/(gamma-1))
    stagLoss_pt2 = ((gamma+1)/(2 * gamma * M - (gamma - 1))) ** (1/(gamma-1))
    stagLoss = stagLoss_pt1 * stagLoss_pt2

    return P, T, M_2, Rho, stagLoss

#Normal Shock function from HW5
def NormalShock(m_1, gamma):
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
 
 def NSTemperature(m_1, gamma): 
    M = m_1 ** 2 
    relation = ((2*gamma*M - (gamma -1))*((gamma-1)*M+2))/((gamma+1)**2*M)
    return relation

 def NSDensity(m_1, gamma): 
    M = m_1**2 
    relation = (gamma+1)*M/(2 + (gamma - 1)*M)
    return relation

 return NSPressure(m_1, gamma), NSTemperature(m_1,gamma), NSMach(m_1, gamma), NSDensity(m_1,gamma), NSStagPressure(m_1,gamma)



#Takes in m and gamma to return nu_m, deflection angle in radian
def PrandtlMeyer (m, gamma): 
    M = m **2 
    nu_m = np.sqrt(((gamma+1)/(gamma-1))) * np.atan(np.sqrt(((gamma-1)/(gamma+1))*(M-1))) - np.atan(np.sqrt(M-1))
    return nu_m

#Brentq is part of the Scipy otpimization package, that utilizes Brents method to find the solution to m from nu_m
def InversePrandtlMeyer (nu_m, gamma):
    m = brentq(lambda m: PrandtlMeyer(m, gamma) - nu_m, 1, 1e6)
    return m

#ExpansionWave function takes in m_i, gamma, theta (deflection in degrees) and P_i, and outputs pressure and m_2
def ExpansionWave(m_i, gamma, theta, P_i): 
    nu_m_i = PrandtlMeyer(m_i, gamma)    
    nu_m_2 = nu_m_i + np.deg2rad(abs(theta))
    m_2 = InversePrandtlMeyer(nu_m_2, gamma)

    M_i = m_i ** 2 
    M_2 = m_2 ** 2

#P_ratio = P_i/P_2
    P_ratio = ((1+ ((gamma-1)/2) * M_2)/(1 + ((gamma-1)/2) * M_i)) ** ((gamma)/(gamma-1))
    P_2 = P_i/P_ratio 

    return P_2, m_2


print("supersonic functions compile complete")
