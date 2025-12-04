#preface: this is mildly disorganized and I apologize
import numpy as np
import sympy as sp
from sympy import symbols, diff

#definitions
#me = 5.972e24  # Mass of the Earth (kg)
#mj = 1.898e27  # Mass of Jupiter (kg)
#ma = 1e13  # Mass of the asteroid (kg)
#I was going to something with this but my motivation wavered
G, t, M, me, re, re_dot, phie_dot, ma, ra, ra_dot, phia_dot, mj, rj, rj_dot, phij_dot, rae, raj, rje, phie, phia, phij = symbols('G t M me re re_dot phie_dot ma ra ra_dot phia_dot mj rj rj_dot phij_dot rae raj rje phie phia phij')


#starting with T & U
#Kinetic energies found by hand
Te = 0.5 * me * (re_dot**2 + (re**2) * (phie_dot**2))
Ta = 0.5 * ma * (ra_dot**2 + (ra**2) * (phia_dot**2))
Tj = 0.5 * mj * (rj_dot**2 + (rj**2) * (phij_dot**2))
KE_tot = Te + Ta + Tj
print("Kinetic energy:", Te, Ta, Tj)

#Potential energies found by hand
U = -G*((M*me/re) + (M*ma/ra) + (M*mj/rj) + (me*ma/rae) + (ma*mj/raj) + (mj*me/rje))
print("Potential Energy:", U)

#Lagrangian
L = KE_tot - U
print("Lagrangian:", L)

#EOMS for re, phie, ra, phia, rj, phij
#re 
dL_dre = sp.diff(L, re)          # ∂L/∂re

dL_dredot = sp.diff(L, re_dot)   # ∂L/∂qre_dot
d_dt_dL_dredot = sp.diff(dL_dredot, t)
re_eom = d_dt_dL_dredot - dL_dre #eom for re

#phie
dL_dphie = sp.diff(L, phie)          # ∂L/∂phie

dL_dphiedot = sp.diff(L, phie_dot)   # ∂L/∂qphie_dot
d_dt_dL_dphidot = sp.diff(dL_dphiedot, t)
phie_eom = d_dt_dL_dphidot - dL_dphie #eom for phie

#ra
dL_dra = sp.diff(L, ra)          # ∂L/∂ra

dL_dradot = sp.diff(L, ra_dot)   # ∂L/∂qra_dot
d_dt_dL_dradot = sp.diff(dL_dradot, t)
ra_eom = d_dt_dL_dradot - dL_dra #eom for ra

#phia
dL_dphia = sp.diff(L, phia)          # ∂L/∂phie

dL_dphiadot = sp.diff(L, phia_dot)   # ∂L/∂qphie_dot
d_dt_dL_dphiadot = sp.diff(dL_dphiadot, t)
phia_eom = d_dt_dL_dphiadot - dL_dphia #eom for phie

#rj
dL_drj = sp.diff(L, rj)          # ∂L/∂rj

dL_drjdot = sp.diff(L, rj_dot)   # ∂L/∂qrj_dot
d_dt_dL_drjdot = sp.diff(dL_drjdot, t)
rj_eom = d_dt_dL_drjdot - dL_drj #eom for rj
    
#phij
dL_dphij = sp.diff(L, phij)          # ∂L/∂phij

dL_dphijdot = sp.diff(L, phij_dot)   # ∂L/∂qphij_dot
d_dt_dL_dphijdot = sp.diff(dL_dphijdot, t)
phij_eom = d_dt_dL_dphijdot - dL_dphij #eom for phij

print("Equation of Motion, re:", re_eom)
print("Equation of Motion, phie:", phie_eom)
print("Equation of Motion, ra:", ra_eom)
print("Equation of Motion, phia:", phia_eom)
print("Equation of Motion, rj:", rj_eom)
print("Equation of Motion, phij:", phij_eom)
