#preface: this is mildly disorganized and I apologize
import numpy as np
import sympy as sp
from sympy.physics.mechanics import dynamicsymbols
from sympy import symbols, diff, simplify

G, M, me, ma, mj,t = sp.symbols('G M me ma mj t')

xe = dynamicsymbols('xe')
ye = dynamicsymbols('ye')
ze = dynamicsymbols('ze')
xa = dynamicsymbols('xa')
ya = dynamicsymbols('ya')
za = dynamicsymbols('za')
xj = dynamicsymbols('xj')
yj = dynamicsymbols('yj')
zj = dynamicsymbols('zj')

#re = dynamicsymbols('re')
#ra = dynamicsymbols('ra')
#rj = dynamicsymbols('rj')
#thetae = dynamicsymbols('thetae')
#thetaa = dynamicsymbols('thetaa')
#thetaj = dynamicsymbols('thetaj')
#re_vec = sp.Matrix([re*sp.cos(thetae), re*sp.sin(thetae)])
#ra_vec = sp.Matrix([ra*sp.cos(thetaa), ra*sp.sin(thetaa)])
#rj_vec = sp.Matrix([rj*sp.cos(thetaj), rj*sp.sin(thetaj)])

re_vec = sp.Matrix([xe, ye, ze])
ra_vec = sp.Matrix([xa, ya, za])
rj_vec = sp.Matrix([xj, yj, zj])

#vector derivative
re_dot_vec = re_vec.diff(t)
ra_dot_vec = ra_vec.diff(t)
rj_dot_vec = rj_vec.diff(t)

#scalar derivative
xe_dot = diff(xe, t)
ye_dot = diff(ye, t)
ze_dot = diff(ze, t)
xa_dot = diff(xa, t)
ya_dot = diff(ya, t)
za_dot = diff(za, t)
xj_dot = diff(xj, t)
yj_dot = diff(yj, t)
zj_dot = diff(zj, t)

xe_ddot = diff(xe, t, 2)
ye_ddot = diff(ye, t, 2)
ze_ddot = diff(ze, t, 2)
xa_ddot = diff(xa, t, 2)
ya_ddot = diff(ya, t, 2)
za_ddot = diff(za, t, 2)
xj_ddot = diff(xj, t, 2)
yj_ddot = diff(yj, t, 2)
zj_ddot = diff(zj, t, 2)


#For dictionary and cleaning
xe_sym = sp.Symbol('xe')
ye_sym = sp.Symbol('ye')
ze_sym = sp.Symbol('ze')
xa_sym = sp.Symbol('xa')
ya_sym = sp.Symbol('ya')
za_sym = sp.Symbol('za')
xj_sym = sp.Symbol('xj')
yj_sym = sp.Symbol('yj')
zj_sym = sp.Symbol('zj')

xe_dot_sym = sp.Symbol('xe_dot')
ye_dot_sym = sp.Symbol('ye_dot')
ze_dot_sym = sp.Symbol('ze_dot')
xa_dot_sym = sp.Symbol('xa_dot')
ya_dot_sym = sp.Symbol('ya_dot')
za_dot_sym = sp.Symbol('za_dot')
xj_dot_sym = sp.Symbol('xj_dot')
yj_dot_sym = sp.Symbol('yj_dot')
zj_dot_sym = sp.Symbol('zj_dot')

xe_ddot_sym = sp.Symbol('xe_ddot')
ye_ddot_sym = sp.Symbol('ye_ddot')
ze_ddot_sym = sp.Symbol('ze_ddot')
xa_ddot_sym = sp.Symbol('xa_ddot')
ya_ddot_sym = sp.Symbol('ya_ddot')
za_ddot_sym = sp.Symbol('za_ddot')
xj_ddot_sym = sp.Symbol('xj_ddot')
yj_ddot_sym = sp.Symbol('yj_ddot')
zj_ddot_sym = sp.Symbol('zj_ddot')

subs_dict = {
    xe: xe_sym,
    ye: ye_sym,
    ze: ze_sym,
    xa: xa_sym,
    ya: ya_sym,
    za: za_sym,
    xj: xj_sym,
    yj: yj_sym,
    zj: zj_sym,

    sp.diff(xe, t): xe_dot_sym,
    sp.diff(ye, t): ye_dot_sym,
    sp.diff(ze, t): ze_dot_sym,
    sp.diff(xa, t): xa_dot_sym,
    sp.diff(ya, t): ya_dot_sym,
    sp.diff(za, t): za_dot_sym,
    sp.diff(xj, t): xj_dot_sym,
    sp.diff(yj, t): yj_dot_sym,
    sp.diff(zj, t): zj_dot_sym,

    sp.diff(xe, t, 2): xe_ddot_sym,
    sp.diff(ye, t, 2): ye_ddot_sym,
    sp.diff(ze, t, 2): ze_ddot_sym,
    sp.diff(xa, t, 2): xa_ddot_sym,
    sp.diff(ya, t, 2): ya_ddot_sym,
    sp.diff(za, t, 2): za_ddot_sym,
    sp.diff(xj, t, 2): xj_ddot_sym,
    sp.diff(yj, t, 2): yj_ddot_sym,
    sp.diff(zj, t, 2): zj_ddot_sym,
}


#velocities for KE
ve = re_dot_vec.dot(re_dot_vec)
va = ra_dot_vec.dot(ra_dot_vec)
vj = rj_dot_vec.dot(rj_dot_vec)


#Kinetic Energy
Te = 0.5 * me * ve
Ta = 0.5 * ma * va
Tj = 0.5 * mj * vj
T_tot = sp.simplify(Te + Ta + Tj)

Te_clean = Te.xreplace(subs_dict)
Ta_clean = Ta.xreplace(subs_dict)
Tj_clean = Tj.xreplace(subs_dict)
print("Kinetic energy:", Te_clean, Ta_clean, Tj_clean)

#Potential energies
re = sp.sqrt(xe**2 + ye**2 + ze**2)
ra = sp.sqrt(xa**2 + ya**2 + za**2)
rj = sp.sqrt(xj**2 + yj**2 + zj**2)
rae = sp.sqrt((re_vec - ra_vec).dot(re_vec - ra_vec))
raj = sp.sqrt((ra_vec - rj_vec).dot(ra_vec - rj_vec))
rje = sp.sqrt((rj_vec - re_vec).dot(rj_vec - re_vec))
U = -G*((M*me/re) + (M*ma/ra) + (M*mj/rj) + (me*ma/rae) + (ma*mj/raj) + (mj*me/rje))
U_clean  = U.xreplace(subs_dict)
print("Potential Energy:", U_clean)

#Lagrangian
L = T_tot - U
L_clean  = L.xreplace(subs_dict)
print("Lagrangian:", simplify(L_clean))
#EOMS for xe, ye, xa, ya, xj, yj
#xe 
dL_dxe = sp.diff(L, xe)          # ∂L/∂xe
dL_dxedot = sp.diff(L, xe_dot)   # ∂L/∂xe_dot
d_dt_dL_dxedot = sp.diff(dL_dxedot, t)
unclean_xe_eom = sp.simplify(d_dt_dL_dxedot - dL_dxe) #eom for xe

#ye
dL_dye = sp.diff(L, ye)          # ∂L/∂ye
dL_dye_dot = sp.diff(L, ye_dot)   # ∂L/∂ye_dot
d_dt_dL_dyedot = sp.diff(dL_dye_dot, t)
unclean_ye_eom = simplify(d_dt_dL_dyedot - dL_dye) #eom for ye

#ze
dL_dze = sp.diff(L, ze)          # ∂L/∂ze
dL_dze_dot = sp.diff(L, ze_dot)   # ∂L/∂ze_dot
d_dt_dL_dzedot = sp.diff(dL_dze_dot, t)
unclean_ze_eom = simplify(d_dt_dL_dzedot - dL_dze) #eom for ze

#xa
dL_dxa = sp.diff(L, xa)          # ∂L/∂xa
dL_dxadot = sp.diff(L, xa_dot)   # ∂L/∂xa_dot
d_dt_dL_dxadot = sp.diff(dL_dxadot, t)
unclean_xa_eom = sp.simplify(d_dt_dL_dxadot - dL_dxa) #eom for xa

#ya
dL_dya = sp.diff(L, ya)          # ∂L/∂ya
dL_dya_dot = sp.diff(L, ya_dot)   # ∂L/∂ya_dot
d_dt_dL_dyadot = sp.diff(dL_dya_dot, t)
unclean_ya_eom = sp.simplify(d_dt_dL_dyadot - dL_dya) #eom for ya

#za
dL_dza = sp.diff(L, za)          # ∂L/∂za
dL_dzadot = sp.diff(L, za_dot)   # ∂L/∂za_dot
d_dt_dL_dzadot = sp.diff(dL_dzadot, t)
unclean_za_eom = sp.simplify(d_dt_dL_dzadot - dL_dza) #eom for za

#xj 
dL_dxj = sp.diff(L, xj)          # ∂L/∂xj
dL_dxjdot = sp.diff(L, xj_dot)   # ∂L/∂xj_dot
d_dt_dL_dxjdot = sp.diff(dL_dxjdot, t)
unclean_xj_eom = sp.simplify(d_dt_dL_dxjdot - dL_dxj) #eom for xj

#yj
dL_dyj = sp.diff(L, yj)          # ∂L/∂yj
dL_dyjdot = sp.diff(L, yj_dot)   # ∂L/∂yj_dot
d_dt_dL_dyjdot = sp.diff(dL_dyjdot, t)
unclean_yj_eom = sp.simplify(d_dt_dL_dyjdot - dL_dyj) #eom for yj

#zj
dL_dzj = sp.diff(L, zj)          # ∂L/∂zj
dL_dzjdot = sp.diff(L, zj_dot)   # ∂L/∂zj_dot
d_dt_dL_dzjdot = sp.diff(dL_dzjdot, t)
unclean_zj_eom = sp.simplify(d_dt_dL_dzjdot - dL_dzj) #eom for zj


#clean up
xe_eom = unclean_xe_eom.xreplace(subs_dict)
ye_eom = unclean_ye_eom.xreplace(subs_dict)
ze_eom = unclean_ze_eom.xreplace(subs_dict)
xa_eom = unclean_xa_eom.xreplace(subs_dict)
ya_eom = unclean_ya_eom.xreplace(subs_dict)
za_eom = unclean_za_eom.xreplace(subs_dict)
xj_eom = unclean_xj_eom.xreplace(subs_dict)
yj_eom = unclean_yj_eom.xreplace(subs_dict)
zj_eom = unclean_zj_eom.xreplace(subs_dict)

xe_eom = sp.simplify(xe_eom)
ye_eom = sp.simplify(ye_eom)
ze_eom = sp.simplify(ze_eom)
xa_eom = sp.simplify(xa_eom)
ya_eom = sp.simplify(ya_eom)
za_eom = sp.simplify(za_eom)
xj_eom = sp.simplify(xj_eom)
yj_eom = sp.simplify(yj_eom)
zj_eom = sp.simplify(zj_eom)

#Final EOMs
print("Equation of Motion, xe:", xe_eom)
print("Equation of Motion, ye:", ye_eom)
print("Equation of Motion, ze:", ze_eom)
print("Equation of Motion, xa:", xa_eom)
print("Equation of Motion, ya:", ya_eom)
print("Equation of Motion, za:", za_eom)
print("Equation of Motion, xj:", xj_eom)
print("Equation of Motion, yj:", yj_eom)
print("Equation of Motion, zj:", zj_eom)

#solve for acceleration
acc_xe_ddot = sp.solve(sp.Eq(unclean_xe_eom, 0), xe_ddot)[0]
acc_ye_ddot = sp.solve(sp.Eq(unclean_ye_eom, 0), ye_ddot)[0]
acc_ze_ddot = sp.solve(sp.Eq(unclean_ze_eom, 0), ze_ddot)[0]
acc_xa_ddot = sp.solve(sp.Eq(unclean_xa_eom, 0), xa_ddot)[0]
acc_ya_ddot = sp.solve(sp.Eq(unclean_ya_eom, 0), ya_ddot)[0]
acc_za_ddot = sp.solve(sp.Eq(unclean_za_eom, 0), za_ddot)[0]
acc_xj_ddot = sp.solve(sp.Eq(unclean_xj_eom, 0), xj_ddot)[0]
acc_yj_ddot = sp.solve(sp.Eq(unclean_yj_eom, 0), yj_ddot)[0]
acc_zj_ddot = sp.solve(sp.Eq(unclean_zj_eom, 0), zj_ddot)[0]

acc_xe_ddot_clean = acc_xe_ddot.xreplace(subs_dict)
acc_ye_ddot_clean = acc_ye_ddot.xreplace(subs_dict)
acc_ze_ddot_clean = acc_ze_ddot.xreplace(subs_dict)
acc_xa_ddot_clean = acc_xa_ddot.xreplace(subs_dict)
acc_ya_ddot_clean = acc_ya_ddot.xreplace(subs_dict)
acc_za_ddot_clean = acc_za_ddot.xreplace(subs_dict)
acc_xj_ddot_clean = acc_xj_ddot.xreplace(subs_dict)
acc_yj_ddot_clean = acc_yj_ddot.xreplace(subs_dict)
acc_zj_ddot_clean = acc_zj_ddot.xreplace(subs_dict)

print("xe acceleration", acc_xe_ddot_clean)
print("ye acceleration", acc_ye_ddot_clean)
print("ze acceleration", acc_ze_ddot_clean)
print("xa acceleration", acc_xa_ddot_clean)
print("ya acceleration", acc_ya_ddot_clean)
print("za acceleration", acc_za_ddot_clean)
print("xj acceleration", acc_xj_ddot_clean)
print("yj acceleration", acc_yj_ddot_clean)
print("zj acceleration", acc_zj_ddot_clean)











