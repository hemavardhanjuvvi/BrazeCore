"""Thermal and hydraulic rating of the BrazeCore plate-fin cooler.

Cross-flow, both fluids unmixed, offset strip fins on both sides.
j and f: Manglik and Bergles (1995). Rating: effectiveness-NTU.
"""
from math import exp, tanh, sqrt
from CoolProp.CoolProp import PropsSI

# ---------------- duty ----------------
Q_REQ   = 5000.0            # W
T_h_in  = 65 + 273.15       # coolant in, K
V_h     = 15 / 60000        # coolant flow, m3/s (15 L/min)
GLY     = "INCOMP::MEG[0.5]"  # 50 % by mass ethylene glycol in water
T_c_in  = 35 + 273.15       # air in, K
V_c     = 0.30              # air flow at inlet density, m3/s
P_ATM   = 101325.0
P_h     = 3e5
DP_AIR_MAX, DP_LIQ_MAX = 200.0, 20e3   # Pa

# ---------------- core geometry (m) ----------------
G = dict(
    W=0.300,        # coolant flow length (between tank faces)
    D=0.084,        # air flow length (core depth)
    N_air=14, N_liq=15,
    bar=0.008,      # bar width
    t_sheet=0.0008, t_side=0.003,
    air=dict(p=0.0025, h=0.0100, t=0.00015, l=0.006),   # fin pitch, height, thickness, strip length
    liq=dict(p=0.0030, h=0.0030, t=0.00020, l=0.006),
    k=167.0,
)

def osf(Re, s, h, t, l):
    a, d, g = s/h, t/l, t/s
    j = 0.6522*Re**-0.5403*a**-0.1541*d**0.1499*g**-0.0678*(1+5.269e-5*Re**1.340*a**0.504*d**0.456*g**-1.055)**0.1
    f = 9.6243*Re**-0.7422*a**-0.1856*d**0.3053*g**-0.2659*(1+7.669e-8*Re**4.429*a**0.920*d**3.767*g**0.236)**0.1
    return j, f

def side(fin, N, L, B, mdot, mu, cp, k, rho, k_fin):
    """L = flow length, B = open width across the fins, k = fluid conductivity, k_fin = metal conductivity."""
    p, H, t, l = fin["p"], fin["h"], fin["t"], fin["l"]
    s, h = p - t, H - t
    n = B/p                                   # fins across one layer
    Ac = N*n*s*h
    Dh = 4*s*h*l/(2*(s*l + h*l + t*h) + t*s)
    A  = 4*Ac*L/Dh
    Af = N*n*(L/l)*(2*h*l + 2*h*t + t*s)      # fin area
    Gm = mdot/Ac
    Re = Gm*Dh/mu
    j, f = osf(Re, s, h, t, l)
    Pr = mu*cp/k
    hc = j*Gm*cp/Pr**(2/3)
    m  = sqrt(2*hc/(k_fin*t)*(1 + t/l))
    ef = tanh(m*h/2)/(m*h/2)
    eo = 1 - Af/A*(1 - ef)
    dp = 4*f*L/Dh*Gm**2/(2*rho)
    return dict(Ac=Ac, Dh=Dh, A=A, Af=Af, G=Gm, Re=Re, j=j, f=f, Pr=Pr, h=hc, eta_f=ef, eta_o=eo, dp=dp, s=s, hgap=h, V=Gm/rho)

def geom(g=G):
    """Stack height, m."""
    H = g["N_air"]*g["air"]["h"] + g["N_liq"]*g["liq"]["h"] + (g["N_air"]+g["N_liq"]-1)*g["t_sheet"] + 2*g["t_side"]
    return H

def rate(G_=G):
    To_h, To_c = T_h_in-5, T_c_in+15
    rho_hi = PropsSI("D","T",T_h_in,"P",P_h,GLY); mh = rho_hi*V_h
    mc = PropsSI("D","T",T_c_in,"P",P_ATM,"Air")*V_c
    for _ in range(40):
        Th, Tc = (T_h_in+To_h)/2, (T_c_in+To_c)/2
        ph = [PropsSI(x,"T",Th,"P",P_h,GLY) for x in ("V","C","L","D")]
        pc = [PropsSI(x,"T",Tc,"P",P_ATM,"Air") for x in ("V","C","L","D")]
        hs = side(G_["liq"], G_["N_liq"], G_["W"], G_["D"]-2*G_["bar"], mh, *ph, k_fin=G_["k"])
        cs = side(G_["air"], G_["N_air"], G_["D"], G_["W"]-2*G_["bar"], mc, *pc, k_fin=G_["k"])
        Aw = 2*G_["N_air"]*(G_["W"]-2*G_["bar"])*G_["D"]
        Rh, Rc, Rw = 1/(hs["eta_o"]*hs["h"]*hs["A"]), 1/(cs["eta_o"]*cs["h"]*cs["A"]), G_["t_sheet"]/(G_["k"]*Aw)
        UA = 1/(Rh+Rc+Rw)
        Ch, Cc = mh*ph[1], mc*pc[1]
        Cmin, Cr = min(Ch,Cc), min(Ch,Cc)/max(Ch,Cc)
        NTU = UA/Cmin
        eps = 1 - exp(NTU**0.22/Cr*(exp(-Cr*NTU**0.78)-1))
        Q = eps*Cmin*(T_h_in-T_c_in)
        To_h, To_c = T_h_in-Q/Ch, T_c_in+Q/Cc
    # core entrance/exit loss, air side (sharp-edged, sigma from geometry)
    sig = cs["Ac"]/(G_["W"]*geom(G_)); ri=PropsSI("D","T",T_c_in,"P",P_ATM,"Air"); ro=PropsSI("D","T",To_c,"P",P_ATM,"Air")
    Kc, Ke = 0.42*(1-sig**2)+0.4, (1-sig)**2
    g2=cs["G"]**2/(2*ri)
    dp_air = g2*((Kc+1-sig**2)+2*(ri/ro-1)+4*cs["f"]*G_["D"]/cs["Dh"]*ri/pc[3]-(1-sig**2-Ke)*ri/ro)
    return dict(Q=Q, To_h=To_h-273.15, To_c=To_c-273.15, UA=UA, NTU=NTU, eps=eps, Cr=Cr, mh=mh, mc=mc, Rh=Rh, Rc=Rc, Rw=Rw,
                hot=hs, cold=cs, dp_air=dp_air, dp_liq=hs["dp"], sigma=sig, H=geom(G_))

if __name__ == "__main__":
    r = rate()
    for k,v in r.items():
        if isinstance(v,dict): print(k, {a:float(f"{b:.4g}") for a,b in v.items()})
        else: print(f"{k:8s} {v:.4g}")
