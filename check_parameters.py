"""
Independent checks of the parameters stored in Simulation Tenary.apwz (no Aspen needed).

Run:   python check_parameters.py
Needs: numpy, scipy

1. NRTL: water-IPE mutual solubility with the NRTL-PR1 parameters (should give 0.0291 / 0.0021 like Aspen).
2. NRTL: flash at the mid-point of Frere's 13 tie lines with the NRTL-PR3 set (mean error 0.0046).
3. CPA: conversion of literature a0, b, c1 into Aspen CPATC, CPAPC, CPAM.
"""
import numpy as np
from scipy.optimize import fsolve

T = 298.15
# ---------------- NRTL (Aspen convention: tau_ij = a_ij + b_ij/T) ----------
# components: 0 water, 1 IPA, 2 IPE
a = np.zeros((3, 3)); alpha = np.zeros((3, 3))
def setp(i, j, aij, aji, al):
    a[i, j], a[j, i] = aij, aji; alpha[i, j] = alpha[j, i] = al
setp(0, 1, 3.29126506, -0.917136542, 0.3)   # R-NRTL-PR3
setp(0, 2, 4.87956932, 1.89283060, 0.2)     # R-NRTL-PR1
setp(1, 2, -1.05142145, 3.23138778, 0.3)    # R-NRTL-PR3
tau = a.copy(); G = np.exp(-alpha * tau)

def lngam(x):
    x = np.asarray(x, float); n = len(x)
    out = np.zeros(n)
    for i in range(n):
        s1 = sum(x[j]*tau[j, i]*G[j, i] for j in range(n)) / sum(x[k]*G[k, i] for k in range(n))
        s2 = 0
        for j in range(n):
            den = sum(x[k]*G[k, j] for k in range(n))
            s2 += x[j]*G[i, j]/den*(tau[i, j] - sum(x[m]*tau[m, j]*G[m, j] for m in range(n))/den)
        out[i] = s1 + s2
    return out

# binary water-IPE LLE
def eqs(v):
    xw1, xw2 = v
    x1 = np.array([xw1, 0, 1-xw1]); x2 = np.array([xw2, 0, 1-xw2])
    g1, g2 = lngam(x1), lngam(x2)
    return [np.log(xw1)+g1[0]-np.log(xw2)-g2[0], np.log(1-xw1)+g1[2]-np.log(1-xw2)-g2[2]]
xw_org, xw_aq = fsolve(eqs, [0.03, 0.997])
print(f"NRTL water-IPE LLE: x_w(org)={xw_org:.4f}  x_IPE(aq)={1-xw_aq:.4f}   (Aspen: 0.0291 / 0.0021)")

# gamma of water in water-IPA at x_w=0.1 and of IPA at x_w=0.98 (liquid only)
for xw in (0.0903, 0.1):
    print(f"NRTL gamma_w at x_w={xw}: {np.exp(lngam([xw,1-xw,0])[0]):.3f}")
print(f"NRTL gamma_w inf dil in IPA: {np.exp(lngam([1e-8,1-1e-8,0])[0]):.3f}; gamma_IPA inf in water: {np.exp(lngam([1-1e-8,1e-8,0])[1]):.3f}")

# ternary tie lines vs TERNARY data (Frere Table II, mole fraction) -> NRTL flash at overall midpoint
tern = np.array([
 [0.0429,0.045,0.9762,0.0219],[0.0621,0.0899,0.9658,0.0319],[0.0754,0.1265,0.9583,0.0393],
 [0.0964,0.1719,0.9528,0.0448],[0.1247,0.2008,0.9468,0.0508],[0.1712,0.2528,0.9415,0.0558],
 [0.2034,0.2793,0.9385,0.0586],[0.2597,0.3203,0.9334,0.0638],[0.3352,0.3507,0.9235,0.0729],
 [0.4096,0.3561,0.9083,0.0867],[0.4855,0.3456,0.8959,0.0977],[0.5451,0.3233,0.8830,0.1085],
 [0.6149,0.2905,0.8656,0.1233]])

def flash(z, guess1, guess2):
    def f(v):
        x1 = np.array([v[0], v[1], 1-v[0]-v[1]]); x2 = np.array([v[2], v[3], 1-v[2]-v[3]])
        beta = v[4]
        K = np.log(x1)+lngam(x1)-np.log(x2)-lngam(x2)
        mb = beta*x1+(1-beta)*x2-z
        return [K[0], K[1], K[2], mb[0], mb[1]]
    v = fsolve(f, [*guess1, *guess2, 0.5], full_output=True)
    return v[0], v[2]

dev = []
for r in tern:
    x1 = np.array([r[0], r[1], 1-r[0]-r[1]]); x2 = np.array([r[2], r[3], 1-r[2]-r[3]])
    z = 0.5*(x1+x2)
    sol, ok = flash(z, r[:2], r[2:])
    if ok == 1:
        dev.append(np.abs(sol[:4]-r).mean())
        print(f"tie exp {r}  NRTL {np.round(sol[:4],4)}")
    else:
        print("no convergence", r)
print(f"NRTL mean |dx| on 13 TERNARY tie lines (4 mole fractions each): {np.mean(dev):.4f}")

# ---------------- CPA pure-parameter conversion check ----------------------
R = 0.08314
def conv(b, a0, c1, Tc):
    # unknowns Tcm, Pcm, m ; b = 0.08664 R Tcm/Pcm ; ac = 0.42748 R^2 Tcm^2/Pcm
    def f(v):
        Tcm, Pcm, m = v
        ac = 0.42748*R**2*Tcm**2/Pcm
        return [0.08664*R*Tcm/Pcm - b, ac*(1+m)**2 - a0*(1+c1)**2,
                m/((1+m)*np.sqrt(Tcm)) - c1/((1+c1)*np.sqrt(Tc))]
    return fsolve(f, [Tc*0.6, 100, c1])
for name, b, a0, c1, Tc, eps, beta in [("water", 0.0145, 1.2277, 0.6736, 647.13, 166.55, 0.0692),
                                       ("IPA", 0.0641, 10.6019, 0.9468, 508.3, 210.00, 0.0091)]:
    Tcm, Pcm, m = conv(b, a0, c1, Tc)
    # check a(T) equality at 298.15
    ac = 0.42748*R**2*Tcm**2/Pcm
    aA = ac*(1+m*(1-np.sqrt(T/Tcm)))**2; aL = a0*(1+c1*(1-np.sqrt(T/Tc)))**2
    print(f"CPA {name}: Tcm={Tcm:.2f} K Pcm={Pcm:.3f} bar m={m:.4f} eps/R={eps/R:.1f} K  a(298) Aspen/lit={aA/aL:.5f}")
w = 0.3387
print(f"IPE SRK m = {0.480+1.574*w-0.176*w**2:.4f}")

