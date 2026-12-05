"""
Project 2 - Water + IPA + IPE: figures and comparison metrics of the report.

Run:   python make_figures.py
Needs: Python 3.8+, numpy, matplotlib   (pip install -r requirements.txt)

Inputs  (folder data/):
  - Aspen results exported from "Simulation Tenary.apwz":
      ternary_envelope_NRTL.txt / ternary_envelope_CPA.txt   -> Ternary Diagram TERDI-1 / TERDI-2, Phase Envelope tab
      NRTL_WIPA.txt / CPA_WIPA.txt                           -> Binary analysis W-IPR-NR / W-IPR-C (Pxy, 25 C)
      NRTL_IPAIPE.txt / CPA_IPAIPE.txt                       -> Binary analysis IP-IP-NR / IP-IP-C (Pxy, 40 C)
      water_IPE_VLLE.txt                                     -> Binary analysis W-DII-NR / W-DII-C (VLLE, 25 C)
  - Experimental data:
      frere_tableI_binodal_wt.txt, frere_tableII_tielines_mol.txt  (Frere 1949)
      exp_water_IPA_WIPR.txt, exp_IPA_IPE_IPRDII.txt, water_IPE_solubility_exp.txt (NIST TDE in Aspen)
Outputs (folder figures/): fig1_ternary, fig2_vle_gamma, fig3_water_ipe (.pdf and .png)
and the deviation metrics of Table 4 printed on screen.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA, OUT = HERE / "data", HERE / "figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.size": 10, "mathtext.fontset": "dejavuserif"})
C_N, C_C = "#1f3a93", "#c0392b"          # NRTL-PR blue, CPA red
MW = np.array([102.175, 18.015, 60.095])  # g/mol: IPE, water, IPA


def load(name):
    return np.loadtxt(DATA / name, comments="#", skiprows=0 if name.startswith(("exp", "frere", "ternary")) else 1)


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{name}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


# =====================================================================
# 1. TERNARY LLE DIAGRAM
# =====================================================================
# Experimental binodal: weight percent -> mole fraction, x_i = (w_i/M_i) / sum_j (w_j/M_j)
w = load("frere_tableI_binodal_wt.txt")                # columns: IPE, water, IPA (wt %)
n = w / MW
x = n / n.sum(axis=1, keepdims=True)
exp_w, exp_ipa = x[:, 1], x[:, 2]
ties = load("frere_tableII_tielines_mol.txt")          # x_w,org  x_IPA,org  x_w,aq  x_IPA,aq
env = {"NRTL-PR": load("ternary_envelope_NRTL.txt"), "CPA": load("ternary_envelope_CPA.txt")}
for k in env:                                          # order the Aspen envelope from IPE side to water side
    env[k] = env[k][np.argsort(env[k][:, 0])]


def distance_to_curve(px, py, curve):
    """Shortest distance from point (px, py) to the line segments of the model curve."""
    a = curve[:-1]
    d = np.diff(curve, axis=0)
    t = np.clip(((px - a[:, 0]) * d[:, 0] + (py - a[:, 1]) * d[:, 1]) / (d ** 2).sum(axis=1), 0, 1)
    return np.min(np.hypot(a[:, 0] + t * d[:, 0] - px, a[:, 1] + t * d[:, 1] - py))


print("TERNARY LLE, 25 C (distance to Frere Table I, mole fraction)")
print(f"  experiment: max x_IPA = {exp_ipa.max():.3f}")
for name, curve in env.items():
    D = np.array([distance_to_curve(a, b, curve) for a, b in zip(exp_w, exp_ipa)])
    print(f"  {name:8s} AAD={D.mean():.4f} RMS={np.sqrt((D**2).mean()):.4f} max={D.max():.4f} "
          f"ether branch={D[:20].mean():.4f} aqueous branch={D[20:].mean():.4f} max x_IPA={curve[:, 1].max():.3f}")

# Triangle coordinates: IPE at (0,0), water at (1,0), IPA at the top
H = np.sqrt(3) / 2
def tri(xw, xi):
    return np.asarray(xw) + 0.5 * np.asarray(xi), H * np.asarray(xi)

fig, ax = plt.subplots(figsize=(7.0, 6.0))
for t in np.arange(0.1, 1.0, 0.1):                     # grid lines and tick labels
    for p, q in [((t / 2, t * H), (1 - t / 2, t * H)), ((t, 0), (t / 2, t * H)), ((t, 0), (0.5 + t / 2, (1 - t) * H))]:
        ax.plot([p[0], q[0]], [p[1], q[1]], color="#e3e3e3", lw=0.5, zorder=0)
    ax.text(t, -0.022, f"{t:.1f}", ha="center", va="top", fontsize=7.5)
    ax.text(1 - t / 2 + 0.018, t * H, f"{t:.1f}", va="center", fontsize=7.5)
    ax.text((1 - t) / 2 - 0.018, (1 - t) * H, f"{t:.1f}", ha="right", va="center", fontsize=7.5)
ax.plot([0, 1, 0.5, 0], [0, 0, H, 0], "k-", lw=1)
for k, r in enumerate(ties):
    X, Y = tri([r[0], r[2]], [r[1], r[3]])
    ax.plot(X, Y, color="0.45", lw=0.7, ls=":", label="exp. tie lines, Frere Table II" if k == 0 else None)
    ax.plot(X, Y, "s", ms=3, mfc="white", mec="0.35", mew=0.7)
for (name, curve), c, ls in zip(env.items(), [C_N, C_C], ["-", "--"]):
    ax.plot(*tri(curve[:, 0], curve[:, 1]), ls, color=c, lw=1.8, label=name)
ax.plot(*tri(exp_w, exp_ipa), "ko", ms=3.2, label="exp. binodal, Frere Table I")
ax.text(-0.03, -0.03, "IPE", ha="right", fontweight="bold")
ax.text(1.03, -0.03, "H$_2$O", fontweight="bold")
ax.text(0.5, H + 0.03, "IPA", ha="center", fontweight="bold")
ax.text(0.5, -0.085, "mole fraction water", ha="center", fontsize=9)
ax.text(0.87, 0.50, "mole fraction IPA", rotation=-60, ha="center", fontsize=9)
ax.text(0.13, 0.50, "mole fraction IPE", rotation=60, ha="center", fontsize=9)
ax.legend(loc="upper right", fontsize=8)
ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-0.1, 1.1); ax.set_ylim(-0.12, H + 0.07)
save(fig, "fig1_ternary")

# =====================================================================
# 2. BINARY VLE (water-IPA, IPA-IPE) AND ACTIVITY COEFFICIENTS
# =====================================================================
wipr = load("exp_water_IPA_WIPR.txt")                  # x_water, P (Pa), y_water
ipe = load("exp_IPA_IPE_IPRDII.txt")                   # x_IPA, P (Pa)
nw, cw = load("NRTL_WIPA.txt"), load("CPA_WIPA.txt")   # Aspen: x, P (bar), y
ni, ci = load("NRTL_IPAIPE.txt"), load("CPA_IPAIPE.txt")

print("\nBINARY VLE (model interpolated at experimental x)")
for label, exp, models, has_y in [("water-IPA 25 C", wipr, {"NRTL-PR": nw, "CPA": cw}, True),
                                  ("IPA-IPE 40 C", ipe, {"NRTL-PR": ni, "CPA": ci}, False)]:
    xe, Pe = exp[:, 0], exp[:, 1] / 1000
    for name, m in models.items():
        Pc = np.interp(xe, m[:, 0], m[:, 1] * 100)
        dev = 100 * abs(Pc - Pe) / Pe
        txt = f"  {label:15s} {name:8s} AAD%P={dev.mean():.2f} max%P={dev.max():.2f} Pmax={m[:, 1].max()*100:.2f} kPa at x={m[m[:, 1].argmax(), 0]:.2f}"
        if has_y:
            inner = (xe > 0) & (xe < 1)
            txt += f" AADy={np.mean(abs(np.interp(xe[inner], m[:, 0], m[:, 2]) - exp[inner, 2])):.4f}"
        print(txt)


def gamma(x, P, y, Psat_water, Psat_ipa):
    """Modified Raoult's law: gamma_i = y_i P / (x_i Psat_i); pure ends excluded."""
    k = (x > 0) & (x < 1)
    return x[k], y[k] * P[k] / (x[k] * Psat_water), (1 - y[k]) * P[k] / ((1 - x[k]) * Psat_ipa)


fig, ax = plt.subplots(2, 2, figsize=(10.5, 8.0))
a1, a2, a3, a4 = ax.ravel()
a1.plot(wipr[:, 0], wipr[:, 1] / 1000, "ko", ms=4.5, label="exp. $x$ (W-IPR)")
a1.plot(wipr[:, 2], wipr[:, 1] / 1000, "ko", mfc="white", ms=4.5, label="exp. $y$ (W-IPR)")
a2.plot(ipe[:, 0], ipe[:, 1] / 1000, "ko", ms=4, label="exp. $x$ (IPR-DII)")
xe, gwe, gie = gamma(wipr[:, 0], wipr[:, 1], wipr[:, 2], 3161, 5866)
for name, m1, m2, c, ls in [("NRTL-PR", nw, ni, C_N, "-"), ("CPA", cw, ci, C_C, "--")]:
    a1.plot(m1[:, 0], m1[:, 1] * 100, ls, color=c, lw=1.7, label=f"{name} bubble")
    a1.plot(m1[:, 2], m1[:, 1] * 100, ls, color=c, lw=0.8, alpha=0.65, label=f"{name} dew")
    a2.plot(m2[:, 0], m2[:, 1] * 100, ls, color=c, lw=1.7, label=f"{name} bubble")
    a2.plot(m2[:, 2], m2[:, 1] * 100, ls, color=c, lw=0.8, alpha=0.6, label=f"{name} dew (no data)")
    xm, gw, gi = gamma(m1[:, 0], m1[:, 1], m1[:, 2], m1[-1, 1], m1[0, 1])   # model's own Psat
    a3.plot(xm, gw, ls, color=c, lw=1.6, label=name)
    a4.plot(xm, gi, ls, color=c, lw=1.6, label=name)
a3.plot(xe, gwe, "ko", ms=5, label="W-IPR data"); a4.plot(xe, gie, "ko", ms=5, label="W-IPR data")
a1.set(xlabel=r"$x_{\mathrm{water}},\ y_{\mathrm{water}}$", ylabel="P (kPa)", title="(a) water + IPA, 25 °C")
a2.set(xlabel=r"$x_{\mathrm{IPA}},\ y_{\mathrm{IPA}}$", ylabel="P (kPa)", title="(b) IPA + IPE, 40 °C")
a3.set(xlabel=r"$x_{\mathrm{water}}$", ylabel=r"$\gamma_{\mathrm{water}}$", title=r"(c) $\gamma$ of water in water + IPA, 25 °C")
a4.set(xlabel=r"$x_{\mathrm{water}}$", ylabel=r"$\gamma_{\mathrm{IPA}}$", title=r"(d) $\gamma$ of IPA in water + IPA, 25 °C")
for a in (a1, a2): a.legend(fontsize=7, loc="lower left")
for a in (a3, a4): a.legend(fontsize=8)
for a in ax.ravel(): a.grid(alpha=0.3); a.set_xlim(0, 1)
fig.tight_layout()
save(fig, "fig2_vle_gamma")
print(f"\n  gamma_water at x_w=0.09 (data) = {gwe[0]:.2f}")

# =====================================================================
# 3. WATER-IPE VAPOR-LIQUID-LIQUID EQUILIBRIUM
# =====================================================================
vlle = {}
for line in open(DATA / "water_IPE_VLLE.txt"):
    if line.strip() and not line.startswith("#"):
        p = line.split()
        vlle[p[0]] = dict(zip(["P_ipe", "P_w", "P3", "xL1", "xL2", "y3"], map(float, p[1:])))
vlle["NRTL-PR"]["extra"] = [(0.02, 0.220262)]   # extra NRTL bubble point (see data file)
vlle["CPA"]["extra"] = []
sol = [l.split() for l in open(DATA / "water_IPE_solubility_exp.txt") if l.strip() and not l.startswith("#")]
xo = np.array([float(s[1]) for s in sol]); xa = np.array([float(s[2]) for s in sol])
print("\nWATER-IPE LLE, 25 C")
print(f"  experiment mean: x_water(IPE phase)={xo.mean():.4f}  x_IPE(water phase)={1 - xa.mean():.4f}")
for name, m in vlle.items():
    print(f"  {name:8s} x_water(IPE phase)={m['xL1']:.4f} (AAD {abs(m['xL1'] - xo).mean():.4f})  "
          f"x_IPE(water phase)={1 - m['xL2']:.4f} (AAD {abs((1 - m['xL2']) - (1 - xa)).mean():.4f})  P3={m['P3']*100:.2f} kPa")

marks = ["s", "^", "v", "D"]
fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.9), gridspec_kw={"width_ratios": [1.35, 1, 1]})
P3m = np.mean([m["P3"] for m in vlle.values()]) * 100
for ax, xr, title in zip(axes, [(0, 1), (0, 0.045), (0.994, 1.0)], ["(a) full diagram", "(b) IPE-rich liquid", "(c) water-rich liquid"]):
    for (name, m), c, ls in zip(vlle.items(), [C_N, C_C], ["-", "--"]):
        bx = [0.0] + [p[0] for p in m["extra"]] + [m["xL1"], m["xL2"], 1.0]
        bp = [m["P_ipe"]] + [p[1] for p in m["extra"]] + [m["P3"], m["P3"], m["P_w"]]
        ax.plot(bx, np.array(bp) * 100, ls, color=c, lw=1.6, label=f"{name} bubble line")
        ax.plot([m["xL1"], m["xL2"]], [m["P3"] * 100] * 2, "o", color=c, ms=6, mfc="white", mew=1.6)
        if xr == (0, 1):
            ax.plot(m["y3"], m["P3"] * 100, "*", color=c, ms=10, label=f"{name} three-phase vapor")
    for s, mk in zip(sol, marks):
        ax.plot([float(s[1]), float(s[2])], [P3m, P3m], mk, color="k", ms=5.5, ls="none", label=s[0].replace("_", " "))
    ax.set(xlim=xr, xlabel=r"$x_{\mathrm{water}}$", title=title); ax.grid(alpha=0.3)
axes[0].set_ylabel("P (kPa)"); axes[1].set_ylim(19, 23.5); axes[2].set_ylim(0, 24)
axes[0].legend(fontsize=6.8, loc="center left")
fig.tight_layout()
save(fig, "fig3_water_ipe")
print(f"\nFigures written to {OUT}")
