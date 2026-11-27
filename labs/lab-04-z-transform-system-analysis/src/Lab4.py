# EE093IU - Digital Signal Processing Laboratory
# Lab 4: Z-Transform Analysis of Discrete-Time Systems
# Student Name: Chu Nguyen Phuoc Loc  
# Date: 12/11/2026
#
# Acknowledgment of AI assistance:
# AI assistants were used during this lab to help draft and check
# the Python code, the hand calculations, and the result analysis;
# the student ran all code, reviewed and verified the results,
# and takes full responsibility for the submitted work.

# EE093IU - Lab 4: Z-Transform Analysis of Discrete-Time Systems
# Student: Chu Nguyen Phuoc Loc 
# AI assistance acknowledgment: AI assistants were used to help check the code and
# the wording; all code, runs and conclusions were verified by the student.

import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import signal

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})

def impulse_response(b, a, N):
    # First N samples of the impulse response of H(z) = B(z)/A(z) (causal system)
    d = np.zeros(N); d[0] = 1.0
    return signal.lfilter(b, a, d)

import scipy
print("NumPy", np.__version__, "| SciPy", scipy.__version__, "| SymPy", sp.__version__)


# Task 1 - Z-Transform and Region of Convergence
# (a) X1(z) with SymPy, and a SymPy check of the hand derivation of X2(z)
z = sp.symbols('z')
n = sp.symbols('n', integer=True, nonnegative=True)
X1_sum = sp.Sum((sp.Rational(4, 5) / z)**n, (n, 0, sp.oo)).doit()
print("SymPy result for X1(z):", X1_sum)
X1_expr, X1_cond = X1_sum.args[0]
print("  X1(z) =", sp.simplify(sp.together(X1_expr)), "  valid for", X1_cond, " i.e. |z| > 4/5 = 0.8")

m = sp.symbols('m', integer=True, positive=True)        # m = -n, n = -1, -2, ... -> m = 1, 2, ...
G_sum = sp.Sum((z / sp.Rational(4, 5))**m, (m, 1, sp.oo)).doit()   # X2(z) = -G(z)
G_expr, X2_cond = G_sum.args[0]
X2_expr = -G_expr
print("  X2(z) =", sp.simplify(sp.together(X2_expr)), "  valid for", X2_cond, " i.e. |z| < 0.8")
print("  Same expression as z/(z - 4/5)?",
      sp.simplify(X1_expr - z / (z - sp.Rational(4, 5))) == 0 and sp.simplify(X2_expr - z / (z - sp.Rational(4, 5))) == 0)

# (b) partial sums of Eq. (1)
def S_causal(zv, N):
    # x1[n] = 0.8^n u[n], n = 0 ... N-1
    k = np.arange(0, N)
    return np.sum(0.8**k * zv**(-k.astype(float)))

def S_anticausal(zv, N):
    # x2[n] = -0.8^n u[-n-1], n = -N ... -1
    k = np.arange(-N, 0)
    return np.sum(-(0.8**k.astype(float)) * zv**(-k.astype(float)))

z_values = [1.0, 0.9, 0.7]
N_values = [10, 50, 200]
print("\nTable 2 - Partial sums S_N(z)")
print(f"{'Sequence':16s}{'z':>5s}{'S10':>14s}{'S50':>14s}{'S200':>14s}{'z/(z-0.8)':>12s}  Converges?")
for name, S, roc in [("x1 (causal)", S_causal, lambda zv: abs(zv) > 0.8),
                     ("x2 (anticausal)", S_anticausal, lambda zv: abs(zv) < 0.8)]:
    for zv in z_values:
        vals = [S(zv, N) for N in N_values]
        Xv = zv / (zv - 0.8)
        print(f"{name:16s}{zv:5.1f}" + "".join(f"{v:14.6g}" for v in vals) + f"{Xv:12.4g}  {'Yes' if roc(zv) else 'No'}")

# (c) |S_N(z)| versus N
Ns = np.arange(1, 201)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for a_, name, S in [(ax[0], "x1[n] = 0.8^n u[n] (causal, ROC |z| > 0.8)", S_causal),
                    (ax[1], "x2[n] = -0.8^n u[-n-1] (anticausal, ROC |z| < 0.8)", S_anticausal)]:
    for zv, col in [(1.0, "C0"), (0.7, "C1")]:
        a_.semilogy(Ns, [abs(S(zv, N)) for N in Ns], color=col, label=f"|S_N(z)|, z = {zv}")
        a_.axhline(abs(zv / (zv - 0.8)), color=col, ls=":", lw=1.8, label=f"|z/(z - 0.8)| = {abs(zv/(zv-0.8)):.0f} (z = {zv})")
    a_.set_title(name, fontsize=10)
    a_.set_xlabel("Number of terms N")
    a_.set_ylabel("|S_N(z)| (log scale)")
    a_.legend(fontsize=8)
plt.tight_layout()
plt.savefig("Task1.png", bbox_inches="tight")
plt.show()


# Task 2 - Inverse Z-Transform by Partial Fractions
b2 = [1, 2]                 # 1 + 2 z^-1
a2 = [1, -0.9, 0.2]         # 1 - 0.9 z^-1 + 0.2 z^-2
poles2 = np.sort(np.roots(a2))[::-1]
print("Poles (np.roots):", poles2)

# (a) residues with the cover-up rule, Eq. (6): r_i = (1 - p_i z^-1) X(z) at z = p_i
p1, p2 = poles2
r1_hand = (1 + 2 / p1) / (1 - p2 / p1)
r2_hand = (1 + 2 / p2) / (1 - p1 / p2)
print(f"Hand residues: r1 = {r1_hand:.4f} (p1 = {p1}), r2 = {r2_hand:.4f} (p2 = {p2})")

# (b) residuez check
r, p, k = signal.residuez(b2, a2)
order = np.argsort(-p.real)
r, p = r[order].real, p[order].real
print("signal.residuez: r =", np.round(r, 10), "| p =", np.round(p, 10), "| k =", k)
print(f"Closed form: x[n] = ({r[0]:.0f})({p[0]})^n u[n] + ({r[1]:.0f})({p[1]})^n u[n]")

# (c) closed form versus long division
N2 = 20
nn = np.arange(N2)
x_closed = r[0] * p[0]**nn + r[1] * p[1]**nn
x_long = impulse_response(b2, a2, N2)
print("x[0], x[1], x[2] (closed form) =", np.round(x_closed[:3], 6))
print("x[0], x[1], x[2] (long division) =", np.round(x_long[:3], 6))
print(f"max |closed form - long division| = {np.max(np.abs(x_closed - x_long)):.3e}")

plt.figure(figsize=(8, 4))
plt.stem(nn, x_long, linefmt="C0-", markerfmt="C0o", basefmt="k-", label="Long division: impulse_response(b, a, 20)")
plt.plot(nn, x_closed, "C1x", ms=9, mew=2, label="Closed form 25(0.5)^n - 24(0.4)^n")
plt.title("Inverse z-transform of X(z) = (1 + 2z^-1)/(1 - 0.9z^-1 + 0.2z^-2), |z| > 0.5")
plt.xlabel("n (samples)")
plt.ylabel("x[n]")
plt.xticks(nn[::2])
plt.legend()
plt.tight_layout()
plt.savefig("Task2.png", bbox_inches="tight")
plt.show()


# Task 3 - Poles, Zeros and Stability
def zplane(b, a, ax):
    # Pad b and a to the same length so that zeros/poles at z = 0 are not lost
    L = max(len(b), len(a))
    bp = np.concatenate([b, np.zeros(L - len(b))])
    ap = np.concatenate([a, np.zeros(L - len(a))])
    zeros, poles = np.roots(bp), np.roots(ap)
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(th), np.sin(th), "k--", lw=1, label="Unit circle")
    ax.plot(zeros.real, zeros.imag, "o", mfc="none", mec="C0", ms=9, mew=2, label="Zeros")
    ax.plot(poles.real, poles.imag, "x", color="C3", ms=10, mew=2, label="Poles")
    ax.axhline(0, color="gray", lw=0.6); ax.axvline(0, color="gray", lw=0.6)
    ax.set_aspect("equal")
    lim = max(1.3, 1.15 * np.max(np.abs(np.concatenate([poles, zeros]))))
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_xlabel("Re{z}"); ax.set_ylabel("Im{z}")
    return poles

b3 = [1, 0.5]
systems = {
    "A": [1, -2 * 0.9 * np.cos(np.pi / 6), 0.81],
    "B": [1, -2 * np.cos(np.pi / 4), 1],
    "C": [1, -1.1],
}

fig, ax = plt.subplots(2, 3, figsize=(13, 8))
print("Table 4 - Pole locations and stability")
for j, (name, a3) in enumerate(systems.items()):
    poles = zplane(b3, a3, ax[0, j])
    L = max(len(b3), len(a3))
    zeros = np.roots(np.concatenate([b3, np.zeros(L - len(b3))]))
    pmax = np.max(np.abs(poles))
    if pmax < 1 - 1e-9:
        verdict = "Yes (all poles inside |z| = 1)"
    elif abs(pmax - 1) <= 1e-9:
        verdict = "No - marginal (poles on |z| = 1)"
    else:
        verdict = "No - unstable (pole outside |z| = 1)"
    h = impulse_response(b3, a3, 200)
    pole_txt = ", ".join(f"{abs(pk):.4f}∠{np.degrees(np.angle(pk)):+.1f}°" for pk in poles)
    print(f"System {name}: zeros = {np.round(zeros, 4)} | poles = {pole_txt} | max|p| = {pmax:.4f} | "
          f"stable? {verdict} | sum|h[n]|, n<200 = {np.sum(np.abs(h)):.6g}")
    ax[0, j].set_title(f"System {name}: pole-zero diagram (max|p| = {pmax:.2f})", fontsize=10)
    ax[0, j].legend(fontsize=7, loc="lower left")
    ax[1, j].stem(np.arange(40), h[:40], basefmt="k-")
    ax[1, j].set_title(f"System {name}: impulse response h[n], n < 40", fontsize=10)
    ax[1, j].set_xlabel("n (samples)")
    ax[1, j].set_ylabel("h[n]")
plt.tight_layout()
plt.savefig("Task3_polezero.png", bbox_inches="tight")
plt.show()

# (d) system B driven by the bounded input x[n] = cos(pi n / 4)
nd = np.arange(400)
xd = np.cos(np.pi * nd / 4)
yd = signal.lfilter(b3, systems["B"], xd)
for Nm in (50, 200, 400):
    print(f"max|y[n]| over the first {Nm:3d} samples = {np.max(np.abs(yd[:Nm])):.3f}")
slope = np.polyfit(nd[200:], np.maximum.accumulate(np.abs(yd))[200:], 1)[0]
print(f"Envelope growth rate ~ {slope:.4f} per sample (linear growth, |x[n]| <= 1)")

plt.figure(figsize=(9, 4))
plt.plot(nd, yd, lw=1, label="Output y[n] of system B")
plt.plot(nd, xd, lw=0.8, alpha=0.7, label="Bounded input x[n] = cos(pi n/4)")
plt.plot(nd, np.maximum.accumulate(np.abs(yd)), "k--", lw=1.2, label="Running max |y[n]|")
plt.title("System B (poles on the unit circle at ±45°) driven at its resonant frequency")
plt.xlabel("n (samples)")
plt.ylabel("Amplitude")
plt.legend(fontsize=8)
plt.tight_layout()
plt.savefig("Task3d_resonance.png", bbox_inches="tight")
plt.show()


# Task 4 - Difference Equations with Initial Conditions
# y[n] - 0.9 y[n-1] + 0.2 y[n-2] = x[n],  x[n] = u[n],  y[-1] = 1, y[-2] = 0
a4 = np.array([1, -0.9, 0.2])
y_m1, y_m2 = 1.0, 0.0

# (a) from the hand derivation: A(z) Y(z) = X(z) + [-(a1 y[-1] + a2 y[-2]) - a2 y[-1] z^-1]
num_zi = np.array([-(a4[1] * y_m1 + a4[2] * y_m2), -a4[2] * y_m1])   # 0.9 - 0.2 z^-1
den_zs = np.convolve(a4, [1, -1])                                   # (1 - z^-1) A(z)
num_tot = np.convolve(num_zi, [1, -1]); num_tot[0] += 1.0          # 1 + (0.9 - 0.2z^-1)(1 - z^-1)
print("ZIR:   numerator =", num_zi, "| denominator =", a4)
print("ZSR:   numerator = [1.] | denominator =", np.round(den_zs, 10))
print("Total: numerator =", np.round(num_tot, 10), "| denominator =", np.round(den_zs, 10))

# (b) closed forms with residuez
def closed_form(b, a, label):
    r, p, k = signal.residuez(b, a)
    order = np.argsort(-p.real)
    r, p = r[order].real, p[order].real
    terms = " + ".join(f"({ri:.6g})({pi:.6g})^n" for ri, pi in zip(r, p))
    print(f"{label}: r = {np.round(r, 6)}, p = {np.round(p, 6)}, k = {k}  ->  {terms}")
    return r, p

r_zi, p_zi = closed_form(num_zi, a4, "ZIR  ")
r_zs, p_zs = closed_form([1.0], den_zs, "ZSR  ")
r_t, p_t = closed_form(num_tot, den_zs, "Total")

N4 = 30
n4 = np.arange(N4)
ev = lambda r, p: np.sum([ri * pi**n4 for ri, pi in zip(r, p)], axis=0)
y_zir, y_zsr, y_closed = ev(r_zi, p_zi), ev(r_zs, p_zs), ev(r_t, p_t)

# (c) verification: (i) direct recursion, (ii) lfilter + lfiltic
x4 = np.ones(N4)
y_rec = np.zeros(N4)
y1, y2 = y_m1, y_m2
for i in range(N4):
    y_rec[i] = x4[i] + 0.9 * y1 - 0.2 * y2
    y2, y1 = y1, y_rec[i]
zi = signal.lfiltic([1.0], a4, y=[y_m1, y_m2])
y_lf, _ = signal.lfilter([1.0], a4, x4, zi=zi)
print("y[0..4] closed form :", np.round(y_closed[:5], 6))
print("y[0..4] recursion   :", np.round(y_rec[:5], 6))
print(f"max |closed form - recursion|      = {np.max(np.abs(y_closed - y_rec)):.3e}")
print(f"max |closed form - lfilter/lfiltic| = {np.max(np.abs(y_closed - y_lf)):.3e}")
print(f"max |ZIR + ZSR - total|             = {np.max(np.abs(y_zir + y_zsr - y_closed)):.3e}")

# (d) final value theorem, Eq. (11)
zs = sp.symbols('z')
Yz = (sp.Rational(19, 10) - sp.Rational(11, 10) / zs + sp.Rational(1, 5) / zs**2) / \
     ((1 - 1 / zs) * (1 - sp.Rational(9, 10) / zs + sp.Rational(1, 5) / zs**2))
fv = sp.limit((1 - 1 / zs) * Yz, zs, 1)
print(f"Final value (Eq. 11) = {fv} = {float(fv):.10f} | y[29] = {y_closed[29]:.10f} | difference = {float(fv) - y_closed[29]:.3e}")

plt.figure(figsize=(9, 4.5))
plt.plot(n4, y_closed, "o-", label="Total response y[n] (closed form)")
plt.plot(n4, y_rec, "k+", ms=10, label="Direct recursion")
plt.plot(n4, y_zir, "s--", ms=4, label="Zero-input response (ZIR)")
plt.plot(n4, y_zsr, "^--", ms=4, label="Zero-state response (ZSR)")
plt.axhline(float(fv), color="gray", ls=":", label="Final value 10/3")
plt.title("y[n] - 0.9y[n-1] + 0.2y[n-2] = u[n],  y[-1] = 1, y[-2] = 0")
plt.xlabel("n (samples)")
plt.ylabel("Amplitude")
plt.legend(fontsize=8)
plt.tight_layout()
plt.savefig("Task4.png", bbox_inches="tight")
plt.show()


# Review Questions - numerical checks
# Q1: x[n] = 0.5^n u[n] - 2^n u[-n-1]  ->  sum |x[n]| over all n
print("Q1: sum|x[n]| =", sum(0.5**k for k in range(200)) + sum(2.0**k for k in range(-200, 0)))
# Q5: number of samples for r^n to fall to 1 %
for rr in (0.9, 0.99):
    print(f"Q5: r = {rr}: n = ln(0.01)/ln(r) = {np.log(0.01) / np.log(rr):.1f} -> {int(np.ceil(np.log(0.01) / np.log(rr)))} samples")
