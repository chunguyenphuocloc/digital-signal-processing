import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})

R, B = 8.0, 3

def quantize(x, R, B):
    Q = R / 2**B
    m = np.clip(np.round(np.asarray(x) / Q), -2**(B - 1), 2**(B - 1) - 1)
    return m * Q

def encode(xq, R, B):
    Q = R / 2**B
    m = np.round(np.asarray(xq) / Q).astype(int)
    code = m & (2**B - 1)                      # two's complement
    return [format(int(c), f"0{B}b") for c in np.atleast_1d(code)]

# a) levels and codes
Q = R / 2**B
levels = np.arange(-2**(B - 1), 2**(B - 1)) * Q
print(f"Q = {Q} V")
print("Level (V) | Code")
for l, c in zip(levels, encode(levels, R, B)):
    print(f"{l:8.2f}  | {c}")

# b) ramp
x = np.arange(-5, 5 + 1e-9, 0.01)
xq = quantize(x, R, B)
e = xq - x

# c) sinusoid
fs = 20
n = np.arange(fs)
t = n / fs
xs = 3 * np.sin(2 * np.pi * t)
xsq = quantize(xs, R, B)
es = xsq - xs
codes = encode(xsq, R, B)

print("\nTable 2")
print(" n | x[n] (V) | xQ[n] (V) | Code | e[n] (V)")
for i in [0, 1, 2, 3, 4, 5, 13, 15]:
    print(f"{i:2d} | {xs[i]:8.4f} | {xsq[i]:6.1f} | {codes[i]} | {es[i]:7.4f}")

fig, ax = plt.subplots(3, 1, figsize=(8, 11))
ax[0].plot(x, xq, label="$x_Q$ (quantized)")
ax[0].plot(x, x, "--", label="Ideal $x_Q = x$")
ax[0].axvspan(-5, -4.5, color="r", alpha=0.15, label="Overload")
ax[0].axvspan(3.5, 5, color="r", alpha=0.15)
ax[0].axvspan(-4.5, 3.5, color="g", alpha=0.08, label="Granular")
ax[0].set(title="Transfer characteristic (R = 8 V, B = 3)", xlabel="x (V)", ylabel="$x_Q$ (V)")
ax[0].legend()
ax[1].plot(x, e)
ax[1].axvspan(-5, -4.5, color="r", alpha=0.15)
ax[1].axvspan(3.5, 5, color="r", alpha=0.15)
ax[1].axvspan(-4.5, 3.5, color="g", alpha=0.08)
ax[1].axhline(Q/2, ls=":", c="k"); ax[1].axhline(-Q/2, ls=":", c="k")
ax[1].set(title="Quantization error vs input", xlabel="x (V)", ylabel="e = $x_Q$ - x (V)")
tc = np.linspace(0, 1, 1000)
ax[2].plot(tc, 3*np.sin(2*np.pi*tc), label="x(t)")
ax[2].stem(t, xsq, linefmt="C1-", markerfmt="C1o", basefmt=" ", label="$x_Q[n]$")
ax[2].stem(t, es, linefmt="C2-", markerfmt="C2s", basefmt=" ", label="e[n]")
ax[2].set(title="Quantized sinusoid, $f_s$ = 20 Hz", xlabel="t (s)", ylabel="Amplitude (V)")
ax[2].legend()
plt.tight_layout()
plt.savefig("Task1.png")
plt.show()
