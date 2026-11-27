import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})

def quantize(x, R, B):
    Q = R / 2**B
    m = np.clip(np.round(np.asarray(x) / Q), -2**(B - 1), 2**(B - 1) - 1)
    return m * Q

fs = 8000
N = 2**14
R = 2.0
A = 0.9
n = np.arange(N)
x = A * np.sin(2 * np.pi * 443.27 * n / fs)

# a) B = 8 error statistics
B = 8
Q = R / 2**B
xq = quantize(x, R, B)
e = xq - x
print(f"B = {B}, Q = {Q:.6f} V")
print(f"mean(e/Q)            = {np.mean(e / Q):.5f}")
print(f"var(e)/(Q^2/12)      = {np.var(e) / (Q**2 / 12):.5f}")
print(f"max|e|/Q             = {np.max(np.abs(e)) / Q:.5f}")

# b) SQNR vs B
Bs = np.arange(4, 17)
sqnr_m = []
for b in Bs:
    eb = quantize(x, R, b) - x
    sqnr_m.append(10 * np.log10(np.mean(x**2) / np.mean(eb**2)))
sqnr_m = np.array(sqnr_m)
sqnr_t = 6.02 * Bs + 1.76 + 20 * np.log10(2 * A / R)   # Eq. (5)

print("\nTable 3")
print(" B | measured (dB) | Eq.(5) (dB)")
for b, m, t in zip(Bs, sqnr_m, sqnr_t):
    print(f"{b:2d} | {m:13.2f} | {t:10.2f}")

slope, intercept = np.polyfit(Bs, sqnr_m, 1)
print(f"\nFitted slope = {slope:.3f} dB/bit, intercept = {intercept:.2f} dB")

fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
ax[0].hist(e / Q, bins=40, range=(-0.5, 0.5), density=True, alpha=0.7, label="Histogram of e/Q")
ax[0].plot([-0.5, 0.5], [1, 1], "r-", lw=2, label="Uniform pdf")
ax[0].set(title="Quantization error histogram (B = 8)", xlabel="e/Q (dimensionless)", ylabel="Probability density")
ax[0].legend()
ax[1].plot(Bs, sqnr_m, "o-", label="Measured")
ax[1].plot(Bs, sqnr_t, "s--", label="Eq. (5)")
ax[1].set(title="SQNR versus number of bits", xlabel="B (bits)", ylabel="SQNR (dB)")
ax[1].legend()
plt.tight_layout()
plt.savefig("Task2.png")
plt.show()
