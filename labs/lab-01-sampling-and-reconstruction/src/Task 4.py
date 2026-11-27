import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})
FS_ANALOG = 10_000
T = 2.0
t = np.arange(0, T, 1 / FS_ANALOG)

def x_a(t):
    return 2 * np.cos(2 * np.pi * 2 * t) + np.cos(2 * np.pi * 5 * t)

def sample(func, fs, T):
    n = np.arange(int(round(T * fs)))
    t_n = n / fs
    return n, t_n, func(t_n)

# ===== Task 4 – Reconstruction: Sinc versus Zero-Order Hold =====
# a) Eq. (6) and Eq. (7)
def sinc_reconstruct(xn, fs, t):
    n = np.arange(len(xn))
    return np.sinc(fs * t[:, None] - n[None, :]) @ xn

def zoh_reconstruct(xn, fs, t):
    idx = np.floor(t * fs).astype(int)
    idx = np.clip(idx, 0, len(xn) - 1)
    return xn[idx]

def rmse(xr, xa):                                   # Eq. (8)
    return np.sqrt(np.mean((xr - xa) ** 2))

# b) Reconstructions on the dense grid
xa_t = x_a(t)
_, _, x40 = sample(x_a, 40, T)
_, _, x80 = sample(x_a, 80, T)
_, _, x8  = sample(x_a, 8, T)

xr_A = sinc_reconstruct(x40, 40, t)    # A: sinc, 40 Hz
xr_B = zoh_reconstruct(x40, 40, t)     # B: ZOH, 40 Hz
xr_C = zoh_reconstruct(x80, 80, t)     # C: ZOH, 80 Hz
xr_D = sinc_reconstruct(x8, 8, t)      # D: sinc, 8 Hz

# c) RMSE on 0.5 <= t <= 1.5 s
mask = (t >= 0.5) & (t <= 1.5)
cases = [("A", "Sinc (ideal)", 40, xr_A), ("B", "Zero-order hold", 40, xr_B),
         ("C", "Zero-order hold", 80, xr_C), ("D", "Sinc (ideal)", 8, xr_D)]
print("Case | Method           | fs (Hz) | RMSE")
for c, m, fs, xr in cases:
    print(f"  {c}  | {m:16s} | {fs:7d} | {rmse(xr[mask], xa_t[mask]):.4f}")

print("RMSE over the full 0..2 s (to show the edge effect):")
for c, m, fs, xr in cases:
    print(f"  {c}: {rmse(xr, xa_t):.4f}")

# d) 2x1 figure on 0.5 <= t <= 1.5 s
sig3 = 2 * np.cos(2 * np.pi * 2 * t) + np.cos(2 * np.pi * 3 * t)
fig, ax = plt.subplots(2, 1, figsize=(8, 7))

ax[0].plot(t[mask], xa_t[mask], label=r"$x_a(t)$")
ax[0].plot(t[mask], xr_A[mask], "--", label=r"Sinc, $f_s$ = 40 Hz")
ax[0].plot(t[mask], xr_B[mask], label=r"ZOH, $f_s$ = 40 Hz")
ax[0].set_title(r"Reconstruction at $f_s$ = 40 Hz: sinc vs. zero-order hold")
ax[0].set_xlabel("t (s)")
ax[0].set_ylabel("Amplitude")
ax[0].legend(loc="upper right", fontsize=8)

ax[1].plot(t[mask], xa_t[mask], label=r"$x_a(t)$ (2 Hz + 5 Hz)")
ax[1].plot(t[mask], xr_D[mask], "--", label=r"Sinc, $f_s$ = 8 Hz")
ax[1].plot(t[mask], sig3[mask], ":", label=r"$2\cos(2\pi\cdot 2t)+\cos(2\pi\cdot 3t)$")
ax[1].set_title(r"Reconstruction at $f_s$ = 8 Hz (aliased)")
ax[1].set_xlabel("t (s)")
ax[1].set_ylabel("Amplitude")
ax[1].legend(loc="upper right", fontsize=8)

plt.tight_layout()
plt.show()