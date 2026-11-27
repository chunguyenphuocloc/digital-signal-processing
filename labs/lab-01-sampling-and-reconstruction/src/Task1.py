# Task 1 code and analysis drafted with AI assistance (Claude)

# ===== Task 0: Starter code =====
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})

FS_ANALOG = 10_000          # dense "analog" grid (Hz)
T = 2.0                     # observation window (s)
t = np.arange(0, T, 1 / FS_ANALOG)

def x_a(t):
    # Analog test signal used in Tasks 1, 3 and 4
    return 2 * np.cos(2 * np.pi * 2 * t) + np.cos(2 * np.pi * 5 * t)

def sample(func, fs, T):
    # Sample func(t) at rate fs over [0, T); return (n, t_n, x[n])
    n = np.arange(int(round(T * fs)))
    t_n = n / fs
    return n, t_n, func(t_n)

print("NumPy", np.__version__)

# ===== Task 1 =====
# a) Highest frequency and Nyquist rate
f_components = [2, 5]          # Hz
f_max = max(f_components)
f_N = 2 * f_max
print(f"f_max = {f_max} Hz")
print(f"f_N   = {f_N} Hz")

# b) Sampling at fs = 40 Hz
fs = 40
n, t_n, x_n = sample(x_a, fs, T)
Ts = 1 / fs
N = len(n)
print(f"Ts = {Ts} s")
print(f"N  = {N} samples")

# c) 3x1 figure
fig, ax = plt.subplots(3, 1, figsize=(8, 7))

ax[0].plot(t, x_a(t), color="tab:blue")
ax[0].set_title("(i) Analog signal $x_a(t)$")
ax[0].set_xlabel("t (s)")
ax[0].set_ylabel("Amplitude")

ax[1].stem(n, x_n)
ax[1].set_title(r"(ii) Discrete-time signal $x[n]$, $f_s$ = 40 Hz")
ax[1].set_xlabel("n (sample index)")
ax[1].set_ylabel("Amplitude")

ax[2].plot(t, x_a(t), color="tab:blue", label=r"$x_a(t)$")
ax[2].plot(t_n, x_n, "ro", markersize=4, label=r"Samples $x[n]$ at $t = nT_s$")
ax[2].set_title(r"(iii) Samples superimposed on $x_a(t)$")
ax[2].set_xlabel("t (s)")
ax[2].set_ylabel("Amplitude")
ax[2].legend(loc="upper right")

plt.tight_layout()
plt.show()