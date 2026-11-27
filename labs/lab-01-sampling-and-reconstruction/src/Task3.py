import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})
T = 2.0

def x_a(t):
    return 2 * np.cos(2 * np.pi * 2 * t) + np.cos(2 * np.pi * 5 * t)

def sample(func, fs, T):
    n = np.arange(int(round(T * fs)))
    t_n = n / fs
    return n, t_n, func(t_n)

def alias_freq(f0, fs):
    k = np.round(f0 / fs)
    return abs(f0 - k * fs)

# ===== Task 3 – Spectrum of the Sampled Signal =====
# a) Eq. (5): Ak = 2|X[k]|/N, fk = k*fs/N, k = 0..N/2
def amp_spectrum(xn, fs):
    N = len(xn)
    X = np.fft.rfft(xn)
    Ak = 2 * np.abs(X) / N
    Ak[0] = np.abs(X[0]) / N            # DC bin: not doubled
    if N % 2 == 0:
        Ak[-1] = np.abs(X[-1]) / N      # fs/2 bin: not doubled
    fk = np.arange(len(X)) * fs / N
    return fk, Ak

# b) 2x1 figure
fs_list = [40, 8]
fig, ax = plt.subplots(2, 1, figsize=(8, 7))
results = {}
for a, fs in zip(ax, fs_list):
    n, t_n, xn = sample(x_a, fs, T)
    fk, Ak = amp_spectrum(xn, fs)
    results[fs] = (fk, Ak)
    a.stem(fk, Ak)
    a.axvline(fs / 2, color="r", linestyle="--", label=rf"$f_s/2$ = {fs/2:g} Hz")
    a.set_title(rf"Amplitude spectrum of $x[n]$, $f_s$ = {fs} Hz (N = {len(xn)})")
    a.set_xlabel("Frequency (Hz)")
    a.set_ylabel("Amplitude $A_k$")
    a.legend(loc="upper right")
plt.tight_layout()
plt.show()

# c) Peaks with Ak > 0.1
for fs in fs_list:
    fk, Ak = results[fs]
    print(f"--- fs = {fs} Hz ---")
    for f, A in zip(fk, Ak):
        if A > 0.1:
            print(f"  f = {f:5.2f} Hz,  A = {A:.4f}")

print("alias_freq(5, 8) =", alias_freq(5, 8), "Hz")
print("alias_freq(2, 8) =", alias_freq(2, 8), "Hz")