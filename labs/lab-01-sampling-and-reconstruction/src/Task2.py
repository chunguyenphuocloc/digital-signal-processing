import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})
FS_ANALOG = 10_000

def sample(func, fs, T):
    n = np.arange(int(round(T * fs)))
    t_n = n / fs
    return n, t_n, func(t_n)

# ===== Task 2 =====
# a) Eq. (3): fa = |f0 - k*fs|, k = round(f0/fs)
def alias_freq(f0, fs):
    k = np.round(f0 / fs)
    return abs(f0 - k * fs)

fs2 = 10
tones = [3, 7, 13, 18, 22]
print("f0 (Hz) | fa (Hz) | Aliased?")
for f0 in tones:
    fa = alias_freq(f0, fs2)
    print(f"{f0:7d} | {fa:7.1f} | {'Yes' if f0 > fs2/2 else 'No'}")

# b)
T2 = 1.0
f0 = 7
fa = alias_freq(f0, fs2)
t_d = np.arange(0, T2, 1 / FS_ANALOG)
n2, t_n2, x_n2 = sample(lambda tt: np.cos(2 * np.pi * f0 * tt), fs2, T2)

plt.figure(figsize=(8, 4.6))
plt.plot(t_d, np.cos(2 * np.pi * f0 * t_d), label=r"$x(t)=\cos(2\pi\cdot 7t)$ (7 Hz)")
plt.plot(t_d, np.cos(2 * np.pi * fa * t_d), "--", label=rf"$\cos(2\pi f_a t)$, $f_a$ = {fa:.0f} Hz")
plt.plot(t_n2, x_n2, "ro", label=r"Samples, $f_s$ = 10 Hz")
plt.title("Aliasing: 7 Hz tone sampled at 10 Hz appears as 3 Hz")
plt.xlabel("t (s)")
plt.ylabel("Amplitude")
plt.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=3, fontsize=8)
plt.tight_layout()
plt.show()

# c)
Ts2 = 1 / fs2
diff = np.max(np.abs(x_n2 - np.cos(2 * np.pi * fa * n2 * Ts2)))
print(f"max|x[n] - cos(2*pi*fa*n*Ts)| = {diff:.3e}")