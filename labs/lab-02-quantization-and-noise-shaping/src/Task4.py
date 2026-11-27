import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})

def psd(x, fs, nseg=1024):
    # One-sided PSD (V^2/Hz): average of Hann-windowed periodograms of length nseg
    w = np.hanning(nseg)
    segs = x[: len(x) // nseg * nseg].reshape(-1, nseg)
    P = np.mean(np.abs(np.fft.rfft(segs * w, axis=1)) ** 2, axis=0) / (fs * np.sum(w ** 2))
    P[1:-1] *= 2
    return np.arange(len(P)) * fs / nseg, P

def quantize(x, R, B):
    Q = R / 2**B
    m = np.clip(np.round(np.asarray(x) / Q), -2**(B - 1), 2**(B - 1) - 1)
    return m * Q

def inband_power(e, fs, fB):
    N = len(e)
    E = np.fft.fft(e)
    f = np.fft.fftfreq(N, d=1 / fs)
    return np.sum(np.abs(E[np.abs(f) <= fB]) ** 2) / N**2

def noise_shape(x, R, B):
    # Eq. (8): v[n] = x[n] - e[n-1];  y[n] = Q(v[n]);  e[n] = y[n] - v[n]
    y = np.zeros(len(x))
    e_prev = 0.0
    for n in range(len(x)):
        v = x[n] - e_prev
        y[n] = quantize(v, R, B)
        e_prev = y[n] - v
    return y

fB, B, R, A = 500, 8, 2.0, 0.9
N = 2**14
Q = R / 2**B
sigma2 = Q**2 / 12
Px = A**2 / 2
n = np.arange(N)

OSRs = 2 ** np.arange(0, 7)
plain, shaped, theo = [], [], []
store = {}
for osr in OSRs:
    fs = 2 * fB * osr
    x = A * np.sin(2 * np.pi * 101.3 * n / fs)
    ep = quantize(x, R, B) - x
    es = noise_shape(x, R, B) - x
    plain.append(10 * np.log10(Px / inband_power(ep, fs, fB)))
    shaped.append(10 * np.log10(Px / inband_power(es, fs, fB)))
    theo.append(10 * np.log10(Px / (sigma2 * np.pi**2 / (3 * osr**3))))   # Eq. (10)
    store[osr] = (fs, ep, es)
plain, shaped, theo = map(np.array, (plain, shaped, theo))

print("Table 5")
print(" OSR | Plain (dB) | Shaped meas (dB) | Shaped Eq.(10) (dB) | Improvement (dB)")
for o, p, s, t in zip(OSRs, plain, shaped, theo):
    print(f"{o:4d} | {p:10.2f} | {s:16.2f} | {t:19.2f} | {s-p:10.2f}")
print(f"\nFitted shaped gain = {np.polyfit(np.log2(OSRs), shaped, 1)[0]:.3f} dB per doubling")

fs, ep, es = store[16]
print("\nOSR = 16 total error power (units of sigma_e^2):")
print(f"  plain  : {np.mean(ep**2) / sigma2:.3f}")
print(f"  shaped : {np.mean(es**2) / sigma2:.3f}")

fig, ax = plt.subplots(2, 1, figsize=(8, 10))
f, Pp = psd(ep, fs)
_, Ps = psd(es, fs)
ax[0].semilogx(f[1:], 10 * np.log10(Pp[1:]), label="Plain error PSD")
ax[0].semilogx(f[1:], 10 * np.log10(Ps[1:]), label="Noise-shaped error PSD")
ax[0].semilogx(f[1:], 10 * np.log10(np.full(len(f) - 1, 2 * sigma2 / fs)), "k--", label=r"$2\sigma_e^2/f_s$")
ax[0].semilogx(f[1:], 10 * np.log10(2 * sigma2 / fs * 4 * np.sin(np.pi * f[1:] / fs) ** 2), "r--",
               label=r"$2\sigma_e^2/f_s\cdot 4\sin^2(\pi f/f_s)$")
ax[0].axvspan(f[1], fB, color="g", alpha=0.15, label="Signal band")
ax[0].set(title="Error PSD at OSR = 16", xlabel="Frequency (Hz)", ylabel="PSD (dB re 1 V$^2$/Hz)")
ax[0].legend(fontsize=8)
ax[1].plot(np.log2(OSRs), plain, "o-", label="Plain")
ax[1].plot(np.log2(OSRs), shaped, "s-", label="Noise-shaped (measured)")
ax[1].plot(np.log2(OSRs), theo, "k--", label="Shaped, Eq. (10)")
ax[1].set_xticks(np.log2(OSRs)); ax[1].set_xticklabels(OSRs)
ax[1].set(title="In-band SQNR versus OSR (B = 8)", xlabel="OSR (log$_2$ axis)", ylabel="In-band SQNR (dB)")
ax[1].legend()
plt.tight_layout()
plt.savefig("Task4.png")
plt.show()
