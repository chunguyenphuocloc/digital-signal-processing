import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})

def quantize(x, R, B):
    Q = R / 2**B
    m = np.clip(np.round(np.asarray(x) / Q), -2**(B - 1), 2**(B - 1) - 1)
    return m * Q

def inband_power(e, fs, fB):
    # Eq. (7): P_in = (1/N^2) * sum_{|f_k| <= fB} |E_k|^2   (Parseval)
    N = len(e)
    E = np.fft.fft(e)
    f = np.fft.fftfreq(N, d=1 / fs)
    return np.sum(np.abs(E[np.abs(f) <= fB]) ** 2) / N**2

fB, B, R, A = 500, 8, 2.0, 0.9
N = 2**14
Q = R / 2**B
sigma2 = Q**2 / 12
Px = A**2 / 2

OSRs = 2 ** np.arange(0, 7)            # 1, 2, 4, ..., 64
meas, theo = [], []
for osr in OSRs:
    fs = 2 * fB * osr
    n = np.arange(N)
    x = A * np.sin(2 * np.pi * 101.3 * n / fs)
    e = quantize(x, R, B) - x
    meas.append(10 * np.log10(Px / inband_power(e, fs, fB)))
    theo.append(10 * np.log10(Px / (sigma2 / osr)))     # Eq. (6)
meas, theo = np.array(meas), np.array(theo)

print("Table 4")
print(" OSR | fs (kHz) | measured (dB) | Eq.(6) (dB)")
for o, m, t in zip(OSRs, meas, theo):
    print(f"{o:4d} | {2*fB*o/1000:8.0f} | {m:13.2f} | {t:10.2f}")

gain, icpt = np.polyfit(np.log2(OSRs), meas, 1)
print(f"\nFitted gain = {gain:.3f} dB per doubling of OSR")

plt.figure(figsize=(7, 4.5))
plt.plot(np.log2(OSRs), meas, "o-", label="Measured")
plt.plot(np.log2(OSRs), theo, "s--", label="Eq. (6)")
plt.xticks(np.log2(OSRs), OSRs)
plt.xlabel("OSR (log$_2$ axis)"); plt.ylabel("In-band SQNR (dB)")
plt.title("In-band SQNR versus OSR (no noise shaping, B = 8)")
plt.legend()
plt.tight_layout()
plt.savefig("Task3.png")
plt.show()
