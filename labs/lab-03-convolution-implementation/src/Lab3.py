# EE093IU - Lab 3: Hardware & Software Implementation of Convolution
# Student: Chu Nguyen Phuoc Loc 
# AI assistance acknowledgment: AI assistants were used to help check code and
# refine wording; all code, runs, and conclusions were verified by the student.

import numpy as np
import matplotlib.pyplot as plt
import timeit

plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})

fs, N = 500, 500                       # sampling frequency (Hz), number of samples
t = np.arange(N) / fs
rng = np.random.default_rng(7)
s = 0.6 * np.sin(2 * np.pi * 5 * t)    # clean signal
x = s + 0.15 * rng.standard_normal(N)  # noisy input, |x| < 1

def snr_db(y, ref):
    # SNR of y with respect to the reference ref (dB)
    return 10 * np.log10(np.sum(ref**2) / np.sum((y - ref) ** 2))

print("NumPy", np.__version__, "| max |x| =", round(float(np.max(np.abs(x))), 4))

# Task 1 - Direct (Software) Convolution
def conv_direct(x, h):
    x = np.asarray(x, dtype=float)
    h = np.asarray(h, dtype=float)
    Lx, Lh = len(x), len(h)
    Ly = Lx + Lh - 1
    y = np.zeros(Ly)
    for n in range(Ly):
        for k in range(Lx):
            if 0 <= n - k < Lh:
                y[n] += x[k] * h[n - k]
    return y

xa = np.array([1, 2, 3, 1])
ha = np.array([1, -1, 2])
ya = conv_direct(xa, ha)

print("x[n] =", xa.tolist(), "| Lx =", len(xa))
print("h[n] =", ha.tolist(), "| Lh =", len(ha))
print("y[n] = x[n] * h[n] =", ya.astype(int).tolist())
print(f"Length check: Ly = {len(ya)}, Lx + Lh - 1 = {len(xa) + len(ha) - 1}")

rng1 = np.random.default_rng(0)
a = rng1.standard_normal(200)
b = rng1.standard_normal(31)
diff_ref = np.max(np.abs(conv_direct(a, b) - np.convolve(a, b)))
diff_comm = np.max(np.abs(conv_direct(a, b) - conv_direct(b, a)))
print(f"max |conv_direct(a, b) - np.convolve(a, b)| = {diff_ref:.3e}")
print(f"max |conv_direct(a, b) - conv_direct(b, a)| = {diff_comm:.3e}")

fig, ax = plt.subplots(3, 1, figsize=(7.2, 7.8))
plot_specs = [
    (xa, "Input sequence x[n]", "C0"),
    (ha, "Impulse response h[n]", "C1"),
    (ya, "Linear convolution output y[n] = x[n] * h[n]", "C2"),
]
for a_, (sig, title, col) in zip(ax, plot_specs):
    idx = np.arange(len(sig))
    a_.stem(idx, sig, linefmt=f"{col}-", markerfmt=f"{col}o", basefmt="k-")
    a_.set_xticks(idx)
    a_.set_title(title)
    a_.set_xlabel("Sample index n (samples)")
    a_.set_ylabel("Amplitude (–)")

plt.tight_layout()
plt.savefig("Task1.png", bbox_inches="tight")
plt.show()

# Task 2 - Real-Time FIR Filter with a Circular Buffer
def fir_stream(x, h):
    M = len(h)
    buf = np.zeros(M)
    p = 0
    y = np.zeros(len(x))
    macs = 0
    for n in range(len(x)):
        buf[p] = x[n]
        acc = 0.0
        for k in range(M):
            acc += h[k] * buf[(p - k) % M]
            macs += 1
        y[n] = acc
        p = (p + 1) % M
    return y, macs

M = 15
h = np.ones(M) / M
y, macs = fir_stream(x, h)
yf = np.convolve(x, h)[:N]

delay = (M - 1) // 2                   # group delay = 7 samples (14 ms)
y_valid = y[M - 1:]                    # skip first M - 1 = 14 transient samples
s_aligned = s[M - 1 - delay : N - delay]

snr_in_all = snr_db(x, s)
snr_in_seg = snr_db(x[M - 1:], s[M - 1:])
snr_out = snr_db(y_valid, s_aligned)
snr_out_nocomp = snr_db(y_valid, s[M - 1:])

print(f"max |fir_stream - np.convolve| = {np.max(np.abs(y - yf)):.3e}")
print(f"MACs per sample = {macs // N}, total MACs = {macs} (N * M = {N * M})")
print(f"Group delay = {delay} samples ({delay / fs * 1000:.1f} ms)")
print(f"SNR of input (all 500 samples) = {snr_in_all:.2f} dB (n >= 14: {snr_in_seg:.2f} dB)")
print(f"SNR of output (n >= 14, delay compensated) = {snr_out:.2f} dB")
print(f"SNR improvement = {snr_out - snr_in_all:.2f} dB")
print(f"SNR of output without delay compensation   = {snr_out_nocomp:.2f} dB")

plt.figure(figsize=(8.5, 4.3))
plt.plot(t, x, alpha=0.45, label="Noisy input x[n]")
plt.plot(t, s, lw=1.8, label="Clean signal s[n]")
plt.plot(t, y, lw=1.5, label="Real-time output y[n] (delayed)")
plt.plot(t[M - 1:] - delay / fs, y_valid, "--", lw=1.5, label="Output y[n] (delay compensated)")
plt.axvspan(0, (M - 1) / fs, color="gray", alpha=0.15, label="Start-up transient (14 samples)")
plt.title("Real-time 15-point moving-average FIR filter (fs = 500 Hz)")
plt.xlabel("Time (s)")
plt.ylabel("Amplitude (–)")
plt.legend(loc="upper right", fontsize=8.5)
plt.tight_layout()
plt.savefig("Task2.png", bbox_inches="tight")
plt.show()

# Task 3 - Fixed-Point (Q15) Implementation and Overflow
def to_q15(v):
    return np.clip(np.round(2**15 * np.asarray(v, dtype=float)), -2**15, 2**15 - 1).astype(np.int64)

def fir_q15(xq, hq, mode="sat"):
    M_tap = len(hq)
    N_len = len(xq)
    yq = np.zeros(N_len, dtype=np.int64)
    for n in range(N_len):
        acc = 0                        # wide Q30 integer accumulator
        for k in range(min(M_tap, n + 1)):
            acc += int(hq[k]) * int(xq[n - k])
        v = (acc + 2**14) >> 15        # round Q30 back to Q15 (Eq. 6)
        if mode == "sat":
            yq[n] = min(max(v, -2**15), 2**15 - 1)
        elif mode == "wrap":
            yq[n] = ((v + 2**15) % 2**16) - 2**15
        else:
            yq[n] = v                  # unclipped integer for overflow check
    return yq

xq = to_q15(x)
hq = to_q15(h)
yq = fir_q15(xq, hq, mode="sat")
yq_float = yq / 2**15
snr_q15 = snr_db(yq_float, yf)
max_err_lsb = np.max(np.abs(yq - yf * 2**15))

print("hq[k] (15 taps) =", hq.tolist())
print(f"DC gain sum(hq)/2^15 = {hq.sum() / 2**15:.6f} (exact 2^15/15 = {2**15 / 15:.2f})")
print(f"SNR of Q15 vs floating point = {snr_q15:.2f} dB | max error = {max_err_lsb:.2f} LSB")

h2 = np.array([0.3, 0.5, 0.5, 0.3])
h2q = to_q15(h2)
ye = np.convolve(x, h2)[:N]
n_high = int(np.sum(ye >= 1.0))
n_low = int(np.sum(ye < -1.0))
n_out = n_high + n_low

ys = fir_q15(xq, h2q, mode="sat") / 2**15
yw = fir_q15(xq, h2q, mode="wrap") / 2**15
rms_sat = np.sqrt(np.mean((ys - ye) ** 2))
rms_wrap = np.sqrt(np.mean((yw - ye) ** 2))

print("h2q[k] =", h2q.tolist(), f"| DC gain = {h2q.sum() / 2**15:.6f}")
print(f"h2 exact range: [{ye.min():.4f}, {ye.max():.4f}] | outside [-1, 1): {n_out} (>= +1: {n_high}, < -1: {n_low})")
print(f"h2 RMS error (saturation) = {rms_sat:.4f} | RMS error (wraparound) = {rms_wrap:.4f} (ratio = {rms_wrap / rms_sat:.1f}x)")

scale = np.sum(np.abs(h2))
xs = x / scale
xsq = to_q15(xs)
raw_scaled = fir_q15(xsq, h2q, mode="raw")
n_ovf_scaled = int(np.sum((raw_scaled < -2**15) | (raw_scaled > 2**15 - 1)))
y_scaled_q15 = fir_q15(xsq, h2q, mode="sat") / 2**15
snr_scaled = snr_db(y_scaled_q15, np.convolve(xs, h2)[:N])

print(f"Scaled input (1/{scale:.1f}): overflows = {n_ovf_scaled}, raw Q15 range = [{raw_scaled.min()}, {raw_scaled.max()}], max |y| = {np.max(np.abs(y_scaled_q15)):.4f}, SNR = {snr_scaled:.2f} dB")

fig, ax = plt.subplots(2, 1, figsize=(8.5, 7.2))
ax[0].plot(t, yf, lw=1.6, label="Floating-point output")
ax[0].plot(t, yq_float, "--", lw=1.4, label="Q15 fixed-point output")
ax[0].set_title("(a) 15-point moving-average filter: Q15 versus floating-point output")
ax[0].set_xlabel("Time (s)")
ax[0].set_ylabel("Amplitude (–)")
ax[0].legend(loc="upper right")

ax[1].plot(t, ye, lw=1.5, label="Exact floating-point output")
ax[1].plot(t, ys, "--", lw=1.5, label="Q15 with saturation")
ax[1].plot(t, yw, ":", lw=1.3, label="Q15 with wraparound")
ax[1].axhline(1.0, color="k", ls="-.", lw=0.9, alpha=0.6, label="Q15 range limits [-1, +1)")
ax[1].axhline(-1.0, color="k", ls="-.", lw=0.9, alpha=0.6)
ax[1].set_title("(b) Filter h2 (DC gain = 1.6): exact, saturated, and wrapped Q15 outputs")
ax[1].set_xlabel("Time (s)")
ax[1].set_ylabel("Amplitude (–)")
ax[1].legend(loc="upper right", fontsize=8.5)

plt.tight_layout()
plt.savefig("Task3.png", bbox_inches="tight")
plt.show()

# Task 4 - Fast Convolution: FFT and Overlap-Add
def conv_fft(x, h):
    Ly = len(x) + len(h) - 1
    Nf = 1 << (Ly - 1).bit_length()    # next power of 2 >= Lx + Lh - 1
    return np.fft.irfft(np.fft.rfft(x, Nf) * np.fft.rfft(h, Nf), Nf)[:Ly]

def overlap_add(x, h, L=1024):
    Lh = len(h)
    Nf = 1 << (L + Lh - 2).bit_length()
    H = np.fft.rfft(h, Nf)
    y = np.zeros(len(x) + Lh - 1)
    for r_idx in range(0, len(x), L):
        xr = x[r_idx : r_idx + L]
        yr = np.fft.irfft(np.fft.rfft(xr, Nf) * H, Nf)[: len(xr) + Lh - 1]
        y[r_idx : r_idx + len(yr)] += yr
    return y

rng4 = np.random.default_rng(1)
xl = rng4.standard_normal(20000)
hl = rng4.standard_normal(255)
y_ref = np.convolve(xl, hl)
err_fft = np.max(np.abs(conv_fft(xl, hl) - y_ref))
err_ola = np.max(np.abs(overlap_add(xl, hl, L=1024) - y_ref))
print(f"Verification (Lx=20000, Lh=255, Ly={len(y_ref)}, Nf={1 << (len(y_ref)-1).bit_length()}):")
print(f"  max |conv_fft - np.convolve|    = {err_fft:.3e}")
print(f"  max |overlap_add - np.convolve| = {err_ola:.3e}")

y_circ4 = np.fft.irfft(np.fft.rfft(xa, 4) * np.fft.rfft(ha, 4), 4)
print("4-point FFT product (Nf = 4, no zero padding):", np.round(y_circ4, 6).astype(int).tolist())
print("Linear convolution from Task 1 (Ly = 6)      :", ya.astype(int).tolist())

Lhs = [8, 32, 128, 512, 2048]
times = []
print("\nExecution time for Lx = 20 000 samples (best of 5 runs, ms):")
print("  Lh | Direct (np.convolve) | conv_fft | overlap_add | MACs (direct)")
for Lh in Lhs:
    hh = rng4.standard_normal(Lh)
    t_dir = min(timeit.repeat(lambda: np.convolve(xl, hh), number=1, repeat=5)) * 1e3
    t_fft = min(timeit.repeat(lambda: conv_fft(xl, hh), number=1, repeat=5)) * 1e3
    t_ola = min(timeit.repeat(lambda: overlap_add(xl, hh, L=1024), number=1, repeat=5)) * 1e3
    times.append((t_dir, t_fft, t_ola))
    print(f"{Lh:4d} | {t_dir:20.3f} | {t_fft:8.3f} | {t_ola:11.3f} | {20000 * Lh:13,d}")

times = np.array(times)
fig, ax = plt.subplots(figsize=(7.5, 4.6))
for idx, label in enumerate(["Direct (np.convolve)", "Single FFT (conv_fft)", "Overlap-add (L = 1024)"]):
    ax.loglog(Lhs, times[:, idx], "o-", lw=1.6, label=label)
ax.set_xticks(Lhs)
ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
ax.set_title("Execution time versus filter length (Lx = 20 000 samples)")
ax.set_xlabel("Filter length $L_h$ (taps)")
ax.set_ylabel("Execution time (ms)")
ax.legend()
plt.tight_layout()
plt.savefig("Task4.png", bbox_inches="tight")
plt.show()
