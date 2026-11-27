"""
EE093IU - Digital Signal Processing Laboratory
Lab 5: Z-Transform Applications & Transfer Functions
Student: Chu Nguyen Phuoc Loc 
Submission Date: 19/11/2026
Instructor: Dr. Huynh Vo Trung Dung

Academic Integrity & AI Acknowledgment:
External artificial intelligence tools (Google DeepMind Antigravity, Claude) were consulted as interactive computational assistants to help draft and check Python code, verify analytical derivations, format matplotlib plots, and refine report wording. All derivations, interpretations, code implementations, and conclusions were independently reviewed and verified by the student.
"""

import numpy as np
import matplotlib.pyplot as plt
import scipy
from scipy import signal

# Set plotting styles
plt.rcParams.update({
    "figure.dpi": 110,
    "axes.grid": True,
    "grid.alpha": 0.3
})

def padd(p, q):
    # Sum of two polynomials in z^-1 given as coefficient arrays of possibly different length
    L = max(len(p), len(q))
    return np.r_[p, np.zeros(L - len(p))] + np.r_[q, np.zeros(L - len(q))]

def dc_gain(b, a):
    # H(1) = sum(b) / sum(a)
    return np.sum(b) / np.sum(a)

print("NumPy", np.__version__, "| SciPy", scipy.__version__)

# Task 1 Implementation
b1 = np.array([0.2, 0.2])
a1 = np.array([1.0, -1.2, 0.72])

# Zero-pole-gain analysis
z1, p1, k1 = signal.tf2zpk(b1, a1)
p_radius = np.abs(p1)
p_angle_deg = np.rad2deg(np.angle(p1))

# Predicted DC gain via Eq. (2)
H1_dc = dc_gain(b1, a1)

# Impulse and step responses for n = 0 ... 39
n1 = np.arange(40)
delta = np.zeros(40); delta[0] = 1.0
step = np.ones(40)

h1 = signal.lfilter(b1, a1, delta)
y_step1 = signal.lfilter(b1, a1, step)

y_39 = y_step1[39]
peak_val = np.max(y_step1)
peak_idx = int(np.argmax(y_step1))
overshoot_pct = (peak_val - H1_dc) / H1_dc * 100.0

# 2% settling index
band_low = 0.98 * H1_dc
band_high = 1.02 * H1_dc
settling_idx = -1
for i in range(len(y_step1)):
    if np.all(np.abs(y_step1[i:] - H1_dc) <= 0.02 * H1_dc):
        settling_idx = i
        break

print(f"Zeros:               {z1}")
print(f"Poles:               {p1}")
print(f"Pole radius:         {p_radius[0]:.6f}")
print(f"Pole angles (deg):   {p_angle_deg[0]:.2f}, {p_angle_deg[1]:.2f}")
print(f"Predicted DC gain:   {H1_dc:.6f} (exact 10/13 = {10/13:.6f})")
print(f"y_step[39]:          {y_39:.6f}")
print(f"Peak value:          {peak_val:.6f} at n = {peak_idx}")
print(f"Overshoot:           {overshoot_pct:.2f}%")
print(f"2% settling index:   n = {settling_idx}")

# Plotting Task 1
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
ax1.stem(n1, h1, linefmt='b-', markerfmt='bo', basefmt='k-')
ax1.set_ylabel("Amplitude")
ax1.set_title(r"(a) Impulse Response $h[n]$")
ax1.grid(True, alpha=0.3)

ax2.stem(n1, y_step1, linefmt='r-', markerfmt='ro', basefmt='k-')
ax2.axhline(H1_dc, color='g', linestyle='--', label=f"DC Gain $H(1) = {H1_dc:.4f}$")
ax2.axhline(band_high, color='gray', linestyle=':', label=r"$\pm 2\%$ Settling Band")
ax2.axhline(band_low, color='gray', linestyle=':')
ax2.plot(peak_idx, peak_val, 'k^', markersize=8, label=f"Peak: {peak_val:.4f} ($n={peak_idx}$)")
ax2.plot(settling_idx, y_step1[settling_idx], 'ms', markersize=8, label=f"2% Settling ($n={settling_idx}$)")
ax2.set_xlabel("Sample index $n$")
ax2.set_ylabel("Amplitude")
ax2.set_title(r"(b) Unit-Step Response $y_{\mathrm{step}}[n]$")
ax2.legend(loc="lower right", framealpha=0.9, fontsize=8.5)
ax2.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()

# Task 2 Implementation
bG = np.array([0.0, 0.1])
aG = np.array([1.0, -0.5])
bH = np.array([0.0, 0.5])
aH = np.array([1.0, -0.1])

def series(b1, a1, b2, a2):
    return np.convolve(b1, b2), np.convolve(a1, a2)

def parallel(b1, a1, b2, a2):
    return (padd(np.convolve(b1, a2), np.convolve(b2, a1)),
            np.convolve(a1, a2))

def feedback(b1, a1, b2, a2, sign=-1):
    num = np.convolve(b1, a2)
    if sign == -1:
        den = padd(np.convolve(a1, a2), np.convolve(b1, b2))
    else:
        den = padd(np.convolve(a1, a2), -np.convolve(b1, b2))
    return num, den

# Interconnections
b_GH, a_GH = series(bG, aG, bH, aH)
b_GplusH, a_GplusH = parallel(bG, aG, bH, aH)

# Closed-loop system for K = 2
K_test = 2.0
b_closed, a_closed = feedback(K_test * bG, aG, bH, aH, sign=-1)
T_dc = dc_gain(b_closed, a_closed)

# Sample-by-sample difference equations vs lfilter
N2 = 50
u = np.ones(N2)
y_sim = np.zeros(N2)
f_sim = np.zeros(N2)
v_sim = np.zeros(N2)

for n in range(N2):
    f_prev = f_sim[n-1] if n >= 1 else 0.0
    y_prev = y_sim[n-1] if n >= 1 else 0.0
    f_sim[n] = 0.1 * f_prev + 0.5 * y_prev
    v_sim[n] = K_test * (u[n] - f_sim[n])
    v_prev = v_sim[n-1] if n >= 1 else 0.0
    y_sim[n] = 0.5 * y_prev + 0.1 * v_prev

y_lfilt = signal.lfilter(b_closed, a_closed, u)
sim_diff = np.max(np.abs(y_sim - y_lfilt))

# Stability sweep for K from -12 to 22 (step 0.1)
K_range = np.arange(-12.0, 22.1, 0.1)
max_pole_r = [np.max(np.abs(np.roots([1.0, -0.6, 0.05 + 0.05 * K]))) for K in K_range]

print("G*H b:", b_GH, "a:", a_GH)
print("G+H b:", b_GplusH, "a:", a_GplusH)
print("Closed-loop b (K=2):", b_closed)
print("Closed-loop a (K=2):", a_closed)
print(f"Closed-loop DC gain: {T_dc:.6f} (exact 18/55 = {18/55:.6f})")
print(f"Max abs diff (sim vs lfilter): {sim_diff:.2e}")

# Plot step response and pole radius vs K
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
ax1.plot(np.arange(N2), y_sim, 'b-o', markersize=4, label="Sample-by-sample sim", lw=1.2)
ax1.plot(np.arange(N2), y_lfilt, 'r--', label=r"Closed-loop $T(z)$ via lfilter", lw=1.2)
ax1.axhline(T_dc, color='g', linestyle=':', label=f"DC Gain $T(1) = {T_dc:.4f}$")
ax1.set_xlabel("Sample index $n$")
ax1.set_ylabel("Amplitude")
ax1.set_title(r"(a) Closed-Loop Step Response ($K = 2$)")
ax1.legend(loc="lower right", framealpha=0.9, fontsize=8.5)
ax1.grid(True, alpha=0.3)

ax2.plot(K_range, max_pole_r, 'b-', lw=1.5, label=r"$\max |p_i|$")
ax2.axhline(1.0, color='r', linestyle='--', label="Unit circle ($|z|=1$)")
ax2.axvline(-9.0, color='k', linestyle=':', label=r"$K = -9$")
ax2.axvline(19.0, color='m', linestyle=':', label=r"$K = 19$")
ax2.fill_between(K_range, 0, 2.0, where=(K_range > -9.0) & (K_range < 19.0),
                 color='green', alpha=0.15, label="Stable ($-9 < K < 19$)")
ax2.set_xlim(-12, 22); ax2.set_ylim(0, 2.0)
ax2.set_xlabel("Forward gain $K$"); ax2.set_ylabel("Maximum Pole Radius")
ax2.set_title(r"(b) Stability vs Gain $K$")
ax2.legend(loc="upper center", framealpha=0.9, fontsize=8)
ax2.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()

# Task 3 Implementation
fs = 500.0
f0 = 50.0
r = 0.95
w0 = 2 * np.pi * f0 / fs
cos_w0 = np.cos(w0)

# Filter coefficients
b0 = (1 - 2 * r * cos_w0 + r**2) / (2 * (1 - cos_w0))
b_notch = b0 * np.array([1.0, -2 * cos_w0, 1.0])
a_notch = np.array([1.0, -2 * r * cos_w0, r**2])

# Direct evaluation Eq. (7)
def freq_resp(b, a, f, fs):
    w = 2 * np.pi * np.atleast_1d(f) / fs
    k_b = np.arange(len(b))
    k_a = np.arange(len(a))
    num = np.exp(-1j * np.outer(w, k_b)) @ b
    den = np.exp(-1j * np.outer(w, k_a)) @ a
    H = num / den
    return H if len(H) > 1 else H[0]

# Geometric evaluation Eq. (8)
z_zeros = np.roots(b_notch)
p_poles = np.roots(a_notch)

def freq_resp_geom(b0, zeros, poles, f, fs):
    w = 2 * np.pi * f / fs
    ejw = np.exp(1j * w)
    v_z = [ejw - zk for zk in zeros]
    v_p = [ejw - pk for pk in poles]
    mag = b0 * np.prod([np.abs(v) for v in v_z]) / np.prod([np.abs(v) for v in v_p])
    angle_rad = np.sum([np.angle(v) for v in v_z]) - np.sum([np.angle(v) for v in v_p])
    angle_rad = (angle_rad + np.pi) % (2 * np.pi) - np.pi
    return mag, angle_rad

# Verification against signal.freqz and geometric formula Eq. (8) at 45 Hz
H_45_dir = freq_resp(b_notch, a_notch, 45.0, fs)
_, H_45_scipy = signal.freqz(b_notch, a_notch, worN=[2*np.pi*45.0/fs])
mag_45_g, ph_45_g = freq_resp_geom(b0, z_zeros, p_poles, 45.0, fs)

print(f"45 Hz Direct: |H| = {np.abs(H_45_dir):.6f}, phase = {np.rad2deg(np.angle(H_45_dir)):.2f} deg")
print(f"45 Hz freqz:  |H| = {np.abs(H_45_scipy[0]):.6f}, phase = {np.rad2deg(np.angle(H_45_scipy[0])):.2f} deg")
print(f"45 Hz Geom:   |H| = {mag_45_g:.6f}, phase = {np.rad2deg(ph_45_g):.2f} deg")
print(f"Discrepancy Direct vs Geom: {abs(np.abs(H_45_dir) - mag_45_g):.2e}\n")

# Dense grid for -3 dB bandwidth
f_dense = np.linspace(0, fs / 2, 200000)
H_dense = freq_resp(b_notch, a_notch, f_dense, fs)
mag_dense = np.abs(H_dense)

# Half-power (-3.0103 dB) threshold
mask_half = mag_dense <= (1.0 / np.sqrt(2.0))
f1_meas, f2_meas = f_dense[mask_half][0], f_dense[mask_half][-1]
bw_meas = f2_meas - f1_meas
bw_approx = (1 - r) * fs / np.pi

print(f"b0:                      {b0:.6f}")
print(f"Measured -3 dB BW:       {bw_meas:.4f} Hz (f1 = {f1_meas:.2f} Hz, f2 = {f2_meas:.2f} Hz)")
print(f"Approximate -3 dB BW:    {bw_approx:.4f} Hz (relative deviation: {abs(bw_meas - bw_approx)/bw_approx * 100:.2f}%)\n")

print(f"{'f (Hz)':<8} | {'|H|':<10} | {'|H| (dB)':<10} | {'Phase (deg)':<12}")
print("-" * 50)
table4_freqs = [0.0, 5.0, 12.0, 45.0, 50.0, 55.0, 250.0]
for f_val in table4_freqs:
    H_val = freq_resp(b_notch, a_notch, f_val, fs)
    mag = np.abs(H_val)
    mag_db = 20 * np.log10(mag) if mag > 1e-12 else -np.inf
    ph_deg = np.rad2deg(np.angle(H_val))
    db_str = f"{mag_db:.2f}" if mag_db != -np.inf else "-inf"
    print(f"{f_val:<8.1f} | {mag:<10.6f} | {db_str:<10} | {ph_deg:.2f}")

# Plotting Task 3
fig = plt.figure(figsize=(15, 4.5))

ax1 = fig.add_subplot(1, 3, 1)
uc = plt.Circle((0, 0), 1.0, color='gray', fill=False, linestyle='--', lw=1.2, label="Unit circle")
ax1.add_artist(uc)
ax1.plot(np.real(z_zeros), np.imag(z_zeros), 'o', markersize=8, fillstyle='none', markeredgewidth=2, color='blue', label=r"Zeros ($e^{\pm j \omega_0}$)")
ax1.plot(np.real(p_poles), np.imag(p_poles), 'x', markersize=8, markeredgewidth=2, color='red', label=r"Poles ($r e^{\pm j \omega_0}$)")
ax1.set_xlim(-1.25, 1.25); ax1.set_ylim(-1.25, 1.25)
ax1.set_aspect('equal', adjustable='box') # Strictly circular
ax1.set_title("(a) Pole–Zero Plot"); ax1.set_xlabel(r"$\mathrm{Re}(z)$"); ax1.set_ylabel(r"$\mathrm{Im}(z)$")
ax1.axhline(0, color='black', lw=0.5); ax1.axvline(0, color='black', lw=0.5)
ax1.legend(loc="lower left", fontsize=8); ax1.grid(True, alpha=0.3)

ax2 = fig.add_subplot(1, 3, 2)
mag_dense_dB = 20 * np.log10(np.maximum(mag_dense, 1e-6))
ax2.plot(f_dense, mag_dense_dB, 'b-', lw=1.5, label=r"$|H(e^{j\omega})|$ (dB)")
ax2.axhline(-3.0103, color='r', linestyle='--', label=r"$-3$ dB threshold ($1/\sqrt{2}$)")
ax2.axvline(f1_meas, color='g', linestyle=':', label=f"$f_1 = {f1_meas:.2f}$ Hz")
ax2.axvline(f2_meas, color='g', linestyle=':', label=f"$f_2 = {f2_meas:.2f}$ Hz")
ax2.set_xlim(0, 100); ax2.set_ylim(-40, 2)
ax2.set_title(r"(b) Magnitude Response (dB)"); ax2.set_xlabel("Frequency $f$ (Hz)"); ax2.set_ylabel("Gain (dB)")
ax2.legend(loc="lower right", fontsize=8); ax2.grid(True, alpha=0.3)

ax3 = fig.add_subplot(1, 3, 3)
ax3.plot(f_dense, np.rad2deg(np.angle(H_dense)), 'g-', lw=1.5, label=r"$\angle H(e^{j\omega})$")
ax3.axvline(50, color='r', linestyle=':', label="$f_0 = 50$ Hz")
ax3.plot(45.0, np.rad2deg(np.angle(freq_resp(b_notch, a_notch, 45.0, fs))), 'bo', label=r"45 Hz ($-37.05^\circ$)")
ax3.plot(55.0, np.rad2deg(np.angle(freq_resp(b_notch, a_notch, 55.0, fs))), 'mo', label=r"55 Hz ($+41.11^\circ$)")
ax3.set_xlim(0, 100); ax3.set_title(r"(c) Phase Response $\angle H(e^{j\omega})$")
ax3.set_xlabel("Frequency $f$ (Hz)"); ax3.set_ylabel("Phase (deg)")
ax3.legend(loc="lower right", fontsize=8); ax3.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()

# Task 4 Implementation
N4 = int(2.0 * fs)
t4 = np.arange(N4) / fs

s_clean = np.sin(2 * np.pi * 5.0 * t4) + 0.5 * np.sin(2 * np.pi * 12.0 * t4)
hum = 0.8 * np.cos(2 * np.pi * 50.0 * t4)
x_corr = s_clean + hum

# Filter corrupted signal and pure hum
y_filt = signal.lfilter(b_notch, a_notch, x_corr)
y_hum_only = signal.lfilter(b_notch, a_notch, hum)

# Steady-state prediction via Eq. (9)
H_5 = freq_resp(b_notch, a_notch, 5.0, fs)
H_12 = freq_resp(b_notch, a_notch, 12.0, fs)
mag_5, phase_5 = np.abs(H_5), np.angle(H_5)
mag_12, phase_12 = np.abs(H_12), np.angle(H_12)

y_ss_pred = (mag_5 * np.sin(2 * np.pi * 5.0 * t4 + phase_5) + 
             0.5 * mag_12 * np.sin(2 * np.pi * 12.0 * t4 + phase_12))

# Evaluation for t >= 0.5 s (steady-state window, length 750)
mask_eval = t4 >= 0.5
s_eval = s_clean[mask_eval]
x_eval = x_corr[mask_eval]
y_eval = y_filt[mask_eval]
y_ss_eval = y_ss_pred[mask_eval]
hum_eval = hum[mask_eval]
y_hum_eval = y_hum_only[mask_eval]

# Power and SNR calculations
power_clean = np.sum(s_eval**2)
snr_before = 10 * np.log10(power_clean / np.sum((x_eval - s_eval)**2))
snr_after = 10 * np.log10(power_clean / np.sum((y_eval - s_eval)**2))

# Isolated SNR error breakdown
y_phase = (np.sin(2 * np.pi * 5.0 * t4[mask_eval] + phase_5) + 
           0.5 * np.sin(2 * np.pi * 12.0 * t4[mask_eval] + phase_12))
snr_phase_only = 10 * np.log10(power_clean / np.sum((y_phase - s_eval)**2))

y_amp = (mag_5 * np.sin(2 * np.pi * 5.0 * t4[mask_eval]) + 
         0.5 * mag_12 * np.sin(2 * np.pi * 12.0 * t4[mask_eval]))
snr_amp_only = 10 * np.log10(power_clean / np.sum((y_amp - s_eval)**2))

# Hum RMS values and attenuation
rms_hum_before = np.sqrt(np.mean(hum_eval**2))
rms_hum_after = np.sqrt(np.mean(y_hum_eval**2))
hum_atten_dB = 20 * np.log10(rms_hum_before / rms_hum_after)

# Output vs Eq. (9) model agreement
rms_pred_diff = np.sqrt(np.mean((y_eval - y_ss_eval)**2))

# Transient decay metrics
n_1pct = np.log(0.01) / np.log(r)
r_250 = r**250

print(f"SNR before filtering:        {snr_before:.2f} dB")
print(f"SNR after filtering:         {snr_after:.2f} dB")
print(f"Phase-only error SNR:        {snr_phase_only:.2f} dB")
print(f"Amplitude-only error SNR:    {snr_amp_only:.2f} dB")
print(f"Hum RMS before filtering:    {rms_hum_before:.4f}")
print(f"Hum RMS after filtering:     {rms_hum_after:.2e} (attenuation: {hum_atten_dB:.2f} dB)")
print(f"Residual vs Eq. (9) model:   {rms_pred_diff:.2e}")
print(f"Transient duration (r^n=1%): {n_1pct:.2f} samples ({n_1pct / fs:.3f} s)")
print(f"r^250 at t = 0.5 s:          {r_250:.3e}")

# Plotting Task 4
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 7.5))

mask_plot1 = t4 <= 1.0
t_plot1 = t4[mask_plot1]
ax1.plot(t_plot1, x_corr[mask_plot1], color='silver', lw=1.0, 
         label=r"Corrupted input $x(t) = s(t) + 0.8\cos(100\pi t)$")
ax1.plot(t_plot1, s_clean[mask_plot1], 'g--', lw=1.5, label="Clean signal $s(t)$")
ax1.plot(t_plot1, y_filt[mask_plot1], 'b-', lw=1.2, label="Notch filter output $y(t)$")
ax1.axvline(0.5, color='k', linestyle=':', label=r"Evaluation threshold $t = 0.5$ s")
ax1.set_ylim(-2.6, 3.2)
ax1.set_title(r"(a) Corrupted Input, Clean Signal, and Filter Output ($0 \leq t \leq 1$ s)")
ax1.set_xlabel("Time $t$ (s)"); ax1.set_ylabel("Amplitude")
ax1.legend(loc="upper right", framealpha=0.92, fontsize=8.5, ncol=2)
ax1.grid(True, alpha=0.3)

mask_plot2 = (t4 >= 0.5) & (t4 <= 1.0)
t_plot2 = t4[mask_plot2]
ax2.plot(t_plot2, y_filt[mask_plot2], 'b-', lw=1.8, label="Filter output $y(t)$")
ax2.plot(t_plot2, y_ss_pred[mask_plot2], 'r--', lw=1.5, label="Steady-state prediction (Eq. 9)")
ax2.plot(t_plot2, y_filt[mask_plot2] - y_ss_pred[mask_plot2], 'k:', lw=1.2, 
         label="Difference (Output $-$ Prediction)")
ax2.set_title(r"(b) Filter Output vs Steady-State Model ($0.5 \leq t \leq 1.0$ s)")
ax2.set_xlabel("Time $t$ (s)"); ax2.set_ylabel("Amplitude")
ax2.legend(loc="upper right", framealpha=0.92, fontsize=8.5)
ax2.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()
