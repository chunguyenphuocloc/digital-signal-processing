# EE093IU - Digital Signal Processing Laboratory
# Lab 5: Z-Transform Applications & Transfer Functions
- **Student Name:** Chu Nguyen Phuoc Loc (Chu Nguyễn Phước Lộc)
- **Submission Date:** 19/11/2026
- **Course Instructor:** Dr. Huynh Vo Trung Dung

---

## Academic Integrity & AI Assistance Acknowledgment
In compliance with the International University – VNU-HCM academic integrity guidelines and course regulations for EE093IU, the author declares that this laboratory report represents their own analytical and experimental work. External artificial intelligence tools (Google DeepMind Antigravity, Claude) were utilized as interactive computational assistants to cross-verify analytical mathematical derivations, validate numerical algorithm implementations, assist in formatting Python/Matplotlib plotting scripts, and ensure consistency across tabular data. All derivations, interpretations, code implementations, numerical findings, and conclusions have been rigorously vetted, inspected, and validated by the author, who takes full responsibility for the submitted work.

---

## Nomenclature and Table of Symbols
| Symbol | Description | Unit |
| :--- | :--- | :---: |
| $H(z), T(z)$ | Open-loop transfer function, closed-loop transfer function | — |
| $b_k, a_k$ | Numerator and denominator polynomial coefficients in powers of $z^{-1}$ | — |
| $z_k, p_k$ | System zeros and system poles in the complex $z$-plane | — |
| $r, \theta$ | Pole radius (modulus) and pole angle in polar form ($p = r e^{j\theta}$) | —, rad / deg |
| $H(1), T(1)$ | System DC gain evaluated at $z = 1$ ($\omega = 0$) | — |
| $y_{\mathrm{step}}[n]$ | Discrete-time unit-step response sequence | — |
| $K$ | Forward amplifier / controller gain parameter in feedback loop | — |
| $f_s, f_0$ | Sampling rate ($500\text{ Hz}$), power-line notch frequency ($50\text{ Hz}$) | Hz |
| $\omega_0$ | Normalized discrete angular notch frequency ($\omega_0 = 2\pi f_0 / f_s = 0.2\pi$) | rad/sample |
| $b_0$ | Notch filter normalization factor ensuring unity DC gain ($H(1) = 1$) | — |
| $\Delta f_{-3\mathrm{dB}}$ | Half-power bandwidth ($1/\sqrt{2}$ threshold $\approx -3.0103\text{ dB}$) | Hz |
| $\mathrm{SNR}$ | Signal-to-Noise Ratio ($10\log_{10}(P_{\mathrm{signal}} / P_{\mathrm{noise}})$) | dB |
| $\tau_g(\omega)$ | Group delay ($-\frac{d\angle H(e^{j\omega})}{d\omega}$) | samples, ms |

---

## I. Task 1 – Transfer Function, Step Response and DC Gain

### 1. Hand Derivation of $H(z)$, Zeros, Poles, and DC Gain
Given the linear constant-coefficient difference equation:
$$y[n] - 1.2y[n-1] + 0.72y[n-2] = 0.2x[n] + 0.2x[n-1]$$
Assuming zero initial conditions and taking the bilateral $\mathcal{Z}$-transform:
$$Y(z) \left[ 1 - 1.2 z^{-1} + 0.72 z^{-2} \right] = X(z) \left[ 0.2 + 0.2 z^{-1} \right]$$
The system transfer function is:
$$H(z) = \frac{Y(z)}{X(z)} = \frac{0.2 + 0.2 z^{-1}}{1 - 1.2 z^{-1} + 0.72 z^{-2}} = \frac{0.2(1 + z^{-1})}{1 - 1.2 z^{-1} + 0.72 z^{-2}}$$
Expressed in positive powers of $z$:
$$H(z) = \frac{0.2 z(z + 1)}{z^2 - 1.2 z + 0.72}$$

**Zero-Pole-Gain Form:**
- **Zero:** $z_1 = -1.0$ (and a trivial zero at the origin $z = 0$ in the full rational form). Overall gain factor $k = 0.2$.
- **Poles:** Roots of $z^2 - 1.2 z + 0.72 = 0$:
  $$p_{1,2} = \frac{1.2 \pm \sqrt{1.44 - 2.88}}{2} = 0.6 \pm j 0.6$$
- **Polar Representation:**
  $$r = |p_{1,2}| = \sqrt{0.6^2 + 0.6^2} = \sqrt{0.72} \approx 0.848528$$
  $$\theta = \pm \arctan(0.6 / 0.6) = \pm \frac{\pi}{4}\text{ rad} = \pm 45.0^\circ$$
  Since $r = 0.8485 < 1$, both poles lie strictly inside the unit circle, confirming **strict causal BIBO stability**.

**Predicted DC Gain:**
$$H(1) = \left. H(z) \right|_{z=1} = \frac{0.2 + 0.2}{1 - 1.2 + 0.72} = \frac{0.40}{0.52} = \frac{10}{13} \approx 0.769231$$

### 2. Table 2 Deliverables
| Quantity | Value | Notes & Derivation |
|---|---|---|
| Transfer function $H(z)$ | $\frac{0.2 + 0.2z^{-1}}{1 - 1.2z^{-1} + 0.72z^{-2}}$ | Second-order discrete IIR filter |
| Zeros | $z_1 = -1.0$ (and $z = 0$) | Transmission zero at Nyquist frequency $\omega = \pi$ |
| Poles | $p_{1,2} = 0.6 \pm j0.6$ | Complex-conjugate pole pair |
| Pole radius & angle | $r = 0.848528, \theta = \pm 45.0^\circ$ | Pseudoperiod $N_0 = 360^\circ / 45^\circ = 8$ samples |
| Predicted DC gain $H(1)$ | $0.769231$ ($10/13$) | Evaluated via Eq. (2) |
| Unit-step value $y[39]$ | $0.768153$ | Matches DC gain within $0.14\%$ residual transient error |
| Peak value & index | $1.168000$ at $n = 3$ | First overshoot peak; overshoot = $51.84\%$ |
| 2% settling index | $n = 21$ | Stays within $[0.98, 1.02] \times H(1)$ for $n \ge 21$ |

---

## II. Task 2 – Interconnected Systems and Feedback

### 1. Interconnection Formulas and Closed-Loop Derivations
Given forward plant $G(z) = \frac{0.1 z^{-1}}{1 - 0.5 z^{-1}}$ and feedback plant $H(z) = \frac{0.5 z^{-1}}{1 - 0.1 z^{-1}}$:
- **Cascade Connection $G(z) H(z)$:**
  $$G(z) H(z) = \frac{0.05 z^{-2}}{1 - 0.6 z^{-1} + 0.05 z^{-2}}$$
- **Parallel Connection $G(z) + H(z)$:**
  $$G(z) + H(z) = \frac{0.6 z^{-1} - 0.26 z^{-2}}{1 - 0.6 z^{-1} + 0.05 z^{-2}}$$
- **Negative Feedback Loop $T(z) = \frac{K G(z)}{1 + K G(z) H(z)}$:**
  $$T(z) = \frac{0.1 K z^{-1} - 0.01 K z^{-2}}{1 - 0.6 z^{-1} + (0.05 + 0.05 K) z^{-2}}$$
- **Evaluation for $K = 2$:**
  $$T(z) = \frac{0.2 z^{-1} - 0.02 z^{-2}}{1 - 0.6 z^{-1} + 0.15 z^{-2}}$$
  $$T(1) = \frac{0.2 - 0.02}{1 - 0.6 + 0.15} = \frac{0.18}{0.55} = \frac{18}{55} \approx 0.327273$$

### 2. Analytical Hand Derivation of the Stability Range (Eq. 6)
Characteristic polynomial:
$$A_T(z) = 1 + a_1 z^{-1} + a_2 z^{-2} = 1 - 0.6 z^{-1} + (0.05 + 0.05 K) z^{-2} = 0$$
where $a_1 = -0.6$ and $a_2 = 0.05(1 + K)$. By the second-order stability triangle (Eq. 6):
1. **Condition 1 ($|a_2| < 1$):**
   $$-1 < 0.05(1 + K) < 1 \implies -20 < 1 + K < 20 \implies -21 < K < 19$$
2. **Condition 2 ($1 + a_1 + a_2 > 0$):**
   $$1 - 0.6 + 0.05(1 + K) > 0 \implies 0.45 + 0.05 K > 0 \implies K > -9$$
3. **Condition 3 ($1 - a_1 + a_2 > 0$):**
   $$1 - (-0.6) + 0.05(1 + K) > 0 \implies 1.65 + 0.05 K > 0 \implies K > -33$$
Intersection yields the exact stable interval:
$$\mathbf{-9 < K < 19}$$

### 3. Table 3 Deliverables
| Connection / Metric | Numerator $b$ | Denominator $a$ | Notes |
|---|---|---|---|
| Cascade $G(z) H(z)$ | $[0, 0, 0.05]$ | $[1, -0.6, 0.05]$ | Poles at $z = 0.5, 0.1$ |
| Parallel $G(z) + H(z)$ | $[0, 0.6, -0.26]$ | $[1, -0.6, 0.05]$ | Common denominator polynomial |
| Closed-loop $T(z)$ ($K=2$) | $[0, 0.2, -0.02]$ | $[1, -0.6, 0.15]$ | Negative feedback loop via Eq. (5) |
| Closed-loop DC gain $T(1)$ | $0.327273$ ($18/55$) | — | Matches step response steady-state |
| Discrepancy (sim vs lfilter) | $1.11 \times 10^{-16}$ | — | Exact machine-precision match |
| Stable range of $K$ | $-9 < K < 19$ | — | Derived analytically via Eq. (6) |

---

## III. Task 3 – Frequency Response and Notch-Filter Design

### 1. Hand Calculation of 50 Hz Notch Filter Coefficients
Given: $f_s = 500\text{ Hz}$, $f_0 = 50\text{ Hz}$, $r = 0.95$.
- Normalized notch frequency:
  $$\omega_0 = 2\pi \frac{50}{500} = 0.2\pi = \frac{\pi}{5}\text{ rad/sample} = 36.0^\circ$$
  $$\cos\omega_0 = \cos(36^\circ) = \frac{1 + \sqrt{5}}{4} \approx 0.80901699$$
- **Zero Placement ($e^{\pm j\omega_0}$):**
  $$B(z) = 1 - 2\cos\omega_0 z^{-1} + z^{-2} = 1 - 1.618034 z^{-1} + z^{-2}$$
- **Pole Placement ($r e^{\pm j\omega_0}$):**
  $$A(z) = 1 - 2r\cos\omega_0 z^{-1} + r^2 z^{-2} = 1 - 1.537132 z^{-1} + 0.902500 z^{-2}$$
- **DC Gain Normalization ($b_0$ for $H(1) = 1$ via Eq. 11):**
  $$b_0 = \frac{1 - 2r\cos\omega_0 + r^2}{2(1 - \cos\omega_0)} = \frac{1 - 1.53713229 + 0.9025}{2(1 - 0.80901699)} = \frac{0.36536771}{0.38196601} \approx 0.95654508$$
- **Coefficients:**
  $$b = [0.956545, -1.547722, 0.956545], \quad a = [1.000000, -1.537132, 0.902500]$$

### 2. Geometric Verification (Eq. 8) and Cross-Checks
Evaluating Eq. (7) with `freq_resp` matches `scipy.signal.freqz` and the geometric pole-zero formula Eq. (8):
$$|H(e^{j\omega})| = b_0 \frac{|e^{j\omega} - z_1| \cdot |e^{j\omega} - z_2|}{|e^{j\omega} - p_1| \cdot |e^{j\omega} - p_2|}$$
At $f = 45\text{ Hz}$:
- Direct polynomial evaluation Eq. (7): $|H(45)| = 0.779090$, $\angle H(45) = -37.05^\circ$
- `signal.freqz`: $|H(45)| = 0.779090$, $\angle H(45) = -37.05^\circ$
- Geometric formula Eq. (8): $|H(45)| = 0.779090$, $\angle H(45) = -37.05^\circ$
- Discrepancy: $< 2 \times 10^{-15}$ (exact machine-precision agreement).

### 3. Bandwidth Analysis
- **Half-power ($-3.0103\text{ dB}$, $1/\sqrt{2}$) bandwidth:**
  $$f_1 = 45.9652\text{ Hz}, \quad f_2 = 54.0340\text{ Hz} \implies \Delta f_{-3\mathrm{dB}} = \mathbf{8.0688\text{ Hz}}$$
- **Theoretical approximate bandwidth (Eq. 12):**
  $$\Delta f_{\mathrm{approx}} \approx \frac{1 - r}{\pi} f_s = \frac{0.05}{\pi} \times 500 = \frac{25}{\pi} \approx \mathbf{7.9577\text{ Hz}}$$
- **Relative deviation:** $\frac{8.0688 - 7.9577}{7.9577} \times 100\% = \mathbf{1.40\%}$ (or $1.63\%$ using an exact $-3.00\text{ dB}$ threshold yielding $8.0875\text{ Hz}$).

### 4. Table 4 Deliverables
| Frequency $f$ (Hz) | Gain $|H|$ | Gain (dB) | Phase $\angle H$ (deg) | Geometric / Physical Role |
|---|---|---|---|---|
| $0$ (DC) | $1.000000$ | $0.00\text{ dB}$ | $0.00^\circ$ | Normalized unit gain via $b_0 = 0.956545$ |
| $5$ | $0.999799$ | $-0.00\text{ dB}$ | $-0.97^\circ$ | Low-frequency ECG baseline preservation |
| $12$ | $0.998744$ | $-0.01\text{ dB}$ | $-2.44^\circ$ | Cardiac diagnostic band with negligible loss |
| $45$ | $0.779090$ | $-2.17\text{ dB}$ | $-37.05^\circ$ | Approaching notch; phase lag introduced |
| $50$ ($f_0$) | $0.000000$ | $-\infty\text{ dB}$ | Undefined / step | Exact transmission zero on unit circle |
| $55$ | $0.779219$ | $-2.17\text{ dB}$ | $+41.11^\circ$ | Recovering passband; positive phase lead |
| $250$ (Nyquist) | $1.006158$ | $+0.05\text{ dB}$ | $0.00^\circ$ | High-frequency folding boundary |

---

## IV. Task 4 – Application: Removing 50 Hz Hum

### 1. Steady-State Prediction via Sinusoidal Response Formula (Eq. 9)
For input $x(t) = \sin(10\pi t) + 0.5\sin(24\pi t) + 0.8\cos(100\pi t)$:
- At $5\text{ Hz}$: $|H(5)| = 0.999799$, $\angle H(5) = -0.9699^\circ = -0.016928\text{ rad}$
- At $12\text{ Hz}$: $|H(12)| = 0.998744$, $\angle H(12) = -2.4397^\circ = -0.042581\text{ rad}$
- At $50\text{ Hz}$: $|H(50)| = 0.000000$ (complete suppression)

The analytical steady-state output is:
$$y_{\mathrm{ss}}(t) = 0.999799 \sin(10\pi t - 0.016928) + 0.499372 \sin(24\pi t - 0.042581)$$

### 2. Error Breakdown and SNR Decomposition (Why SNR = 32.3 dB)
Even though the 50 Hz hum is completely attenuated by $> 130\text{ dB}$, the SNR of $y[n]$ relative to clean $s[n]$ is $32.30\text{ dB}$. Decomposing the discrepancy reveals:
1. **Phase-only error ($|H| = 1$, actual phase shifts):**
   $$\mathrm{SNR}_{\mathrm{phase}} = \mathbf{32.29\text{ dB}}$$
   This accounts for **$99.94\%$** of the total error energy between the output and clean reference!
2. **Amplitude-only error ($\angle H = 0$, actual gains):**
   $$\mathrm{SNR}_{\mathrm{amp}} = \mathbf{64.59\text{ dB}}$$
   This accounts for only **$0.06\%$** of the error energy.
**Conclusion:** The residual discrepancy between filter output and clean ECG signal is almost purely a tiny uniform time delay (phase shift), while amplitude attenuation is completely negligible.

### 3. Hum Attenuation vs Model Agreement
- **Pure hum filtering:** Passing ONLY the hum $0.8\cos(100\pi t)$ through the notch gives:
  $$\mathrm{RMS}_{\mathrm{before}} = 0.5657, \quad \mathrm{RMS}_{\mathrm{after}} = \mathbf{1.75 \times 10^{-7}} \implies \text{Attenuation} = \mathbf{130.19\text{ dB}}$$
- **Model agreement (filter output vs Eq. 9):**
  $$\mathrm{RMS}_{\mathrm{pred\_diff}} = \mathbf{1.84 \times 10^{-7}} \implies \text{Agreement} = \mathbf{129.77\text{ dB}}$$

### 4. Table 5 Deliverables
| Metric / Quantity | Value | Notes & Analysis |
|---|---|---|
| SNR before filtering ($t \ge 0.5\text{ s}$) | $2.91\text{ dB}$ | Heavy contamination by $0.8\cos(100\pi t)$ interference |
| SNR after filtering ($t \ge 0.5\text{ s}$) | $32.30\text{ dB}$ | Major $+29.39\text{ dB}$ SNR improvement |
| Hum RMS before filtering | $0.5657$ | Theoretical RMS: $0.8 / \sqrt{2} \approx 0.565685$ |
| Hum RMS after filtering | $1.75 \times 10^{-7}$ | Pure hum passed through notch (attenuation: $130.19\text{ dB}$) |
| Output vs Eq. (9) residual RMS | $1.84 \times 10^{-7}$ | Difference between output and steady-state model ($129.77\text{ dB}$) |
| Transient duration ($r^n = 1\%$) | $90\text{ samples}$ ($0.180\text{ s}$) | Analytical solution: $n = \ln(0.01)/\ln(0.95) \approx 89.78$ samples |
| Transient envelope at $t = 0.5\text{ s}$ | $2.697 \times 10^{-6}$ | $r^{250} = 0.95^{250} \approx 2.6974 \times 10^{-6} \ll 1\%$ |

---

## V. Review Questions

### Question 1
**For $H(z) = \frac{1 - z^{-1}}{1 - 0.5 z^{-1}}$, compute the gain at DC ($z = 1$) and at $f_s/2$ ($z = -1$). What kind of filter is it?**

**Answer:**
- At DC ($z = 1$, $\omega = 0$): $H(1) = \frac{1 - 1}{1 - 0.5} = \frac{0}{0.5} = \mathbf{0}$.
- At Nyquist ($z = -1$, $\omega = \pi$): $H(-1) = \frac{1 - (-1)}{1 - 0.5(-1)} = \frac{2}{1.5} = \mathbf{4/3} \approx 1.3333$.
- **Classification:** It completely eliminates DC components and amplifies high frequencies up to $4/3$, making it a **first-order discrete-time High-Pass Filter (HPF)**.

### Question 2
**Derive by hand the range of $K$ for which the feedback loop of Task 2 is stable. At each end of the range, where do the closed-loop poles cross the unit circle and how does the output behave?**

**Answer:**
- **Derivation:** Characteristic polynomial $1 - 0.6 z^{-1} + 0.05(1 + K) z^{-2} = 0$. Using Eq. (6) stability triangle criteria: $|a_2| < 1 \implies -21 < K < 19$; $|a_1| < 1 + a_2 \implies K > -9$. Intersection yields **$-9 < K < 19$**.
- **At lower boundary ($K = -9$):** Real pole crosses unit circle at $z = +1$. Step response exhibits monotonic unbounded DC divergence (linear ramp $y[n] \propto n$).
- **At upper boundary ($K = 19$):** Complex conjugate poles cross unit circle at $p_{1,2} = 1.0 e^{\pm j 72.54^\circ}$. Output exhibits sustained constant-amplitude oscillations at $f \approx 100.75\text{ Hz}$.

### Question 3
**What happens to the notch filter of Task 3 if the pole radius is increased from $0.95$ to $0.99$? Discuss the trade-off.**

**Answer:**
- **Frequency domain:** Bandwidth shrinks by a factor of 5 ($\Delta f_{-3\mathrm{dB}} \approx \frac{0.01}{\pi} \times 500 \approx 1.59\text{ Hz}$ vs $7.96\text{ Hz}$). Notch becomes 5 times sharper, substantially reducing passband distortion near 50 Hz.
- **Time domain:** Transient decay to $1\%$ lengthens from $90\text{ samples}$ ($0.180\text{ s}$) to $458\text{ samples}$ ($0.916\text{ s}$). Startup ringing lasts 5 times longer.
- **Trade-off:** Sharper frequency selectivity and higher passband fidelity require significantly longer data acquisition delay and increase vulnerability to coefficient quantization in fixed-point processors.

### Question 4
**The power-line frequency drifts to $51\text{ Hz}$ while the notch stays at $50\text{ Hz}$ ($r = 0.95$). How much of the hum remains? What would you do in practice?**

**Answer:**
- **Residual hum:** At $51\text{ Hz}$, $|H(e^{j\omega_{51}})| = 0.239343$ ($-12.42\text{ dB}$). Instead of an infinite null, the filter attenuates the interference by only 12.42 dB. Consequently, **$23.93\%$ of the hum amplitude ($5.73\%$ of hum power)** leaks through into the output.
- **Practical solutions:**
  1. *Adaptive Notch Filter (ANF):* Deploy an LMS adaptive notch filter that dynamically tracks the mains frequency.
  2. *Software PLL Tracking:* Continuously estimate grid frequency via a PLL and recompute filter coefficients.
  3. *Wider notch:* Lowering $r$ to $0.90$ broadens the notch ($\Delta f \approx 15.9\text{ Hz}$), giving $|H(51)| = 0.1213$ ($-18.32\text{ dB}$, power $1.47\%$). This provides $\sim 5.9\text{ dB}$ more attenuation for a 1 Hz drift, though it still does not provide an infinite null.

### Question 5
**The notch slightly changes the phase of the $5\text{ Hz}$ and $12\text{ Hz}$ components (Task 4). Why does this happen, and how could the phase distortion be removed when the signal is processed offline (e.g. a recorded ECG)?**

**Answer:**
- **Origin of phase shift:** Causal IIR filters with non-linear phase introduce a frequency-dependent group delay $\tau_g(\omega) = -d\angle H/d\omega$. For this notch filter, group delays at 5 Hz and 12 Hz are $\tau_g(5) \approx 0.275\text{ samples}$ ($0.55\text{ ms}$) and $\tau_g(12) \approx 0.315\text{ samples}$ ($0.63\text{ ms}$). The delay difference is only $0.04\text{ samples}$ ($0.08\text{ ms}$), meaning waveform dispersion is negligible and the filter imparts an essentially uniform tiny delay.
- **Offline zero-phase filtering (`filtfilt`):** Forward-backward filtering yields an overall transfer function $H_{\mathrm{total}}(e^{j\omega}) = |H(e^{j\omega})|^2$. Because $|H(e^{j\omega})|^2$ is strictly real and non-negative ($|H|^2 \ge 0$, vanishing at the notch frequency $\omega_0$), the phase response is identically zero for all frequencies ($\angle H_{\mathrm{total}} \equiv 0^\circ, \tau_g \equiv 0$). This completely eliminates all phase distortion and group delay while doubling the notch attenuation depth in decibels.
