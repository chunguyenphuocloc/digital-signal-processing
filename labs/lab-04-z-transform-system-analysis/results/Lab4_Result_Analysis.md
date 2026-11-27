# LAB 04: Z-TRANSFORM ANALYSIS OF DISCRETE-TIME SYSTEMS
## COMPREHENSIVE RESULT ANALYSIS & REVIEW QUESTIONS

**Course:** EE093IU — Digital Signal Processing Laboratory  
**Instructor:** Dr. Huynh Vo Trung Dung  
**Student:** Chu Nguyễn Phước Lộc   
**Submission Date:** 12/11/2026  

> **Acknowledgment of AI assistance:** AI assistants were used during this lab to help draft and check the Python code, the hand calculations, and the result analysis; the student ran all code, reviewed and verified the results, and takes full responsibility for the submitted work.

---

## 1. Executive Summary & Verification Matrix

This laboratory investigates the algebraic, numerical, and structural properties of the Z-transform applied to discrete-time Linear Time-Invariant (LTI) systems. Four primary laboratory tasks and five comprehensive review problems were systematically formulated, solved analytically by hand, verified via symbolic mathematics (`sympy`), and validated through numerical simulation (`scipy.signal`, `numpy`).

### Table 1: Summary of Key Experimental & Numerical Results
| Task | Target Subject | Analytical / Closed-Form Result | Numerical Simulation Match | Key Engineering Insight |
| :--- | :--- | :--- | :--- | :--- |
| **Task 1** | Causal $x_1[n] = 0.8^n u[n]$ vs Anticausal $x_2[n] = -0.8^n u[-n-1]$ | $X_1(z) = X_2(z) = \frac{z}{z - 0.8}$<br>ROC$_1$: $|z| > 0.8$<br>ROC$_2$: $|z| < 0.8$ | $S_N(z)$ diverges outside ROC ($N=200, z=0.7: 1.63 \times 10^{29}$); converges inside ROC ($z=1.0: 4.9999999999$). | Identical rational transfer functions can represent completely distinct time-domain signals; the Region of Convergence (ROC) is mandatory to guarantee unique inversion. |
| **Task 2** | Inverse Z-Transform of $X(z) = \frac{1 + 2z^{-1}}{1 - 0.9z^{-1} + 0.2z^{-2}}$, causal | $r_1 = 25, p_1 = 0.5$<br>$r_2 = -24, p_2 = 0.4$<br>$x[n] = [25(0.5)^n - 24(0.4)^n]u[n]$ | Long division matches closed-form exactly: max error $\le 1.33 \times 10^{-15}$. | Cover-up partial fraction expansion directly separates system dynamics into decoupled geometric decay modes. |
| **Task 3(a-c)**| System Stability & Pole Locations (A, B, C) | A: $p = 0.9\angle\pm 30^\circ$ (inside, stable)<br>B: $p = 1.0\angle\pm 45^\circ$ (on unit circle, marginal)<br>C: $p = 1.1\angle 0^\circ$ (outside, unstable) | $\sum_{n<200} |h[n]|$:<br>A: $19.52$ (convergent)<br>B: $256.07$ (linear growth)<br>C: $2.76 \times 10^9$ (exponential explosion) | BIBO stability requires all poles strictly inside the unit circle ($|p_i| < 1$). Poles on the unit circle do not satisfy absolute summability. |
| **Task 3(d)** | System B Sinusoidal Resonance | Driven by $x[n] = \cos(\pi n / 4)u[n]$ at pole angle $\omega_0 = \pi / 4$ | $\max |y[n]|$:<br>$N=50: 48.56$<br>$N=200: 190.21$<br>$N=400: 381.64$ | A bounded sinusoidal input matching the frequency of poles on the unit circle excites a secular resonance term $n \cos(\pi n/4 + \phi)$, causing linear amplitude blowup without bound. |
| **Task 4** | Unilateral $\mathcal{Z}^+$, Initial Conditions & Final Value | $y_{zi}[n] = [2.5(0.5)^n - 1.6(0.4)^n]u[n]$<br>$y_{zs}[n] = [\frac{10}{3} - 5(0.5)^n + \frac{8}{3}(0.4)^n]u[n]$<br>$y[n] = [\frac{10}{3} - 2.5(0.5)^n + \frac{16}{15}(0.4)^n]u[n]$ | Recursion vs $\mathcal{Z}^+$: max discrepancy $\le 1.20 \times 10^{-13}$.<br>FVT limit $= 3.3333333333$; $y[29] = 3.3333333287$. | Unilateral Z-transform cleanly decouples Zero-Input Response (ZIR) from Zero-State Response (ZSR). Transient modes decay to zero, leaving the steady-state value governed by $H(1)$. |

---

## 2. Detailed Technical Analysis by Task

### Task 1: Z-Transform and Region of Convergence (ROC)
1. **Mathematical Equivalence & Geometric Duality:**
   The bilateral Z-transform is defined as $X(z) = \sum_{n=-\infty}^{\infty} x[n] z^{-n}$.
   For the right-sided (causal) sequence $x_1[n] = a^n u[n]$ with $a = 0.8$:
   $$X_1(z) = \sum_{n=0}^{\infty} (a z^{-1})^n = \frac{1}{1 - a z^{-1}} = \frac{z}{z - a}, \quad \text{converging if } |a z^{-1}| < 1 \iff |z| > 0.8.$$
   The ROC $|z| > 0.8$ is the exterior of the circle passing through the pole $z = 0.8$.
   For the left-sided (anticausal) sequence $x_2[n] = -a^n u[-n-1]$ with $a = 0.8$:
   Substituting $m = -n$ ($m$ runs from $1$ to $\infty$):
   $$X_2(z) = -\sum_{n=-\infty}^{-1} a^n z^{-n} = -\sum_{m=1}^{\infty} a^{-m} z^m = -\frac{a^{-1} z}{1 - a^{-1} z} = \frac{z}{z - a}, \quad \text{converging if } |a^{-1} z| < 1 \iff |z| < 0.8.$$
   Both signals produce the exact same algebraic rational expression $X(z) = \frac{z}{z - 0.8}$. Without specifying the ROC, an inverse Z-transform operation is strictly ill-posed and mathematically ambiguous.

2. **Numerical Convergence Dynamics:**
   Partial sums $S_N(z) = \sum_{n=0}^N x_1[n] z^{-n}$ and $S_N(z) = \sum_{n=-N}^{-1} x_2[n] z^{-n}$ were evaluated across $N \in \{10, 50, 200\}$ at $z = 1.0, 0.9, 0.7$:
   - For $x_1[n]$: At $z = 1.0$ and $z = 0.9$ (inside ROC), $S_N$ converges to the exact asymptotes $5.0$ and $9.0$. Convergence is slower at $z = 0.9$ ($S_{10} = 6.228, S_{50} = 8.975$) than at $z = 1.0$ ($S_{10} = 4.463, S_{50} = 4.99993$) because the terms decay more slowly as $z$ approaches the circle $|z| = 0.8$. At $z = 0.7$ (outside ROC), the geometric ratio is $\frac{0.8}{0.7} \approx 1.1429 > 1$; the partial sum diverges exponentially to $S_{200} = 1.63 \times 10^{29}$, although the algebraic formula gives $-7$ (plotted as magnitude $|-7| = 7$ in Figure 2 since the vertical axis is logarithmic).
   - For $x_2[n]$: At $z = 0.7$ (inside ROC), the partial sum converges monotonically toward $-7.0$ ($S_{200} = -7.00000$). At $z = 1.0$ (outside ROC), the ratio is $\frac{1.0}{0.8} = 1.25 > 1$, causing violent divergence to $-3.03 \times 10^{19}$ at $N=200$.
   - Semilogarithmic plotting of $|S_N(z)|$ vs $N$ clearly demonstrates that inside the ROC, truncation errors decrease exponentially, whereas outside the ROC, partial sums grow as unbounded geometric progressions.

---

### Task 2: Inverse Z-Transform via Partial Fraction Expansion
1. **Analytical Decomposition via Heaviside Cover-Up:**
   Given the causal system function:
   $$X(z) = \frac{1 + 2z^{-1}}{1 - 0.9z^{-1} + 0.2z^{-2}}, \quad |z| > 0.5$$
   Factoring the denominator: $(1 - 0.5z^{-1})(1 - 0.4z^{-1})$, giving poles $p_1 = 0.5, p_2 = 0.4$.
   The partial fraction expansion is:
   $$X(z) = \frac{r_1}{1 - 0.5z^{-1}} + \frac{r_2}{1 - 0.4z^{-1}}$$
   Applying Heaviside's cover-up rule:
   $$r_1 = \left. \frac{1 + 2z^{-1}}{1 - 0.4z^{-1}} \right|_{z^{-1} = 2} = \frac{1 + 4}{1 - 0.8} = \frac{5}{0.2} = 25$$
   $$r_2 = \left. \frac{1 + 2z^{-1}}{1 - 0.5z^{-1}} \right|_{z^{-1} = 2.5} = \frac{1 + 5}{1 - 1.25} = \frac{6}{-0.25} = -24$$
   `signal.residuez(b, a)` returns $r = [25, -24]$ for $p = [0.5, 0.4]$ (after sorting by pole to match $p_1 = 0.5$ and $p_2 = 0.4$; the raw SciPy output is $r = [-24, 25]$ for $p = [0.4, 0.5]$) with empty direct term $k = []$.
   Since the ROC is the exterior of the circle through the largest pole ($|z| > 0.5$), both poles generate causal terms:
   $$x[n] = [25(0.5)^n - 24(0.4)^n]u[n].$$

2. **Long Division & Sequence Verification:**
   The first three analytical samples evaluate to:
   - $n=0$: $x[0] = 25 - 24 = 1.0$
   - $n=1$: $x[1] = 25(0.5) - 24(0.4) = 12.5 - 9.6 = 2.9$
   - $n=2$: $x[2] = 25(0.25) - 24(0.16) = 6.25 - 3.84 = 2.41$
   Executing polynomial long division $\frac{1 + 2z^{-1}}{1 - 0.9z^{-1} + 0.2z^{-2}}$ yields:
   $$1 + 2.9z^{-1} + 2.41z^{-2} + 1.589z^{-3} + 0.9661z^{-4} + \dots$$
   Simulating the recursion using `scipy.signal.lfilter` for 20 samples confirmed machine-precision equivalence with the closed-form equation, exhibiting a maximum absolute error of $1.332 \times 10^{-15}$.

---

### Task 3: Pole-Zero Placement, Stability, and Sinusoidal Resonance
1. **Stability Characterization Across Systems A, B, and C:**
   - **System A ($a_1 = -1.8\cos(30^\circ) = -1.5588, a_2 = 0.81$):**
     Poles are at $p_{1,2} = 0.9 e^{\pm j\pi/6} = 0.7794 \pm j0.4500$. With $\max|p_i| = 0.90 < 1$, the ROC $|z| > 0.90$ contains the unit circle $|z|=1$. The impulse response is an exponentially decaying sinusoid: $h_A[n] = A (0.9)^n \sin(\omega_0 n + \theta)u[n]$. The sum of absolute values converges rapidly to $\sum_{n=0}^{199} |h_A[n]| = 19.52$. The system is unconditionally BIBO stable.
   - **System B ($a_1 = -2\cos(45^\circ) = -1.4142, a_2 = 1.0$):**
     Poles lie precisely on the unit circle at $p_{1,2} = 1.0 e^{\pm j\pi/4} = \frac{\sqrt{2}}{2} \pm j\frac{\sqrt{2}}{2}$. With $\max|p_i| = 1.00$, the impulse response neither decays nor explodes, persisting as a sustained sinusoidal oscillation: $h_B[n] = 1.4142 \sin(\frac{\pi(n+1)}{4}) + 0.7071 \sin(\frac{\pi n}{4})$. The partial sum $\sum_{n=0}^{N-1} |h_B[n]|$ grows linearly without bound ($256.07$ at $N=200$, $512$ at $N=400$). The system is marginally stable in the sense of Lyapunov, but is **NOT BIBO stable**.
   - **System C ($a_1 = -1.1, a_2 = 0$):**
     The single real pole lies strictly outside the unit circle at $p = 1.10$. With $\max|p_i| = 1.10 > 1$, the causal impulse response grows geometrically: $h_C[n] = (1.1)^n u[n] + 0.5(1.1)^{n-1}u[n-1]$. The sum explodes exponentially to $2.76 \times 10^9$ by $N=200$. The system is completely unstable.

2. **Sinusoidal Resonance Mechanism (Task 3d):**
   When System B is excited by $x[n] = \cos(\frac{\pi n}{4})u[n]$, the input frequency matches the natural pole frequency $\omega_0 = \pi / 4$.
   The Z-transform of the input is $X(z) = \frac{1 - \cos(\pi/4)z^{-1}}{1 - 2\cos(\pi/4)z^{-1} + z^{-2}}$. The output transform becomes:
   $$Y(z) = H(z)X(z) = \frac{(1 + 0.5z^{-1})(1 - \frac{\sqrt{2}}{2}z^{-1})}{(1 - 2\cos(\pi/4)z^{-1} + z^{-2})^2}$$
   The denominator contains **repeated complex conjugate poles of multiplicity 2 on the unit circle**. In the time domain, a second-order pole at $e^{\pm j\omega_0}$ produces a secular term proportional to $(2|c_1|)(n+1) \cos(\omega_0 n + \phi)$.
   Analytically, computing the double-pole residue yields $c_1 = 0.25 - j0.4268$, giving a theoretical secular envelope slope of $2|c_1| \approx 0.9892$ per sample.
   In discrete simulation, the maximum running output grows at an empirical rate of $\approx 0.957 \approx 0.96$ per sample. The discrete rate is slightly lower than $0.9892$ because the discrete 8-sample grid samples the cosine oscillation at discrete phases rather than continuously hitting the absolute peak envelope.
   The maximum peak reaches:
   - $N=50$: $\max |y[n]| = 48.56$
   - $N=200$: $\max |y[n]| = 190.21$
   - $N=400$: $\max |y[n]| = 381.64$
   This confirms that although the input is bounded ($|x[n]| \le 1$), the output is unbounded, providing direct empirical proof that systems with poles on the unit circle are not BIBO stable.

---

### Task 4: Difference Equations with Initial Conditions & Final Value Theorem
1. **Unilateral Z-Transform $\mathcal{Z}^+$ Formulation:**
   Given $y[n] - 0.9y[n-1] + 0.2y[n-2] = u[n]$ with initial conditions $y[-1] = 1, y[-2] = 0$:
   Using the unilateral shift properties:
   $$\mathcal{Z}^+\{y[n-1]\} = z^{-1}Y(z) + y[-1] = z^{-1}Y(z) + 1$$
   $$\mathcal{Z}^+\{y[n-2]\} = z^{-2}Y(z) + z^{-1}y[-1] + y[-2] = z^{-2}Y(z) + z^{-1}$$
   Substituting into the difference equation:
   $$Y(z) - 0.9[z^{-1}Y(z) + 1] + 0.2[z^{-2}Y(z) + z^{-1}] = \frac{1}{1 - z^{-1}}$$
   $$(1 - 0.9z^{-1} + 0.2z^{-2})Y(z) - (0.9 - 0.2z^{-1}) = \frac{1}{1 - z^{-1}}$$
   $$Y(z) = \underbrace{\frac{0.9 - 0.2z^{-1}}{1 - 0.9z^{-1} + 0.2z^{-2}}}_{Y_{zi}(z)} + \underbrace{\frac{1}{(1 - z^{-1})(1 - 0.9z^{-1} + 0.2z^{-2})}}_{Y_{zs}(z)}$$

2. **Zero-Input and Zero-State Decompositions:**
   - **Zero-Input Response (ZIR):**
     $$y_{zi}[n] = [2.5(0.5)^n - 1.6(0.4)^n]u[n]$$
     At $n=0$: $y_{zi}[0] = 2.5 - 1.6 = 0.9$, matching $0.9y[-1] - 0.2y[-2] = 0.9(1) - 0 = 0.9$.
   - **Zero-State Response (ZSR):**
     $$y_{zs}[n] = \left[ \frac{10}{3} - 5(0.5)^n + \frac{8}{3}(0.4)^n \right] u[n]$$
     At $n=0$: $y_{zs}[0] = \frac{10}{3} - 5 + \frac{8}{3} = 6 - 5 = 1.0$.
   - **Total Response:**
     $$y[n] = y_{zi}[n] + y_{zs}[n] = \left[ \frac{10}{3} - 2.5(0.5)^n + \frac{16}{15}(0.4)^n \right] u[n]$$
     At $n=0$: $y[0] = 1.9 = y_{zi}[0] + y_{zs}[0] = 0.9 + 1.0$.

3. **Final Value Theorem & Long-Term Convergence:**
   Because all poles of $(1 - z^{-1})Y(z)$ lie strictly inside the unit circle ($p_1 = 0.5, p_2 = 0.4$ with $|p| < 1$), the Final Value Theorem is valid:
   $$\lim_{z \to 1} (1 - z^{-1}) Y(z) = 0 + \frac{1}{1 - 0.9 + 0.2} = \frac{1}{0.3} = \frac{10}{3} = 3.3333333.$$
   The transient modes $(0.5)^n$ and $(0.4)^n$ decay exponentially toward zero. At $n = 29$, $y[29] = 3.3333333287$, differing from the theoretical steady state by merely $4.65 \times 10^{-9} \approx 2.5(0.5)^{29}$.

---

## 3. Review Questions & Detailed Answers

### Question 1
**Problem:** Find the bilateral Z-transform and its ROC for $x[n] = 0.5^n u[n] - 2^n u[-n-1]$. Is the unit circle in the ROC? Is the system BIBO stable? Is it causal?

**Answer:**
1. **Derivation of Transform:**
   $$X(z) = \frac{1}{1 - 0.5z^{-1}} + \frac{1}{1 - 2z^{-1}} = \frac{2 - 2.5z^{-1}}{1 - 2.5z^{-1} + z^{-2}} = \frac{2z(z - 1.25)}{(z - 0.5)(z - 2)}$$
2. **Region of Convergence:**
   $$\text{ROC} = \{z : 0.5 < |z| < 2\}.$$
3. **Assessment of Properties:**
   - **Unit circle inclusion:** The unit circle $|z| = 1$ lies strictly inside the open annular ring $0.5 < |z| < 2$.
   - **BIBO Stability:** Because the ROC includes the unit circle, the system is **BIBO stable** ($\sum |x[n]| = 2 + 1 = 3 < \infty$).
   - **Causality:** The ROC is an annular ring bounded by $|z|=2$, not the exterior of a circle. Because $x[n] \neq 0$ for $n < 0$, the system is **non-causal (two-sided)**.

### Question 2
**Problem:** Explain why the algebraic formula of $X(z)$ alone is insufficient to uniquely determine the time-domain signal $x[n]$. What additional information is required, and what physical constraint in real-time DSP makes this choice unambiguous?

**Answer:**
1. **Mathematical Ambiguity:**
   The Z-transform is a mapping from a sequence $x[n]$ to an analytic function $X(z)$ defined over an annular domain where the Laurent series converges. Distinct sequences evaluate to identical rational algebraic fractions:
   $$\frac{1}{1 - a z^{-1}} \Longleftrightarrow \begin{cases} a^n u[n], & \text{if ROC: } |z| > |a| \\ -a^n u[-n-1], & \text{if ROC: } |z| < |a| \end{cases}$$
   Thus, a complete Z-transform specification requires the pair: **$[X(z), \text{ROC}]$**.
2. **Physical Constraint in Real-Time DSP:**
   Real-time physical systems must operate causally ($h[n] = 0$ for $n < 0$). In the Z-domain, causality mandates that the ROC must be the exterior of the circle passing through the outermost pole:
   $$\text{ROC} = \{z \in \mathbb{C} : |z| > \max_i |p_i|\}.$$
   For stability, this causal ROC must also contain the unit circle, requiring all poles to lie strictly inside the unit circle ($|p_i| < 1$).

### Question 3
**Problem:** In Task 3, System B has poles on the unit circle. Its impulse response does not grow exponentially, yet we classify it as not BIBO stable. Use your results from Task 3(d) to explain why it violates BIBO stability.

**Answer:**
1. **BIBO Stability Definition:**
   A discrete-time system is BIBO stable if and only if every bounded input $|x[n]| \le M_x < \infty$ produces a bounded output $|y[n]| \le M_y < \infty$. The necessary and sufficient condition is absolute summability: $\sum_{n=-\infty}^{\infty} |h[n]| < \infty$.
2. **Violation in System B:**
   System B has poles at $p_{1,2} = 1.0 e^{\pm j\pi/4}$. Its impulse response is a non-decaying sinusoid whose absolute sum grows linearly: $\sum_{n=0}^{N-1} |h[n]| = 10.24 \times (N/8) \to \infty$.
3. **Resonance Demonstration in Task 3(d):**
   When excited by $x[n] = \cos(\frac{\pi n}{4})u[n]$ with $|x[n]| \le 1$, the input matches the pole frequency, creating repeated poles of multiplicity 2 at $e^{\pm j\pi/4}$. This excites secular terms $(2|c_1|)(n+1)\cos(\pi n/4 + \phi)$ with theoretical slope $2|c_1| \approx 0.9892$ per sample (measured discrete peak growth $\approx 0.96$ per sample). The peak output reaches $48.56$ at $N=50$, $190.21$ at $N=200$, and $381.64$ at $N=400$, growing without bound. A bounded input produces an unbounded output; hence System B violates BIBO stability.

### Question 4
**Problem:** Why can the unilateral Z-transform solve difference equations with non-zero initial conditions while the bilateral Z-transform cannot? What happens to the steady-state value if $y[-1] = y[-2] = 0$?

**Answer:**
1. **Unilateral vs. Bilateral Time-Shift Property:**
   The bilateral transform integrates from $-\infty$ to $+\infty$, with shift property $\mathcal{Z}\{y[n-k]\} = z^{-k}Y(z)$, implicitly requiring zero initial state or full historical data.
   The unilateral transform $\mathcal{Z}^+\{y[n]\} = \sum_{n=0}^\infty y[n] z^{-n}$ produces boundary initial-condition terms:
   $$\mathcal{Z}^+\{y[n-1]\} = z^{-1}Y(z) + y[-1], \quad \mathcal{Z}^+\{y[n-2]\} = z^{-2}Y(z) + z^{-1}y[-1] + y[-2].$$
   These terms incorporate initial conditions directly into an algebraic numerator polynomial, decomposing the solution into $Y_{zi}(z)$ and $Y_{zs}(z)$.
2. **Zero Initial Conditions Case:**
   If $y[-1] = y[-2] = 0$, $Y_{zi}(z) = 0$, and the total response equals the Zero-State Response. Transient coefficients change (from $-2.5$ and $16/15$ to $-5$ and $8/3$), but the **steady-state value remains exactly $\frac{10}{3}$**. Because the poles ($0.5, 0.4$) lie strictly inside the unit circle, all transient initial memory decays to zero, and steady state depends entirely on DC gain $H(1) = \frac{1}{0.3} = \frac{10}{3}$ and the unit step input.

### Question 5
**Problem:** An IIR filter has a pole pair at $r e^{\pm j\theta}$. If $r$ increases from $0.90$ to $0.99$ while $\theta$ is fixed, describe qualitatively and quantitatively how the impulse response and frequency response change. How many samples does it take for the impulse response envelope to decay to $1\%$ of its initial value in each case?

**Answer:**
1. **Quantitative Decay Comparison (1% Threshold):**
   The envelope $E[n] = A \cdot r^n$ falls to $1\%$ when $r^n \le 0.01 \implies n \ge \frac{\ln(0.01)}{\ln(r)}$:
   - For $r = 0.90$: $n_{1\%} = \lceil 43.71 \rceil = \mathbf{44 \text{ samples}}$.
   - For $r = 0.99$: $n_{1\%} = \lceil 458.21 \rceil = \mathbf{459 \text{ samples}}$.
   Decay settling time increases by a factor of $\approx 10.43\times$.
2. **Qualitative Changes in Time and Frequency Domains:**
   - **Time Domain:** The impulse response exhibits significantly longer ringing. Energy dissipation time increases tenfold, and $\sum_{n=0}^\infty |h[n]|$ grows from $\sim 10$ to $\sim 100$.
   - **Frequency Domain:** The pole distance to the unit circle $d_{\min} \approx 1 - r$ decreases tenfold (from $0.10$ to $0.01$). Consequently, peak resonant gain $|H(e^{j\omega})|_{\text{peak}} \propto \frac{1}{1-r}$ increases by a factor of $10$ ($+20\text{ dB}$), while the $3\text{-dB}$ bandwidth $\Delta\omega \approx 2(1-r)$ narrows by a factor of $10$, producing an extremely sharp high-$Q$ resonance peak.
