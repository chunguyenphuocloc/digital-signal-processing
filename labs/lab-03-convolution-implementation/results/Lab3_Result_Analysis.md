# EE093IU – Lab 3: Result Analysis and Review Questions
- **Full name:** Chu Nguyen Phuoc Loc
- **Date Submitted:** 29/10/2026

> **Acknowledgment of AI assistance:** AI assistants were used during this lab to help check the Python implementations, verify numerical calculations, and refine the English wording of the result analysis. All code, simulations, figures, and conclusions were executed, reviewed, and verified by the student, who takes full responsibility for the submitted work.

---

## Task 1 – Direct (Software) Convolution

**Hand calculation (flip-and-slide method).** For $x[n] = [1, 2, 3, 1]$ ($L_x = 4$) and $h[n] = [1, -1, 2]$ ($L_h = 3$), evaluating $y[n] = \sum_k x[k]h[n - k]$ sample by sample gives:

| $n$ | Flip-and-slide sum $\sum_k x[k]h[n - k]$ | $y[n]$ |
| :---: | :---: | :---: |
| 0 | $1 \cdot 1$ | 1 |
| 1 | $1 \cdot (-1) + 2 \cdot 1$ | 1 |
| 2 | $1 \cdot 2 + 2 \cdot (-1) + 3 \cdot 1$ | 3 |
| 3 | $2 \cdot 2 + 3 \cdot (-1) + 1 \cdot 1$ | 2 |
| 4 | $3 \cdot 2 + 1 \cdot (-1)$ | 5 |
| 5 | $1 \cdot 2$ | 2 |

Hence $y[n] = [1, 1, 3, 2, 5, 2]$. The output of `conv_direct` matches both the hand calculation and `np.convolve` exactly, and its length is $L_y = L_x + L_h - 1 = 4 + 3 - 1 = 6$, confirming Eq. (2). For random sequences of lengths 200 and 31, the maximum absolute difference between `conv_direct` and `np.convolve` is $5.33 \times 10^{-15}$, and the maximum difference between $x * h$ and $h * x$ is also $5.33 \times 10^{-15}$. Both differences are at double-precision machine epsilon, which verifies the nested-loop implementation and the commutativity property of Eq. (1). In Figure 2, the output sequence is longer than either input because the flipped impulse response first overlaps $x[k]$ at $n = 0$ and stops overlapping after $n = L_x + L_h - 2 = 5$, producing six non-zero samples at the cost of $L_x L_h = 12$ MAC operations.

---

## Task 2 – Real-Time FIR Filter with a Circular Buffer

`fir_stream` processes the input one sample at a time using a circular buffer of $M = 15$ words. Each arriving sample overwrites the oldest entry at `buf[p]` and the pointer advances as $p \leftarrow (p + 1) \bmod M$ (Eq. 4), avoiding $M - 1$ memory shifts per sample. The output matches `np.convolve(x, h)[:N]` with a maximum difference of $2.22 \times 10^{-16}$, and the MAC counter records 15 MACs per sample and $15 \times 500 = 7500$ MACs in total, confirming $N \cdot M$.

The symmetric 15-point moving-average filter has a constant group delay of $(M - 1)/2 = 7$ samples, corresponding to 14.0 ms at $f_s = 500\text{ Hz}$. During the first $M - 1 = 14$ samples (0 to 28 ms, shaded in Figure 3), the circular buffer still contains initial zeros, producing a start-up transient before steady state is reached. Skipping these 14 transient samples and advancing the output by 7 samples aligns it with the clean reference $s[n]$.

Computed over all 500 samples, the input SNR is 9.52 dB (and 9.52 dB over $n \ge 14$), whereas the delay-compensated steady-state output ($n \ge 14$) achieves an SNR of 19.30 dB — an improvement of 9.79 dB. For ideal white noise, averaging 15 uncorrelated samples reduces noise power by $10\log_{10}(15) = 11.76\text{ dB}$. On this finite 500-sample record, the measured noise power drops by 10.8 dB (about 1 dB below the asymptotic value), and a further ~1 dB is lost because the moving-average frequency response attenuates the 5 Hz sinusoid by 3.6 % ($|H(5\text{ Hz})| = 0.9636$). Without delay compensation, the phase lag between $y[n]$ and $s[n]$ creates a large waveform mismatch and reduces the apparent SNR to 7.68 dB, lower than the noisy input itself.

---

## Task 3 – Fixed-Point (Q15) Implementation and Overflow

**Moving average in Q15.** The ideal tap weight $2^{15}/15 = 2184.53$ rounds to $h_q[k] = 2185$ for all 15 taps, giving a DC gain of $15 \times 2185 / 2^{15} = 1.000214$ instead of unity. Relative to the floating-point output, the Q15 filter achieves an SNR of 73.39 dB and a maximum absolute error of 4.75 LSB (measured against the unrounded floating-point output scaled by $2^{15}$). Three quantization effects contribute to this discrepancy: the dominant source is coefficient rounding, whose +0.0214 % DC gain error alone produces up to 4.52 LSB near the output peak ($\approx 0.65$); input quantization to Q15 adds only ~0.07 LSB RMS after 15-tap averaging; and rounding the wide Q30 accumulator back to Q15 (Eq. 6) adds at most 0.5 LSB. Because the accumulator has 64-bit precision (simulating a DSP accumulator with guard bits), intermediate additions introduce no error and no overflow occurs.

**Overflow behaviour with $h_2$.** The filter $h_2 = [0.3, 0.5, 0.5, 0.3]$ ($h_{2q} = [9830, 16384, 16384, 9830]$, DC gain 1.599976) amplifies the signal so that the exact output spans $[-1.1845, +1.0644]$, pushing 40 samples (8 samples $\ge +1$ and 32 samples $< -1$) outside the representable Q15 interval $[-1, 1)$ (note that $+1.0$ itself is outside Q15 because the maximum integer is $2^{15} - 1 = 32\,767$, i.e., $1 - 2^{-15}$). With saturation (Eq. 7), out-of-range samples are clipped to $-1$ or $1 - 2^{-15}$, limiting the error to the excess above full scale and yielding an RMS error of 0.0194 (full scale = 1). With two's-complement wraparound (Eq. 8), crossing $\pm 1$ causes a jump of magnitude 2 across the full scale, flipping positive peaks to negative spikes (Figure 4b) and increasing the RMS error to 0.5657 (full scale = 1) — 29.2 times larger, consistent with $\sqrt{40 \times 2^2 / 500} \approx 0.57$.

**Input scaling.** Scaling the input by $1/\sum |h_2[k]| = 1/1.6$ guarantees $|y[n]| \le \max|x| < 1$. As verified in the output, 0 overflows occur: the rounded Q15 integers stay within $[-24\,258, +21\,800]$ ($\max|y| = 0.7403$). Compared with the exact scaled output, the Q15 filter reaches an SNR of 89.23 dB (higher than the 73.39 dB of the moving average because $h_2$ has a negligible 0.0015 % coefficient gain error). The trade-off of preventive scaling is a $20\log_{10}(1.6) = 4.08\text{ dB}$ reduction in signal amplitude against a fixed 1-LSB quantization floor, which sacrifices about $4.08 / 6.02 \approx 0.68\text{ bit}$ of dynamic range.

---

## Task 4 – Fast Convolution: FFT and Overlap-Add

| $L_h$ | Direct (`np.convolve`) (ms) | `conv_fft` (ms) | `overlap_add` (ms) | MACs (direct) |
| :---: | :---: | :---: | :---: | :---: |
| 8 | 0.042 | 0.668 | 0.733 | 160,000 |
| 32 | 0.218 | 0.653 | 0.745 | 640,000 |
| 128 | 0.330 | 0.655 | 0.740 | 2,560,000 |
| 512 | 0.757 | 0.732 | 0.789 | 10,240,000 |
| 2048 | 2.558 | 0.726 | 1.324 | 40,960,000 |

**Verification.** Convolving a 20 000-sample sequence with a 255-tap filter produces $L_y = 20\,000 + 255 - 1 = 20\,254$ samples. `conv_fft` zero-pads both sequences to the next power of two, $N_f = 32\,768$, whereas `overlap_add` ($L = 1024$) splits the input into 20 blocks and uses $N_f = 2048$ per block (since $1024 + 255 - 1 = 1278 \le 2048$). Both fast methods match `np.convolve` to within $3.55 \times 10^{-14}$, which is pure floating-point round-off.

**Circular convolution at $N_f = 4$.** Multiplying the 4-point DFTs of $x = [1, 2, 3, 1]$ and $h = [1, -1, 2]$ without zero padding yields $[6, 3, 3, 2]$ instead of the 6-sample linear convolution $[1, 1, 3, 2, 5, 2]$ from Task 1. Because $N_f = 4 < L_x + L_h - 1 = 6$, circular convolution wraps the tail samples modulo 4 (time-domain aliasing): $y[4] = 5$ folds onto $y[0] = 1$ to give 6, and $y[5] = 2$ folds onto $y[1] = 1$ to give 3, while $y[2] = 3$ and $y[3] = 2$ remain unaffected. Choosing $N_f \ge L_x + L_h - 1$ (Eq. 9) prevents this wrap-around.

**Execution time comparison.** Direct convolution (`np.convolve`) scales linearly with $L_h$, rising from 0.042 ms at $L_h = 8$ to 2.558 ms at $L_h = 2048$ as the MAC count grows from 160 000 to 40 960 000. By contrast, `conv_fft` remains nearly flat at ~0.65–0.73 ms across the entire table because $L_y$ stays between 20 007 and 22 047, so every case uses the same FFT size $N_f = 32\,768$. On this machine, `conv_fft` overtakes `np.convolve` at around $L_h = 512$ (0.732 ms versus 0.757 ms) and is 3.5 times faster at $L_h = 2048$, whereas direct convolution is 16 times faster at $L_h = 8$ because it avoids FFT setup overhead. The relative speed of `overlap_add` and `conv_fft` for short filters depends on hardware and loop overhead (0.733 ms versus 0.668 ms at $L_h = 8$ here), while at $L_h = 2048$ `overlap_add` rises to 1.324 ms because each block's FFT size doubles from 2048 to 4096 ($1024 + 2048 - 1 = 3071$). Its key advantage is bounded memory and finite block latency on continuous streams.

---

## V. Review Questions

1. **Hand convolution.** Evaluating $y[n] = \sum_k x[k]h[n - k]$ for $x[n] = [2, -1, 3]$ and $h[n] = [1, 0, -1]$:
   $y[0] = 2 \cdot 1 = 2$; $y[1] = 2 \cdot 0 + (-1) \cdot 1 = -1$; $y[2] = 2 \cdot (-1) + (-1) \cdot 0 + 3 \cdot 1 = 1$; $y[3] = (-1) \cdot (-1) + 3 \cdot 0 = 1$; $y[4] = 3 \cdot (-1) = -3$.
   Therefore $y[n] = [2, -1, 1, 1, -3]$, with length $L_y = 3 + 3 - 1 = 5$ samples.
2. **Circular buffer.** Shifting a linear delay line requires $M - 1$ memory reads and writes every sampling period $T_s$, wasting clock cycles and power on a real-time DSP. A circular buffer overwrites the oldest entry and updates a single pointer modulo $M$ ($O(1)$ overhead independent of $M$), which DSP hardware executes in parallel with the single-cycle MAC instruction.
3. **Product format and guard bits.** Multiplying two Q15 numbers yields a **Q30** number (scaled by $2^{30}$; $(-1)\times(-1) = +1$ reaches $2^{30}$). Summing 64 worst-case products reaches $64 \times 2^{30} = 2^{36}$, so the accumulator needs $\log_2(64) =$ **6 guard bits** above a single product register to guarantee no overflow.
4. **Overflow behaviour.** Saturation gave an RMS error of 0.0194 versus 0.5657 for wraparound (29.2 times larger). **Saturation** is preferred in audio and control because peaks are clipped with the correct sign rather than jumping across full scale (which causes loud clicks/pops in audio or instability in feedback control). The alternative is scaling the input by $1/\sum|h[k]|$ ($1/1.6$), which prevents overflow at the cost of $20\log_{10}(1.6) = 4.08\text{ dB}$ (~0.68 bit) of dynamic range / SNR.
5. **Short filters and block latency.** Direct convolution requires very few MACs per sample, avoids FFT overhead (0.042 ms vs 0.668 ms at $L_h = 8$), and produces each output sample immediately within $T_s$ (zero buffering latency). Block FFT / overlap-add processing must buffer $L$ samples before computing the transform, adding at least $L$ samples of latency plus FFT computation time (e.g., $L = 1024$ at $f_s = 500\text{ Hz}$ adds $\approx 2.05\text{ s}$).
