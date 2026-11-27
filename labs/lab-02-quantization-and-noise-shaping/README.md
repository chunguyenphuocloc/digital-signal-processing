# Lab 02: Quantization, Oversampling, and First-Order Noise Shaping

## Objective
Implement a two's-complement uniform mid-tread quantizer and binary encoder, verify the uniform quantization noise distribution ($\sigma_e^2 = Q^2/12$) and the theoretical SQNR versus bit-depth relation, evaluate in-band quantization noise reduction via oversampling ($	ext{OSR} \in \{1..64\}$), and simulate a first-order error-feedback ($\Sigma\Delta$) noise-shaping modulator.

## Tools & Software
- Python 3 (`numpy`, `matplotlib`)

## Directory Structure (`4` Python scripts + `4` generated plots)
- [`src/Task1.py`](src/Task1.py) — 3-bit two's-complement mid-tread quantizer (`quantize`, `encode`) with full-scale range $R = 8.0	ext{ V}$ and $B = 3$ ($Q = 1.0	ext{ V}$), evaluated on a ramp $x \in [-5, 5]	ext{ V}$ and a $1	ext{ Hz}$ sinusoid $x_s(t) = 3\sin(2\pi t)$ sampled at $f_s = 20	ext{ Hz}$.
- [`src/Task2.py`](src/Task2.py) — Evaluates quantization error statistics at $B = 8$ ($R = 2.0	ext{ V}, A = 0.9	ext{ V}, f_s = 8000	ext{ Hz}, N = 2^{14}$) against the uniform PDF on $[-0.5, 0.5]$, and sweeps $B \in [4, 16]$ to compare measured SQNR against $	ext{SQNR}_{	ext{dB}} = 6.02 B + 1.76 + 20\log_{10}(2A/R)$ with linear regression (`np.polyfit`).
- [`src/Task3.py`](src/Task3.py) — Computes in-band quantization noise power (`inband_power` over $|f| \le f_B = 500	ext{ Hz}$ via Parseval's theorem) at $B = 8$ across $	ext{OSR} \in \{1, 2, 4, 8, 16, 32, 64\}$, verifying the theoretical $+3.01	ext{ dB}$ in-band SQNR gain per doubling of OSR.
- [`src/Task4.py`](src/Task4.py) — Implements first-order error-feedback noise shaping (`noise_shape`: $v[n] = x[n] - e[n-1],\; y[n] = Q(v[n]),\; e[n] = y[n] - v[n]$) and one-sided Hann-windowed Power Spectral Density (`psd`, `nseg = 1024`), comparing shaped vs. unshaped in-band SQNR across $	ext{OSR} \in \{1..64\}$.

## How to Run
```bash
cd src
python Task1.py
python Task2.py
python Task3.py
python Task4.py
```

## Results & Visualizations

### Task 1: 3-Bit Uniform Mid-Tread Quantizer Characteristic & Sinusoid Quantization
![Task 1: 3-Bit Uniform Quantizer](results/Task1.png)

### Task 2: Quantization Error Histogram ($B = 8$) & SQNR vs. Bit Depth ($B = 4..16$)
![Task 2: Error Histogram and SQNR vs Bits](results/Task2.png)

### Task 3: In-Band SQNR vs. Oversampling Ratio ($	ext{OSR} = 1..64$, No Noise Shaping)
![Task 3: In-Band SQNR vs OSR](results/Task3.png)

### Task 4: First-Order Noise Shaping PSD & In-Band SQNR Comparison
![Task 4: First-Order Noise Shaping](results/Task4.png)
