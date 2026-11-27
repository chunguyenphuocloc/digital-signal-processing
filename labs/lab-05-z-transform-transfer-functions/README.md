# Lab 05: Z-Transform Applications and Transfer Functions

## Objective
Analyze rational discrete-time transfer functions $H(z) = B(z)/A(z)$ across four engineering applications: (1) zero-pole-gain decomposition, DC gain $H(1)$, impulse/step responses, and 2% settling index; (2) series, parallel, and feedback system interconnections with a closed-loop gain stability sweep ($K \in [-12, 22]$); (3) second-order IIR notch filter frequency response (algebraic vs. geometric pole-zero evaluation and $-3	ext{ dB}$ bandwidth); and (4) narrowband power-line hum removal and steady-state phasor verification.

## Tools & Software
- Python 3 (`numpy`, `scipy.signal`, `matplotlib`), Jupyter Notebook

## Directory Structure
- [`src/Lab5.py`](src/Lab5.py) — Complete Python implementation for Tasks 1–4.
- [`src/EE093IU_Lab5.ipynb`](src/EE093IU_Lab5.ipynb) — Interactive Jupyter Notebook with executed outputs and figures.
- [`results/Lab5_Result_Analysis.md`](results/Lab5_Result_Analysis.md) — Detailed analytical commentary and verification tables.
- `results/Task1.png` – `results/Task4.png` — Generated plots for Tasks 1–4.

## How to Run
```bash
cd src
python Lab5.py
```

## Results & Visualizations

### Task 1: Zero-Pole-Gain Analysis, DC Gain $H(1)$, Impulse/Step Response & 2% Settling Index
Computed poles, zeros, DC gain `dc_gain(b, a)`, impulse response $h[n]$, and unit-step response $y_{	ext{step}}[n]$ over $n = 0..39$, identifying the 2% settling sample index.

![Task 1: Impulse and Unit-Step Responses](results/Task1.png)

### Task 2: Series, Parallel & Feedback Interconnections and Closed-Loop Stability Sweep ($K$)
Implemented polynomial helper functions `series`, `parallel`, and `feedback`, verified the closed-loop step response at $K = 2$, and swept $K \in [-12, 22]$ (step $0.1$) to plot maximum pole radius $\max |p_i|$ vs. $K$ against the unit-circle stability boundary.

![Task 2: Closed-Loop Step Response and Stability vs Gain K](results/Task2.png)

### Task 3: Second-Order IIR Notch Filter Frequency Response & $-3	ext{ dB}$ Bandwidth
Cross-checked direct algebraic evaluation (`freq_resp`), geometric vector-distance evaluation (`freq_resp_geom`), and `scipy.signal.freqz`, and measured the half-power ($-3.0103	ext{ dB}$) notch bandwidth.

![Task 3: Notch Filter Pole-Zero, Magnitude, and Phase](results/Task3.png)

### Task 4: Sinusoidal Hum Attenuation, Steady-State Phasor Model & SNR Improvement
Filtered a signal corrupted by sinusoidal interference, compared the steady-state output ($0.5 \le t \le 1.0	ext{ s}$) against analytical phasor prediction, and quantified hum RMS suppression and output SNR gain.

![Task 4: Corrupted Input vs Filter Output and Steady-State Model](results/Task4.png)
