# Lab 01: Sampling, Aliasing, and Signal Reconstruction

## Objective
Investigate the Nyquist-Shannon sampling theorem on a two-tone test signal $x_a(t) = 2\cos(2\pi \cdot 2t) + \cos(2\pi \cdot 5t)$ ($f_{\max} = 5	ext{ Hz}$, Nyquist rate $f_N = 10	ext{ Hz}$), calculate aliased foldover frequencies $f_a = |f_0 - k f_s|$, compare single-sided FFT amplitude spectra in oversampled vs. under-sampled regimes, and compare ideal `sinc` interpolation against Zero-Order Hold (`ZOH`) reconstruction.

## Tools & Software
- Python 3 (`numpy`, `matplotlib`)

## Directory Structure (`4` Python scripts)
- [`src/Task1.py`](src/Task1.py) — Computes $f_{\max} = 5	ext{ Hz}$ and Nyquist rate $f_N = 10	ext{ Hz}$ for $x_a(t)$, samples at $f_s = 40	ext{ Hz}$ over $T = 2.0	ext{ s}$ ($N = 80$ samples), and generates a 3-panel plot of $x_a(t)$, discrete stem sequence $x[n]$, and overlaid sample points.
- [`src/Task2.py`](src/Task2.py) — Implements `alias_freq(f0, fs)` ($f_a = |f_0 - 	ext{round}(f_0/f_s)\cdot f_s|$), evaluates tones $f_0 \in \{3, 7, 13, 18, 22\}	ext{ Hz}$ at $f_s = 10	ext{ Hz}$, and verifies that a $7	ext{ Hz}$ cosine sampled at $10	ext{ Hz}$ matches a $3	ext{ Hz}$ cosine ($\max |x[n] - \cos(2\pi f_a n T_s)|$).
- [`src/Task3.py`](src/Task3.py) — Implements single-sided FFT amplitude spectrum `amp_spectrum(xn, fs)` ($A_k = 2|X[k]|/N$ with DC and $f_s/2$ correction) and plots the spectrum of $x_a(t)$ sampled at $f_s = 40	ext{ Hz}$ (unaliased peaks at $2	ext{ Hz}$ and $5	ext{ Hz}$) versus $f_s = 8	ext{ Hz}$ ($5	ext{ Hz}$ component folds to $3	ext{ Hz}$).
- [`src/Task 4.py`](src/Task%204.py) — Implements `sinc_reconstruct(xn, fs, t)`, `zoh_reconstruct(xn, fs, t)`, and `rmse(xr, xa)` to compare four reconstruction cases on the dense grid ($F_{S,	ext{ANALOG}} = 10,000	ext{ Hz}$): (A) `sinc` at $40	ext{ Hz}$, (B) `ZOH` at $40	ext{ Hz}$, (C) `ZOH` at $80	ext{ Hz}$, and (D) `sinc` at $8	ext{ Hz}$ (aliased).

## How to Run
```bash
cd src
python Task1.py
python Task2.py
python Task3.py
python "Task 4.py"
```

## Results Summary
- Running `Task2.py` confirms that at $f_s = 10	ext{ Hz}$, tones $\{7, 13, 18, 22\}	ext{ Hz}$ fold into $[0, f_s/2]$ at $\{3.0, 3.0, 2.0, 2.0\}	ext{ Hz}$ respectively, with machine-precision agreement ($\sim 10^{-15}$) between the $7	ext{ Hz}$ samples and the $3	ext{ Hz}$ alias waveform.
- Running `Task3.py` and `Task 4.py` confirms unaliased `sinc` reconstruction at $f_s = 40	ext{ Hz}$, reduced staircase error for `ZOH` when doubling the sampling rate from $40	ext{ Hz}$ to $80	ext{ Hz}$, and severe waveform distortion when reconstructing with `sinc` from aliased $f_s = 8	ext{ Hz}$ samples.
