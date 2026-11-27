# Digital Signal Processing Laboratory (`EE093IU`)

Python and Jupyter Notebook implementations of discrete-time signal processing algorithms, fixed-point and floating-point filter simulations, and $Z$-domain system analyses completed for the **Digital Signal Processing Laboratory (`EE093IU`)** course.

## Overview

This repository covers continuous-to-discrete sampling and aliasing foldover analysis, ideal `sinc` versus Zero-Order Hold (`ZOH`) signal reconstruction, two's-complement uniform mid-tread quantization, oversampling and first-order error-feedback ($\Sigma\Delta$) noise shaping, direct and circular-buffer FIR convolution, fixed-point `Q15` saturation vs. wrap-around arithmetic, FFT and Overlap-Add fast convolution, and $Z$-transform pole-zero, stability, and IIR notch filter analyses.

## Laboratory Index

| Lab | Topic | Actual Source Files & Implementations | Directory |
|---|---|---|---|
| **Lab 01** | Sampling, Aliasing & Signal Reconstruction | `Task1.py`–`Task 4.py`: two-tone sampling ($2	ext{ Hz}+5	ext{ Hz}$ at $f_s=40	ext{ Hz}$), aliasing frequency folding ($f_s=10	ext{ Hz}$), single-sided FFT amplitude spectrum ($40	ext{ Hz}$ vs. $8	ext{ Hz}$), and `sinc` vs. Zero-Order Hold (`ZOH`) reconstruction RMSE | [`labs/lab-01-sampling-and-reconstruction/`](labs/lab-01-sampling-and-reconstruction/) |
| **Lab 02** | Quantization, Oversampling & First-Order Noise Shaping | `Task1.py`–`Task4.py` + `4` plots: 3-bit two's-complement uniform mid-tread quantizer & encoder, 8-bit quantization error PDF & SQNR vs. $B \in [4,16]$, oversampling in-band SQNR vs. $	ext{OSR} \in [1,64]$, and 1st-order $\Sigma\Delta$ noise-shaping PSD | [`labs/lab-02-quantization-and-noise-shaping/`](labs/lab-02-quantization-and-noise-shaping/) |
| **Lab 03** | Hardware & Software Implementation of Convolution | `Lab3.py`, `EE093IU_Lab3.ipynb`, `Lab3_Result_Analysis.md`, `4` plots: direct convolution (`conv_direct`) & moving-average FIR, sample-by-sample circular-buffer FIR (`fir_stream`), 16-bit fixed-point `Q15` FIR (`fir_q15` saturation vs. wrap), and FFT (`conv_fft`) & Overlap-Add (`overlap_add`) benchmarks | [`labs/lab-03-convolution-implementation/`](labs/lab-03-convolution-implementation/) |
| **Lab 04** | Z-Transform Analysis of Discrete-Time Systems | `Lab4.py`, `EE093IU_Lab4.ipynb`, `Lab4_Result_Analysis.md`, `5` plots: truncated $Z$-series convergence & ROC (`S_causal`, `S_anticausal`), partial-fraction inverse $Z$-transform (`residuez`, `sympy`), pole-zero stability & 3D resonator $|H(z)|$ surface, and difference equations with initial conditions | [`labs/lab-04-z-transform-system-analysis/`](labs/lab-04-z-transform-system-analysis/) |
| **Lab 05** | Z-Transform Applications & Transfer Functions | `Lab5.py`, `EE093IU_Lab5.ipynb`, `Lab5_Result_Analysis.md`, `4` plots: zero-pole-gain & DC gain ($H(1)$) with impulse/step responses and 2% settling index, series/parallel/feedback interconnections & gain $K \in [-12,22]$ stability sweep, 2nd-order IIR notch filter frequency response ($-3	ext{ dB}$ bandwidth), and $50	ext{ Hz}$ hum removal | [`labs/lab-05-z-transform-transfer-functions/`](labs/lab-05-z-transform-transfer-functions/) |

## Tools & Libraries

- **Language:** Python 3.10+
- **Libraries Used in Code:** `numpy`, `scipy` (`scipy.signal`), `sympy`, `matplotlib`, `timeit`
- **Interactive Notebooks:** Jupyter Notebook (`.ipynb`)

## Skills Demonstrated

- Nyquist sampling analysis, aliasing frequency prediction, and bandlimited `sinc` vs. Zero-Order Hold (`ZOH`) reconstruction
- Uniform mid-tread quantization modeling, oversampling in-band noise power calculation via Parseval's theorem, and first-order error-feedback ($\Sigma\Delta$) noise shaping
- Direct, circular-buffer streaming, fixed-point `Q15` (saturation vs. two's-complement wrap), FFT, and block Overlap-Add convolution implementations
- Rational $Z$-transform analysis, partial-fraction expansion, Region of Convergence (ROC) stability verification, closed-loop root stability sweeps, and 2nd-order IIR notch filter design
