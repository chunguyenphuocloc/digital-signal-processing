# Lab 03: Hardware & Software Implementation of Convolution

## Objective
Implement and benchmark discrete-time convolution and FIR filtering across four execution paradigms: (1) direct double-loop software convolution (`conv_direct`), (2) real-time sample-by-sample streaming FIR filtering with a circular delay buffer (`fir_stream`), (3) 16-bit fixed-point `Q15` (`int16`) arithmetic comparing saturation versus two's-complement wrap-around overflow (`fir_q15`), and (4) radix-2 FFT fast convolution (`conv_fft`) and block Overlap-Add (`overlap_add`).

## Tools & Software
- Python 3 (`numpy`, `matplotlib`, `timeit`), Jupyter Notebook

## Directory Structure
- [`src/Lab3.py`](src/Lab3.py) — Complete Python implementation for Tasks 1–4.
- [`src/EE093IU_Lab3.ipynb`](src/EE093IU_Lab3.ipynb) — Interactive Jupyter Notebook with code cells and outputs.
- [`results/Lab3_Result_Analysis.md`](results/Lab3_Result_Analysis.md) — Detailed numerical output analysis and derivations.
- `results/Task1.png` – `results/Task4.png` — Generated plots for Tasks 1–4.

## How to Run
```bash
cd src
python Lab3.py
```
Or open [`src/EE093IU_Lab3.ipynb`](src/EE093IU_Lab3.ipynb) in Jupyter Notebook.

## Results & Visualizations

### Task 1: Direct Linear Convolution (`conv_direct`) & Moving-Average Denoising
Verified exact numerical agreement between `conv_direct(x, h)` and `np.convolve(x, h)` and evaluated SNR improvement on a noisy $5	ext{ Hz}$ sinusoid ($f_s = 500	ext{ Hz}, N = 500$).

![Task 1: Direct Convolution](results/Task1.png)

### Task 2: Real-Time FIR Filter with Circular Buffer (`fir_stream`)
Implemented sample-by-sample circular buffer indexing (`(idx - k) % M`) and verified zero difference against batch linear convolution.

![Task 2: Circular Buffer FIR](results/Task2.png)

### Task 3: Fixed-Point `Q15` (`int16`) Implementation & Overflow Behavior (`fir_q15`)
Compared 16-bit fixed-point accumulation with **saturation** (`mode="sat"`) versus **two's-complement wrap-around** (`mode="wrap"`) when filtering signals that exceed the `[-32768, 32767]` range.

![Task 3: Q15 Fixed-Point Overflow vs Saturation](results/Task3.png)

### Task 4: Fast Convolution via FFT (`conv_fft`) and Overlap-Add (`overlap_add`)
Verified exact output equivalence between direct, FFT, and block Overlap-Add ($L = 1024$) convolution and benchmarked runtime scaling via `timeit`.

![Task 4: FFT and Overlap-Add Runtime Benchmark](results/Task4.png)
