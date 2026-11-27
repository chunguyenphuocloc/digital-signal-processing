# Lab 04: Z-Transform Analysis of Discrete-Time Systems

## Objective
Analyze discrete-time signals and LTI systems in the $Z$-domain by evaluating truncated causal and anti-causal $Z$-transform series inside/outside their Region of Convergence (ROC), computing inverse $Z$-transforms via partial-fraction expansion (`scipy.signal.residuez` and `sympy`), mapping pole-zero constellations and 3D resonator $|H(z)|$ surfaces, and solving difference equations with non-zero initial conditions.

## Tools & Software
- Python 3 (`numpy`, `scipy.signal`, `sympy`, `matplotlib`), Jupyter Notebook

## Directory Structure
- [`src/Lab4.py`](src/Lab4.py) — Complete Python implementation for Tasks 1–4.
- [`src/EE093IU_Lab4.ipynb`](src/EE093IU_Lab4.ipynb) — Interactive Jupyter Notebook with code and executed outputs.
- [`results/Lab4_Result_Analysis.md`](results/Lab4_Result_Analysis.md) — Detailed analytical derivations and numerical verification tables.
- `results/Task1.png`, `Task2.png`, `Task3_polezero.png`, `Task3d_resonance.png`, `Task4.png` — Generated visualization figures.

## How to Run
```bash
cd src
python Lab4.py
```

## Results & Visualizations

### Task 1: Truncated Z-Transform Partial Sums & Region of Convergence (`S_causal`, `S_anticausal`)
Evaluated partial sums of causal ($a^n u[n]$, ROC $|z| > |a|$) and anti-causal ($-a^n u[-n-1]$, ROC $|z| < |a|$) sequences having the same algebraic $X(z) = 1/(1 - a z^{-1})$ to demonstrate convergence inside the ROC and divergence outside.

![Task 1: Z-Transform Convergence and ROC](results/Task1.png)

### Task 2: Inverse Z-Transform via Partial Fraction Expansion (`residuez`)
Computed poles, residues, and closed-form impulse responses $h[n]$ and verified sample-by-sample equivalence against `scipy.signal.lfilter`.

![Task 2: Partial Fractions and Impulse Response](results/Task2.png)

### Task 3: Pole-Zero Constellations, BIBO Stability & 2nd-Order Resonator 3D Surface
Evaluated pole locations relative to the unit circle $|z| = 1$ and rendered the 3D magnitude surface $|H(z)|$ of a complex-conjugate pole pair.

![Task 3: Pole-Zero Plot](results/Task3_polezero.png)
![Task 3d: 3D Resonance Surface](results/Task3d_resonance.png)

### Task 4: Difference Equations with Non-Zero Initial Conditions (`closed_form`)
Derived symbolic closed-form total responses (Zero-Input Response + Zero-State Response) and verified exact match with iterative difference-equation evaluation.

![Task 4: Difference Equation with Initial Conditions](results/Task4.png)
