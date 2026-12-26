# Numerical Linear Algebra — Iterative Inversion, Householder QR, SVD & Power Methods

Course project for **Álgebra Linear Numérica** (*Numerical Linear Algebra*), 2nd Year · Semester 2 (2025/2026), BSc in Applied Mathematics and Computation (LMAC), Instituto Superior Técnico (IST), University of Lisbon.  
**Project grade: 18.6 / 20** *(Final course grade: 16 / 20 · 3 ECTS).*

> **Report:** `report/ALN_Relatorio.pdf` is written in Portuguese; theoretical proofs, implementations, and benchmarks are summarized in English below.

## Course Context
Covers matrix factorizations, conditioning, backward stability, iterative solvers, SVD, and eigenvalue algorithms — foundational tools for scientific simulation, optimization, and machine learning.

## Project Components & Key Results
1. **Newton–Schulz Iterative Matrix Inversion ($X_{k+1} = 2X_k - X_k A X_k$):**
   - Proved $R_{k+1} = R_k^2$, convergence via Jordan normal form when $\rho(R_0) < 1$, exact quadratic convergence for symmetric $R_0$, and spectral radius guarantee for $X_0 = A^T / \|A\|_F^2$.
   - Implemented `Metodo_newton_schulz` with iteration, residual ($\|R_k\|_F < \delta$), and step-difference ($\|X_{k+1}-X_k\|_F < \epsilon$) guards (defaults $\delta = \epsilon = 10^{-7}$, $n_{\max} = 2000$).
   - **Benchmarks:**
     - Vandermonde ($5 \times 5$): 37 iters, $\|R_{37}\|_F = 4.391 \times 10^{-12}$, $\|A^{-1} - X_{37}\|_F = 3.456 \times 10^{-13}$.
     - Tridiagonal Matrix II ($5 \times 5 \to 200 \times 200$): 9 → 15 iters ($\text{cond} \approx 3.22$–$4.00$).
     - Lehmer ($10 \times 10 \to 500 \times 500$): 18 → 41 iters ($\|R\|_F \le 5.28 \times 10^{-8}$).
     - Hilbert: converged at $5 \times 5$ (43 iters, error $6.54 \times 10^{-7}$), **diverged at $10 \times 10$** ($\text{cond} = 1.603 \times 10^{13}$), and produced `NaN` for $n \ge 20$.
     - Empirical convergence order $p$ (5-iteration average): ~1.86–1.91 on well-conditioned matrices; degraded to 1.519 (Hilbert $5 \times 5$) and 1.532 (Lehmer $500 \times 500$).

2. **Householder QR Factorization (Backward Stability):**
   - Implemented `householder(A)` and Frobenius-norm helper `normaf(S)`, testing Lehmer and Hilbert matrices for $n = 10, 20, \dots, 100$.
   - Even as Hilbert's condition number reached **$3.028 \times 10^{19}$** ($n=100$), backward residual $\|QR - H\|_F$ stayed at **$4.86 \times 10^{-15}$–$5.10 \times 10^{-15}$** and orthogonality $\|Q^T Q - I\|_F$ stayed at **$8.17 \times 10^{-15}$–$1.59 \times 10^{-14}$**.

3. **Image Compression via SVD ($A = USV^T$):**
   - Truncated singular values on grayscale (736 singular values) and RGB images from 1% to 75%:
     - **1% retained:** 95.54% quality (grayscale) / 96.78% (RGB)
     - **10% retained:** 99.26% (grayscale) / 99.08% (RGB)
     - **50% retained:** 99.99% (grayscale) / 99.95% (RGB)

4. **2-Norm Condition Number via Power & Inverse Power Methods:**
   - Implemented `potencias`, `potencias_inversas` (single $PA = LU$ factorization reused via triangular solves `\`), and `cond2_potencias`, using a safeguarded relative stopping criterion ($\max(|\lambda|, 10^{-12})$).
   - **Hilbert ($n = 5$–$20$) vs. Lehmer ($n = 10$–$1000$)** at $\epsilon \in \{10^{-5}, 10^{-10}, 10^{-15}\}$: Hilbert $n = 13$ stagnated at $\epsilon = 10^{-15}$ (oscillating between two floating-point estimates, relative error stuck at $2.067 \times 10^{-15}$), while Lehmer converged cleanly up to **$n = 1000$** (28 power / 2,111 inverse-power iters, $\kappa_2 \approx 1.0748 \times 10^6$), demonstrating that **condition-number growth rate — not matrix size alone — drives numerical tractability**.

## How to Run
1. Requires **MATLAB** `[version]`.
2. Execute `[src/main.m]` (or individual script files per question).

## Collaboration
Group project (3 LMAC students). My contributions: `[list your specific parts/functions]`. *(Add teammates' names with permission.)*
