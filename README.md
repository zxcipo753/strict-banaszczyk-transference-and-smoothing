# Transference and Gaussian Smoothing Strictly Below 1/π² and 1/π

**Authors:** Qian Peng, Peiwei Wu

This repository contains the LaTeX source (`main.tex`), compiled manuscript (`main.pdf`), and standalone exact rational interval + high-precision verification script (`verify.py`) for the paper *"Transference and Gaussian Smoothing Strictly Below $1/\pi^2$ and $1/\pi$"*.

## Main Results (`v2.0.0`)

Let $L, D \subset \mathbb{R}^n$ be full-rank Euclidean lattices with dual $L^*$, successive minima $\lambda_j(L)$, covering radius $\mu(L)$, $k$-dimensional determinant minimum $\lambda_k^{\det}(L)$, lattice kissing number $\tau_{\mathrm{lat}}(n)$, all-radii point-count base $G_n$, and discrete Gaussian smoothing parameter $\eta_\delta(L)$. Every decimal bound below is outward-rounded and certified in exact rational interval arithmetic (`fractions.Fraction` on a $2^{-160}$ grid) by `verify.py`:

| Lattice invariant | Asymptotic ($\limsup_{n\to\infty}$) | Effective finite-rank bound |
| :--- | :--- | :--- |
| Universal theta-tail gap $q(D)$ | $\le \frac{2}{\pi} - 1.560\times 10^{-10}$ | Same, $\forall n \ge 10^{31}$ |
| Hermite constant $\gamma_n / n$ | $\le \frac{1}{\pi^2} - 2.482\times 10^{-11}$ | Same, $\forall n \ge 10^{31}$ |
| Rankin invariants $\gamma_{n,k}^{1/k} / n$ (fixed $k$) | $\le \frac{1}{\pi^2} - 2.482\times 10^{-11}$ | Same, $\forall n \ge 10^{31} + k - 1$ (+ proportional-$k$ drop) |
| Lattice kissing $\tau_{\mathrm{lat}}(n)^{1/n}$ & count $G_n$ | $\le \sqrt{2e/\pi}\,(1 - 1.225\times 10^{-10})$ | Same, $\forall n \ge 10^{31}$ |
| Shifted all-radii count $\sup_{c,t\ge 1} N_{D+c}(t)^{1/n}/t$ | $\le \sqrt{2e/\pi}\,(1 - 1.225\times 10^{-10})$ | $\le \sqrt{2e/\pi}\,(1 - 7.874\times 10^{-11})$, $\forall n \ge 10^{32}$ |
| Fixed-/subexp-error smoothing $\eta_\delta(L)\lambda_1(L^*)/\sqrt n$ | $\le \frac{1}{\pi} - 3.900\times 10^{-11}$ | Same, $\forall n \ge 10^{31}$, $\delta \ge e^{-2\times 10^{-21}n}$ |
| All-regimes exponential smoothing ($\delta = e^{-\gamma n}$) | $\le L_{\mathrm{strict}}(\gamma) < L(\gamma)$ ($\forall \gamma \ge 0$) | Same, $\forall n \ge 10^{31}$ (at $2^{-n}$: saving $\ge 3.514\times 10^{-11}$) |
| Covering & inhomogeneous Kronecker--Banaszczyk | $\le \frac{1}{\pi^2} - 1.241\times 10^{-11}$ | $\le \frac{1}{\pi^2} - 1.118\times 10^{-11}$, $\forall n \ge 10^{32}$ |
| All complementary pairs, Minkowski product, $\lambda_k^{\det}\lambda_{n-k+1}/n$ | $\le \frac{1}{\pi^2} - 6.207\times 10^{-12}$ | $\le \frac{1}{\pi^2} - 5.629\times 10^{-12}$, $\forall n \ge 10^{33}$ |
| Near-Euclidean Banach--Mazur stability ($d_{\mathrm{BM}}(K,B_2^n)$) | $+5.55\times 10^{-11}$ (all-pairs) / $+1.10\times 10^{-10}$ (covering) | + exact Jordan--von Neumann & Schoenberg--Koldobsky barriers |
| Zero-gap finite-rank endpoints ($T_n^{\mathrm{end}}$, $G_n$) | --- | $T_n^{\mathrm{end}} \le 0.1044921 < 0.1045$, $G_n \le 1.331491$ ($\forall n \ge 16\,384$) |
| Explicit all-rank transference ($T_n^{\mathrm{full}}$, $\forall n \ge 1$) | $\le \pi^{-2} + (1-\pi^{-2})n^{-1/3}$ | $T_n^{\mathrm{full}} \le 0.10886367 < 0.109$ ($\forall n \ge 16\,384$) |

### Key Analytic Upgrades in `v2.0.0`

- **60×–130× larger strict savings & 57–59 order-of-magnitude threshold drop ($10^{90} \to 10^{31}\text{–}10^{33}$):** via exact $|\cot(\pm \frac{\pi}{4} + iu)| = 1$ strip bounds, a shift-invariant two-class homogeneous complex arc cancellation lemma (certified across 8 contiguous buffered bands / 412 rational subintervals), an 8-band cotangent tilt in two parameter tracks, a zero-$\zeta$-loss convexity upper bound $F_m(x) \le 23m\,e^{-mB(x)}$, a sharp five-regime lower bound $F_m(x) \ge e^{-m(B(x)+0.16\zeta)}$ ($n \ge 10^{28}$), scaled contour shifts $\delta_s = (2\times 10^{12}m)^{-1}$, and adaptive shifts $a = m^{-1/3}$.
- **Self-contained finite-rank endpoint and counting bounds:** complete proofs of the spherical-code cap bound (`Proposition count`), the three-line Jacobi Rayleigh bound on $G_n$, and the single-degree harmonic-bump overlap bound certifying $T_n^{\mathrm{end}} \le 0.1044921 < 0.1045$ for every $n \ge 16\,384$ ($\le 0.1032377$ for $n \ge 65\,536$, $\le 0.1026946$ for $n \ge 10^6$).

## Verification

Requires Python >= 3.8 (standard library only for `--no-mp`; `mpmath` for Suite 6 diagnostics):

```bash
# Pure exact rational interval verification (ZERO floating-point rounding)
python3 verify.py --no-mp

# Full verification including 65-digit mpmath diagnostic cross-checks
python3 verify.py
```

## Building the PDF

```bash
tectonic -X compile main.tex
```

## Files

- `main.tex` — Complete self-contained LaTeX manuscript.
- `main.pdf` — Compiled PDF manuscript.
- `verify.py` — Standalone exact rational interval + arbitrary-precision verification script.
- `CITATION.cff` — Citation metadata.
- `.zenodo.json` — Zenodo archive metadata.
- `LICENSE` — MIT license.
