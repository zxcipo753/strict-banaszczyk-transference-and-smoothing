# Transference and Gaussian Smoothing Strictly Below 1/π² and 1/π

**Authors:** Qian Peng, Peiwei Wu

This repository contains the LaTeX source (`main.tex`), compiled manuscript (`main.pdf`), and exact rational + high-precision verification script (`verify.py`) for the paper *"Transference and Gaussian Smoothing Strictly Below $1/\pi^2$ and $1/\pi$"*.

## Main Results

Let $L \subset \mathbb{R}^n$ be a full-rank Euclidean lattice with dual $L^*$, successive minima $\lambda_j(L)$, covering radius $\mu(L)$, and discrete Gaussian smoothing parameter $\eta_\delta(L)$.

1. **Theorem 1 (Strict asymptotic and effective transference and smoothing).**
   With uniform strict margins for covering and all complementary pairs of successive minima,
   $$\limsup_{n\to\infty}\sup_L \frac{1}{n}\max\left\{\mu(L)\lambda_1(L^*),\ \max_{1\le j\le n}\lambda_j(L)\lambda_{n-j+1}(L^*)\right\} \le \frac{\sqrt{pq}}{2\pi} \le \frac{1}{\pi^2} - 10^{-13},$$
   and for every fixed $\delta > 0$,
   $$\limsup_{n\to\infty}\sup_L \frac{\eta_\delta(L)\lambda_1(L^*)}{\sqrt{n}} \le \sqrt{\frac{q}{2\pi}} \le \frac{1}{\pi} - 3\cdot 10^{-13},$$
   where $p = 2/\pi$, $\epsilon = 10^{-11}$, $\tau = 0.15\epsilon$, and $q = p - \tau$. Both strict ceilings $1/\pi^2 - 10^{-13}$ and $1/\pi - 3\cdot 10^{-13}$ also hold uniformly for every finite dimension $n \ge 10^{90}$ (and for smoothing, uniformly for every $\delta \ge e^{-10^{-25}n}$).

2. **Theorem 2 (Explicit all-rank transference).**
   For every integer $n \ge 1$,
   $$T_n^{\mathrm{full}} := \sup_L \frac{1}{n}\max\left\{\mu(L)\lambda_1(L^*),\ \max_{1\le j\le n}\lambda_j(L)\lambda_{n-j+1}(L^*)\right\} \le \pi^{-2} + (1 - \pi^{-2})n^{-1/3}.$$
   A single self-contained Mellin–Fourier formula applies from $n = 500$ onward, giving certified rational ceilings including:

   | Dimension $n$ | Covering $\mu(L)\lambda_1(L^*)/n$ | All pairs $T_n^{\mathrm{full}}$ |
   |---:|---:|---:|
   | `500` | `<= 0.13930248` | `<= 0.15675102` |
   | `1,024` | `<= 0.12526455` | `<= 0.13544162` |
   | `4,096` | `<= 0.11247561` | `<= 0.11648258` |
   | `16,384` | `<= 0.10716562` | `<= 0.10886367` (`< 0.109`) |
   | `65,536` | `<= 0.10461636` | `<= 0.10536344` |
   | `10^6` | `<= 0.10251611` | `<= 0.10267456` |
   | `10^9` | `<= 0.10143374` | `<= 0.10143761` |
   | `10^15` | `<= 0.10132231` | `<= 0.10132231` |

## Verification

Requires Python >= 3.8 and `mpmath`. Run the exact rational checks (893 `fractions.Fraction` enclosures covering all scalar inequalities, 128 parameter boxes, ranks `1..499`, Euler-accelerated Mellin radii, and Section 16 effective thresholds) and high-precision diagnostics:

```bash
python3 verify.py
```

For the full extended suite (893 exact rational checks + 822 high-precision `mpmath` checks at 80 digits, including randomized descent/attenuation stress checks and direct Mellin inversion):

```bash
python3 verify.py --extended
```

## Building the PDF

```bash
tectonic main.tex
```

## Files

- `main.tex` — Complete self-contained LaTeX manuscript (Sections 1–16).
- `main.pdf` — Compiled PDF manuscript.
- `verify.py` — Standalone exact rational + arbitrary-precision verification script.
- `CITATION.cff` — Citation metadata.
- `.zenodo.json` — Zenodo archive metadata.
- `LICENSE` — MIT license.
