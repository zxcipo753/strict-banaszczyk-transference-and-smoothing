# Transference and Gaussian Smoothing Strictly Below 1/π² and 1/π

**Authors:** Qian Peng, Peiwei Wu

This repository contains the LaTeX source (`main.tex`), compiled manuscript (`main.pdf`), and standalone exact rational interval + high-precision verification script (`verify.py`) for the paper *"Transference and Gaussian Smoothing Strictly Below $1/\pi^2$ and $1/\pi$"*.

## Main Results (`v3.1.0`)

Let $L, L' \subset \mathbb{R}^n$ be full-rank Euclidean lattices with dual $L^*$, successive minima $\lambda_j(L)$, covering radius $\mu(L)$, minimal rank-$k$ sublattice covolume $d_k(L)$, Hermite constant $\gamma_n$, Rankin invariants $\gamma_{n,k}$, lattice kissing number $\tau_{\mathrm{lat}}(n)$, ball counts $N_{L'}(t), N_{L'+z}^{\mathrm{all}}(t)$, and discrete Gaussian smoothing parameter $\eta_\delta(L)$. Put $T_n^{\mathrm{full}} = \sup_L \frac{1}{n}\max\{\mu(L)\lambda_1(L^*), \max_{1\le j\le n}\lambda_j(L)\lambda_{n-j+1}(L^*)\}$.

| Lattice invariant | Bound from $n \ge 2\times 10^7$ (Row 1) | Bound from $n \ge 3\times 10^9$ (Row 7) |
| :--- | :--- | :--- |
| All-pairs & covering transference $T_n^{\mathrm{full}}$ | $\le 0.1013100428 < \frac{1}{\pi^2} - 1.114\times 10^{-5}$ | $\le 0.1012161414 < \frac{1}{\pi^2} - 0.00010504$ |
| Phase-conditional Kronecker--Banaszczyk | $\mathrm{dist}(\langle w,t\rangle,\mathbb Z) > \frac{1}{4}$, product $< n(\frac{1}{\pi^2} - 1.114\times 10^{-5})$ | $\mathrm{dist}(\langle w,t\rangle,\mathbb Z) > \frac{1}{4}$, product $< n(\frac{1}{\pi^2} - 0.00010504)$ |
| Uniform Gaussian smoothing ($\delta \ge e^{-0.0000385 n}$) | $< \frac{1}{\pi} - 1.75\times 10^{-5}$ | $< \frac{1}{\pi} - 0.000165$ |
| Fixed-/subexp-error smoothing ($\log(1/\delta_n)=o(n)$, $\limsup$) | $< \frac{1}{\pi} - 2.975\times 10^{-5}$ | $\le 0.3181325951 < \frac{1}{\pi} - 0.00017729$ |
| Dyadic exponential smoothing ($\delta = 2^{-n}$) | Saving $> 2.68\times 10^{-5}$ | $< 0.5547446106$ (saving $> 0.00015981$) |
| Hermite constant $\gamma_n / n$ | $< \frac{1}{\pi^2} - 1.89\times 10^{-5}$ | $< 0.1012083481 < \frac{1}{\pi^2} - 0.0001128$ |
| All-$k$ Rankin invariants $\gamma_{n,k}^{1/k} / n$ ($\forall 1\le k\le n-1$) | $< \frac{1}{\pi^2} - 1.89\times 10^{-5}$ (for $n \ge 4\times 10^7$) | $< \frac{1}{\pi^2} - 0.0001128$ (for $n \ge 6\times 10^9$) |
| Lattice kissing $\tau_{\mathrm{lat}}(n)^{1/n}$ & centered count | $\le \sqrt{eq}\,e^{-0.0000385} < \sqrt{2e/\pi} - 0.000122$ | $< \sqrt{2e/\pi} - 0.00073$ |
| Translated all-radii ball count $N_{L'+z}^{\mathrm{all}}(t)^{1/n}/t$ | $\le \sqrt{eq}\,e^{-0.000028} < \sqrt{2e/\pi} - 0.000109$ | $< \sqrt{2e/\pi} - 0.000718$ |

### Additional Finite-Rank and Structural Theorems (`v3.1.0`)

- **Theorem 3 (All-rank upper bound and explicit Mellin formula):** $T_n^{\mathrm{full}} \le \pi^{-2} + (1 - \pi^{-2})n^{-1/3}$ and $T_n^{\mathrm{full}} \le \pi^{-2}\exp(5.05\,n^{-1/3})$ for every $n \ge 1$, together with an explicit Mellin--Fourier formula from $n \ge 500$ ($T_n^{\mathrm{full}} < 0.109$ for $n \ge 16\,384$).
- **Theorem 4 (Relative estimate outside a sublattice):** Explicit exponential high-energy decay outside any rank-$k$ sublattice with moving codimension fraction $z = 1 - k/n$ ($m \ge 2\times 10^8$, $mz^3 \ge 2\times 10^7\log m$).
- **Theorem 5 (Sharp Airy correction for the continuous $L^1$ Fourier criterion):** $\lim_{n\to\infty} (n/m^{1/3})\mathcal D_n = -(\pi^2/3)^{1/3} a_1 = 3.47742112897\ldots$, attained by positive radially decreasing self-reciprocal Schwartz functions.
- **Theorem 6 (Asymmetric Fourier pair for intermediate dimensions):** For all $n \ge 16\,000$, explicit $O(n^{-2/3})$ bounds for covering, all complementary successive-minima pairs, smoothing, and translated counts, certifying $T_{16384}^{\mathrm{full}} \le 0.1032583410$ (rounded upward).

### Key Methodological Advances (`v3.0.0` $\to$ `v3.1.0`)

- **4.5M×–17M× larger strict savings & 23–25 orders-of-magnitude lower threshold ($10^{31}\text{–}10^{33} \to 2\times 10^7\text{–}3\times 10^9$):** Direct two-sided comparison of tilted Poisson integrals on a finite bent contour with a complex Gaussian change of variables (checked across 512 rational cells), positivity of the reflected saddle integral even when its saddle crosses $\Re w = 1$ (checked across $256 + 256$ rational subintervals per parameter row), and a single common perpendicular cosine modulation—completely eliminating auxiliary Mellin kernels and difference-separation assumptions on translates.
- **Strict inhomogeneous phase $\mathrm{dist}(\langle w,t\rangle,\mathbb Z) > 1/4$:** Improved from $\ge 1/4 - \delta_n$ in `v2.0.0` to strictly $> 1/4$ via cosine weighting, translate doubling, and the two-sided comparison.
- **Analytic and verification tightening in `v3.1.0`:** Corrected the high-$\alpha$ finiteness multiplier ($e^{m(q-1-\log q)}$) and reflected zero-energy evaluation ($\phi_0(0)=-r-a_0 d_1/(1+d_1)\le -r$); replaced $C^\infty$ with an explicit $C^2(\mathbb R^n)$ proof for $f_0$; supplied the full radial reduction and three-range uniform Airy positivity proof (disambiguating $s_0,s_+$); proved the unified pointwise lower bound for $\mathcal F_n$ covering $D\ge 150$ and expanded the relative contour and reconstruction bounds; added the accumulated fixed-point error propagation proof at scale $10^{24}$; corrected attribution and citations (including Zubrilina `arXiv:2612.31342`, Lewis `hexagonmath.org/2612.00838v2`, and the Levin–Lubinsky DOI); and added direct rational target assertions in `verify.py` for all 7 rows of Table 1 and all 57 cells of Table 3.

## Verification

Requires Python >= 3.8 and `mpmath` (no network access or external data files):

```bash
# Standard offline checks: 15,744 exact rational assertion calls + 573 80-digit diagnostics
python3 -I -B -W error verify.py

# Extended diagnostics (2,261 80-digit checks including direct Mellin inversion at n = 16,384)
python3 -I -B -W error verify.py --extended
```

**Verification scope:** `verify.py` executes $15\,744$ exact rational interval assertion calls (`fractions.Fraction`, counting successful `check` calls across per-cell, guard, and target assertions—including 512 horizontal cells, 7 parameter rows and all Table 1 targets, $256+256$ reflected-saddle cells per row, 128 Mellin boxes, all 57 printed Table 3 cells, 28 turning boxes, 140 asymmetric boxes, and 1,921 integer fixed-point Fourier grid points at scale $10^{24}$), supplemented by $573$ high-precision `mpmath` diagnostic checks at 80 decimal digits ($2\,261$ with `--extended`). All analytic proofs—including derivative bounds, interpolation, monotonicity in $m$, contour deformations, pole orientations, fixed-point error propagation, and Poisson summation identities—are proved in `main.tex`. No machine-checked formal proof (such as in Lean 4) is claimed for `v3.1.0`.

## Building the PDF

```bash
tectonic -X compile main.tex
```

## Files

- `main.tex` — Complete self-contained LaTeX manuscript (45 pages).
- `main.pdf` — Compiled PDF manuscript.
- `verify.py` — Standalone exact rational interval + high-precision verification script.
- `CITATION.cff` — Citation metadata.
- `.zenodo.json` — Zenodo archive metadata.
- `LICENSE` — MIT license.
