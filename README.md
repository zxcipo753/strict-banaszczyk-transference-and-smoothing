# Bounds below 1/π² and 1/π for Lattice Transference and Gaussian Smoothing in High Dimensions

Qian Peng and Peiwei Wu

The [archived paper of December 23, 2026](https://doi.org/10.5281/zenodo.25545745) precedes the expansion of December 25, 2026. The expansion includes Theorems A and B. The archive identifies the earlier paper only.

## Manuscript

The complete source is `main.tex`. The contour figure and bibliography are part of the source. Run `tectonic main.tex` in this directory to build `main.pdf`.

Theorem A approaches phase separation 1/3 at the same length bound as Theorem 1. It reaches 1/3 for the finite orders specified there. Theorem B determines the limiting distribution of the logarithmic radius and the sharp power weight for convergence of its density.

## Verification

Run the following commands with Python 3.8 or later and mpmath available to that interpreter. The checks run offline.

```sh
python3 -B -W error verify.py
python3 -B -W error verify.py --extended
```

The script uses rational arithmetic for the finite estimates, including the two contraction inequalities for Theorem A. The high-precision checks are diagnostics. The second command adds tests of descent and Mellin inversion. The analytic arguments connecting the finite estimates are in the paper.

The separate Lean 4 development covers the original headline bounds and the phase separation above 1/4. Section 9.3 describes the exact scope and the intervening deductions. The proofs of Theorems A and B, including sharpness of the weight, are analytic. This directory does not contain the separate formal development.
