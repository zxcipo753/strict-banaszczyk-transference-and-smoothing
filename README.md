# Bounds below 1/π² and 1/π for Lattice Transference and Gaussian Smoothing in High Dimensions

Qian Peng and Peiwei Wu  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

**Manuscript date** December 23, 2026  
**Version** v4.1.0

The [December 23 archive, v3.1.0](https://doi.org/10.5281/zenodo.25545745) and the [December 25 archive, v4.0.0](https://doi.org/10.5281/zenodo.25625047) identify earlier texts. Neither DOI identifies this edition.

## Results

Write T for the supremum over Euclidean lattices of dimension n of the largest of the normalized covering product and all normalized complementary products of successive minima. The following are sufficient dimensions in either parity. The saving is subtracted from 1/π². The smoothing column bounds η₀.₁(L) λ₁(L*) / √n.

| Starting dimension | Saving greater than | T below | Smoothing below | Starting dimension for Theorem A |
| ---: | ---: | ---: | ---: | ---: |
| 800,000 | 0.00000286 | 0.1013183189 | 0.3182490124 | 4,000,000 |
| 20,000,000 | 0.00007957 | 0.1012416062 | 0.3181196771 | 20,000,000 |
| 200,000,000 | 0.00017507 | 0.1011461133 | 0.3180121913 | 200,000,000 |

Corollary 2 gives the whole smoothing curve, bounds for centered and translated balls, and determinant estimates. For each point outside the lattice, Theorem A gives a short dual vector with a uniform lower bound on phase distance tending to the optimal 1/3. Theorems 3–6 cover finite ranks, relative mass outside a sublattice, the sharp Airy correction and intermediate dimensions. Theorem B describes the limiting distribution of the logarithmic radius of near minimizers. A separate remark in Section 8.2 deduces a sharp square-root stability estimate for the limiting class from [Lewis’s Airy space theorems](https://hexagonmath.org/2612.00838). It gives no convergence rate in finite dimension.

The last theorem limits the saving to 0.0011/π under the specified scalar comparison and crossing hypotheses. It also proves a two-sided sign obstruction and determines minimum polynomial degrees for a one-sided sign test at fixed Gaussian scale. The degrees are 67 in dimension 1,000 and 553 in dimension 10,000. These restrictions concern the test functions and comparisons. The optimal lattice constants remain undetermined.

## Reproduction

Build the self-contained manuscript with Tectonic. Run the arithmetic checks offline with Python 3.8 or later. The verifier uses the standard library and one process.

```sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
```

The script uses rational enclosures for the six harmonics, the polynomial inequalities along the polygon, the saddle bounds on both sides of the reflection, signed reconstruction estimates, contractions and numerical tables. It checks the scalar envelope, finite sign estimate and exact Laguerre certificates. It also recomputes the earlier seven rows, their internal parameters and all 57 entries of the earlier comparison table. The 512 intervals in the earlier horizontal estimate serve this last comparison. The proof of the new rows controls entire polygon segments without a two-dimensional contour grid. Printed floating-point approximations are for reading only. The manuscript proves the integral identities, contour deformations, extension in dimension and limiting arguments.

The checksums in `SHA256SUMS.txt` refer to the seven other files as distributed. Verify them before rebuilding the PDF.

## History

- **v4.1.0** uses a polygonal contour and signed Cauchy reconstruction for the strict bounds. The first sufficient dimension falls from 20 million to 800,000. The eventual shift increases from 0.000660 to 0.001100 and starts at 200 million instead of 3 billion. The new phase estimate starts at 4 million. The paper adds the scalar and radial obstructions and a stability estimate for limiting Airy densities.
- **v4.0.1** was a maintenance release for citation metadata and verifier text. Its manuscript matches v4.0.0.
- **v4.0.0** added Theorem A and the near-minimizer law and sharp weight in Theorem B.
- **v3.1.0** contained the seven earlier rows and the sharp first Airy correction.

The manuscript is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The verifier is covered by the MIT license in `LICENSE`.
