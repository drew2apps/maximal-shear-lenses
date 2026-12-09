# Certified image sets for point-mass lenses (benchmark)

`benchmark.json` holds 38 lens/source cases. For each case it gives the **complete** set of images, each with
its parity and an enclosure of its signed magnification, plus an enclosure of the total magnification Σ|μ|. All of
these are computer-certified. It is meant as ground truth for microlensing codes near caustics, where
floating-point root-finding is hardest.

| Lens | Masses (Einstein units) | Shear | Sources |
|---|---|---|---|
| `planet_resonant` | star 0.999 at 0, planet 0.001 at 1 | 0 | far; 4 near two caustic points (±10⁻⁶, ±10⁻¹⁰) |
| `planet_moon` | star, planet 10⁻³ at 1.1, moon 10⁻⁶ at 1.102 | 0 | same pattern |
| `two_planets` | star, planets 10⁻³ at 1.05 and 3·10⁻⁴ at 0.85∠60° | 0 | same pattern |
| `binary_planet_shear` | binary 0.6/0.3999 at ±0.5, planet 10⁻⁴ at (1.3, 0.2) | 0.1 | same pattern |
| `maximal_N2`, `maximal_N3` | the certified maximal lenses N = 2, 3 of `data/maximal_lenses.json` | yes | 0 (9 and 14 images, some pairs only ~10⁻⁴ apart) |

Near-caustic cases have total magnifications up to ~3·10⁶ and image pairs ~10⁻⁵ apart.

## What is certified, and how (`code/certified_images.py`)

The lens equation is w = z − γz̄ − Σ mⱼ/(z̄ − z̄ⱼ), with all data **exact rationals**: masses, positions, shear and the
source as written in the file.
1. Every image is a root of the polynomial P(z) = numerator of r̄(r(z)) − z, with r(z) = w̄ + γz + Σ mⱼ/(z − zⱼ). P is
   built with exact Gaussian-rational coefficients. Its degree D is N² + 1 without shear and (N+1)² with shear.
2. D pairwise-disjoint boxes, each proved by the complex interval Krawczyk test to contain exactly one root of P, so
   these are all the roots.
3. In each box, either the Krawczyk test for the lens map proves that the root is an image, or an interval evaluation
   proves the lens map has no zero in the box. So the image count is exact and complete, not a lower bound.
4. det J of the lens map is enclosed on each image box. Its sign gives the parity, and μ = 1/det J. The total Σ|μ| is
   enclosed by interval addition. All enclosures are written outward-rounded.

Arithmetic: mpmath `iv` (outward rounding) at 80 digits. Caustic points are found in floating point, but they only
decide where the sources go; the certificate is for the exact rational source written in the file.

## Format

`cases[i].case` holds `masses`, `positions`, `gamma` and `source` (decimal strings, read as exact rationals).
`cases[i].result` holds:
* `poly_degree`, `all_roots_certified`, `n_images`, `n_spurious_roots`, `n_undecided` (always 0 here) and `complete`;
* `n_positive`, `n_negative`, `total_magnification` [lo, hi];
* `images`: `x`, `y` (30-digit centre), `box_radius`, `parity`, `mu` [lo, hi].

Regenerate and re-certify with `python3 code/make_benchmark.py` (add `--write` to rewrite the file). To check one
case, run `python3 code/certified_images.py case.json`.

## Comparison with VBMicrolensing

`code/compare_vbm.py` compares VBMicrolensing 5.7 (`MultiMag0`, point source) with these certificates. The output
is in `logs/vbm_comparison.log`. It checks the 27 shear-free benchmark cases and a seeded stress test of 300 sources
placed 10⁻⁴ … 10⁻¹² from caustics of six lenses. VBMicrolensing found every image in every case: no relative
difference exceeds 10⁻². Its accuracy degrades smoothly as sources approach a caustic. The worst relative differences
are 7·10⁻¹² at 10⁻⁴, 3·10⁻¹⁰ at 10⁻⁶, 1.5·10⁻⁷ at 10⁻⁸, 3·10⁻⁶ at 10⁻¹⁰ and 6·10⁻⁴ at 10⁻¹² (magnifications up to
2·10⁸). That is the expected limit of double-precision root-finding, not an error in the code. Lenses with shear are
not compared: VBMicrolensing has no multi-lens point-source routine with shear.
