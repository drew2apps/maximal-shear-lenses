# Ledger

Every claim in this repository, its tier, and what must be trusted for it. Tiers, strongest first:

* **K** kernel-checked in Lean 4 + Mathlib (trust: the Lean kernel, Mathlib's definitions, the statement as read);
* **C** computer-certified with outward-rounded interval arithmetic from exact rational data (trust: mpmath `iv`,
  the ~150-line verifier, and for "exactly" the An–Evans upper bound);
* **A** exact computer algebra plus high-precision numerics (trust: sympy, mpmath, the script);
* **N** numerical evidence only (floating point; reproducible but not a proof);
* **S** written proof sketch, not refereed;
* **Q** quoted from the literature.

| # | Claim | Tier | Where | Notes |
|---|---|---|---|---|
| 1 | Lens z − γz̄ − 1/(z̄−a) − 1/(z̄+a) = 0 with s>0, s²=3, γ=s/3, a²=s/2 has exactly the 9 solutions ±(3+s)/2, ±i(3−s)/2, 0, (±s/2)(1±i) (away from ±a) | **K** | `ShearLens.image_set`, `img_injective`, `image_count` | the whole solution set is computed; no external bound used |
| 2 | r′ = 0 at ±(3+s)/2, ±i(3−s)/2; r′ = −s at 0; r′ = s at (±s/2)(1±i); the real Jacobian determinant of the lens map (its Fréchet derivative as a map ℝ² → ℝ²) equals 1 − \|r′\|²: +1 at 4 images, −2 at 5 | **K** | `deriv1..9`, `jac1..9`, `hasDerivAt_rMap`, `realJac_eq`, `realJac_images` | collapsed: all 4 stationary points are images |
| 3 | Hypotheses of 1–2 are satisfiable (s = √3, a = √(√3/2)) | **K** | `hyps_satisfiable` | non-vacuity |
| 4 | Forged certificate refused; shear 1/2 breaks the image z₁; count ≠ 8, 10 | **K** | `lean/ShearLens/ExactBinaryChecks.lean` | negative / sensitivity checks, not counted as results |
| 5 | For each N = 1 … 45 the lens in `data/maximal_lenses.json` has ≥ 5N − 1 images (2N positive, 3N − 1 negative parity) | **C** | `code/verify_certificates.py`, `logs/verify_run.log` | data read as exact rationals; box radius 10⁻¹³ |
| 6 | … hence exactly 5N − 1 images (N = 1 … 45) | **C + Q** | 5 + An & Evans 2006 §8 | |
| 7 | Forged / damaged certificates are refused by the verifier (which also enforces 0 < γ < 1, m > 0, matching lengths, distinct mass positions) | **C** | `code/test_verifier_negative.py` | 20 forgeries + 2 positive controls |
| 8 | Collapsed collinear symmetric maximal base lenses exist for M = 1 … 15 (all 2M stationary points are images) | **N** (M=1,2: **K**/exact; M=3: **A**) | `data/collapsed_bases.json` (format: `data/README.md`), `code/bases_check.py`, `code/search_bases.py` | residual < 10⁻²⁰; the seeded search reproduces M = 9 … 12 digit for digit (`logs/search_bases_M9_12.log`) |
| 9 | Exact M = 3 collapsed lens: γ=(4+√13)/12, masses 1 at 0 and (10+4√13)/27 at ±x, x²=(16+4√13)/9; exactly 14 images | **A** + written argument | `code/exact_trinary.py`, row 9a | all 6 stationary points are images by exact algebra over ℚ(√13); the count 14 then follows from row 9a |
| 9a | A lens with shear γ ≠ 0 whose 2M stationary points are simple and all images (collapsed) has exactly 5M − 1 images | **S** (short; a corollary of the Khavinson–Neumann argument) | `notes/COLLAPSED_LENSES.md` §2 | Lefschetz count for the hyperbolic critically fixed map conj∘r |
| 10 | Tischler graph of the base lens = ladder = dual of Γ_M, M = 1 … 10 | **N** | `code/bases_check.py`, `logs/bases_check.log` | floating-point ray tracing; every inverse step converged, every ray landed within 10⁻⁸ of a repelling fixed point or at ∞, each of the 3M landing points hit exactly twice |
| 11 | Simultaneous insertion: inserting k tiny masses at k stationary images of a maximal lens gives a maximal lens | heuristic (instances **C**) | paper Remark 8, `notes/RESULTS.md` §2 | every certified lens of 5 is checked directly, so 5 does not depend on Lemma C |
| 12 | Theorem D: for every M ≥ 2 the critically fixed map of Γ_M is a collapsed maximal lens with positive masses, 0<γ<1 | **S** | `paper/main.tex` §5 (full proof), `notes/COLLAPSED_LENSES.md` §3 | stated as conditional: complete given Lodge–Luo–Mukherjee 2022, Geyer (arXiv:2006.10788v4, Thms 4.3, 5.9, 5.14, Cor. 3.10) and Kerékjártó; not yet checked by a specialist |
| 13 | 5N − 1 is attained for every N | **Q** | Lee & Makarov, arXiv:1411.3415, Props 6.4–6.5 | 12 would give an independent proof |
| 14 | Upper bound 5N − 1 | **Q** | An & Evans 2006 §8 | not formalised |
| 16 | Benchmark: for 38 lens/source cases (2–4 masses, planets, a moon, shear, sources 10⁻⁶ and 10⁻¹⁰ from caustics) the image set is complete and exact, with parities and magnification enclosures | **C** | `data/benchmark/`, `code/certified_images.py`, `code/check_benchmark.py` | all roots of the exact image polynomial certified; each root proved an image or not |
| 17 | VBMicrolensing 5.7 agrees with the certified benchmark (no missed images in 27 + 300 near-caustic cases; worst relative difference 6·10⁻⁴ at 10⁻¹² from a caustic) | **N** (comparison against **C** values) | `code/compare_vbm.py`, `logs/vbm_comparison.log` | optional package, not run in CI |
| 15 | γ_M (M ≥ 4) is not of low algebraic degree | **N** (negative search) | `notes/COLLAPSED_LENSES.md` §4 | no relation of degree ≤ 16, coefficients ≤ 10⁶ |

Nothing in this repository has been reviewed by outside experts yet.
