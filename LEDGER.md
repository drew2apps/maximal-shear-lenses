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
| 2 | r′ = 0 at ±(3+s)/2, ±i(3−s)/2; r′ = −s at 0; r′ = s at (±s/2)(1±i); Jacobian 1 − \|r′\|² = 1 (4 images), −2 (5 images) | **K** | `deriv1..9`, `jac1..9`, `hasDerivAt_rMap` | collapsed: all 4 stationary points are images |
| 3 | Hypotheses of 1–2 are satisfiable (s = √3, a = √(√3/2)) | **K** | `hyps_satisfiable` | non-vacuity |
| 4 | Forged certificate refused; shear 1/2 breaks the image z₁; count ≠ 8, 10 | **K** | `lean/ShearLens/ExactBinaryChecks.lean` | negative / sensitivity checks, not counted as results |
| 5 | For each N = 1 … 45 the lens in `data/maximal_lenses.json` has ≥ 5N − 1 images (2N positive, 3N − 1 negative parity) | **C** | `code/verify_certificates.py`, `logs/verify_run.log` | data read as exact rationals; box radius 10⁻¹³ |
| 6 | … hence exactly 5N − 1 images (N = 1 … 45) | **C + Q** | 5 + An & Evans 2006 §8 | |
| 7 | Forged / damaged certificates are refused by the verifier | **C** | `code/test_verifier_negative.py` | 14 forgeries + 2 positive controls |
| 8 | Collapsed collinear symmetric maximal base lenses exist for M = 1 … 15 (all 2M stationary points are images) | **N** (M=1,2: **K**/exact; M=3: **A**) | `data/collapsed_bases.json`, `code/bases_check.py` | residual < 10⁻²⁰ |
| 9 | Exact M = 3 collapsed lens: γ=(4+√13)/12, masses 1 at 0 and (10+4√13)/27 at ±x, x²=(16+4√13)/9; exactly 14 images | **A** | `code/exact_trinary.py` | real stationary points exact; complex ones to 10⁻⁹⁰ |
| 10 | Tischler graph of the base lens = ladder = dual of Γ_M, M = 1 … 10 | **N** | `code/bases_check.py`, `logs/bases_check.log` | ray tracing in floating point |
| 11 | Lemma C: inserting k tiny masses at k stationary images of a maximal lens gives a maximal lens | **S** (instances **C**) | `notes/RESULTS.md` §3 | every certified lens of 5 is checked directly, so 5 does not depend on Lemma C |
| 12 | Claim D: for every M the critically fixed map of Γ_M is a collapsed maximal lens with positive masses, 0<γ<1 | **S** | `notes/COLLAPSED_LENSES.md` §3 | rests on Lodge–Luo–Mukherjee 2022 and Thurston rigidity; two steps not written out |
| 13 | 5N − 1 is attained for every N | **Q** | Lee & Makarov, arXiv:1411.3415, Props 6.4–6.5 | 12 would give an independent proof |
| 14 | Upper bound 5N − 1 | **Q** | An & Evans 2006 §8 | not formalised |
| 15 | γ_M (M ≥ 4) is not of low algebraic degree | **N** (negative search) | `notes/COLLAPSED_LENSES.md` §4 | no relation of degree ≤ 16, coefficients ≤ 10⁶ |

Nothing in this repository has been reviewed by outside experts yet.
