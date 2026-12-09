# Data formats

All numbers are decimal strings. The verifier reads them as **exact rationals**: the lens it certifies is the one
with exactly these parameters.

## `collapsed_bases.json` — collapsed collinear base lenses, M = 1 … 15

`{"M": [γ, p₁, p₂, …]}`. The lens has M masses on the real axis, symmetric about 0, shear γ along the real axis,
source 0. The parameters after γ are read by `build()` in `code/sweep.py`:

* **M odd:** a unit mass at 0, then pairs: `[γ, m₁, x₁, m₂, x₂, …]` means masses mₖ at ±xₖ
  ((M − 1)/2 pairs, so M − 1 numbers after γ).
* **M even:** the innermost pair has mass 1 and its position comes first, then further pairs:
  `[γ, x₁, m₂, x₂, m₃, x₃, …]` means unit masses at ±x₁ and masses mₖ at ±xₖ for k ≥ 2 (M − 1 numbers after γ).

Examples: M = 1 is `[0.5]` (a unit mass at 0, γ = 1/2); M = 2 is `[1/√3, (3/4)^{1/4}]` (unit masses at ±(3/4)^{1/4});
M = 3 is `[γ, m, x]` with the closed forms of `code/exact_trinary.py`.

"Collapsed" means every stationary point c of r(z) = γz + Σ mⱼ/(z − xⱼ) is an image, r(c) = c̄
(checked to 10⁻²⁰ by `code/bases_check.py`; exact for M = 1, 2, 3). The pair ordering is the one the search
returned, not sorted by position. M = 1, 2 are closed forms; M = 3 … 8 were found by Levenberg–Marquardt from hand-chosen starts in
exploratory runs that are not in the repository; M = 9 … 12 by `code/search_bases.py` (seed 7, which reproduces
them); M = 13 … 15 by the same method in an extension run whose seeds were not recorded. Every base is re-checked
from the stored numbers by `code/bases_check.py` (M ≤ 10 in the committed log) and used as given by the sweep.

## `maximal_lenses.json` — the certified lenses, N = 1 … 45

`{"N": {...}}` with

| key | meaning |
|---|---|
| `gamma` | external shear (along the real axis), 0 < γ < 1 |
| `masses`, `positions` | N masses and their positions `[x, y]` |
| `source` | `[0, 0]` |
| `images` | 5N − 1 approximate image centres `[x, y]`; the verifier puts a box of radius 10⁻¹³ around each |
| `n_images`, `target`, `all_boxes_certified`, `min_separation`, `min_absJ`, `n_positive`, `krawczyk_box_radius` | the search's own floating-point pre-check (informative; the verifier ignores them) |

Construction (by `code/sweep.py`): base M = ⌈N/3⌉ from `collapsed_bases.json`, plus k = N − M masses 10⁻⁸ placed
simultaneously next to k stationary images of the base.
