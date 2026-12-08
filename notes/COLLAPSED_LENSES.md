# Collapsed lenses are critically fixed anti-rational maps

Status: the observations in §2 are computed (code/bases_check.py, M ≤ 10); the argument in §3 is a written proof
sketch that rests on published theorems (Lodge–Luo–Mukherjee 2022, Thurston rigidity) and has not been refereed.
Nothing in this note is formalised.

## 1. Set-up

A lens of N point masses mⱼ > 0 at zⱼ with real external shear γ and source w has images at the solutions of

  z̄ = r(z),  r(z) = w̄ + γ z + Σⱼ mⱼ/(z − zⱼ),

i.e. at the fixed points of the anti-rational map f(z) = conj(r(z)) of degree d = N + 1 (for γ ≠ 0).
A **stationary point** is a zero of r′ (there are 2N of them). We call the lens **collapsed** (for w) when every
stationary point is an image: r(c) = c̄, equivalently f fixes every one of its critical points, i.e. f is a
*critically fixed* anti-rational map.

## 2. What the computations show (M ≤ 10, the collinear family of data/collapsed_bases.json)

For the collapsed collinear symmetric lenses with M = 1, …, 10 masses (source 0):

* the 2M stationary points are exactly the 2M positive-parity images (superattracting fixed points of f);
* following the three fixed internal rays from every stationary point, each ray lands at a repelling fixed point
  (a negative-parity image, or ∞), every landing point receives exactly two rays, and the resulting graph on the
  stationary points (an edge per landing point) is the closed ladder

  E₋–E₊, E₋–T₁, E₋–B₁, E₊–T_{M−1}, E₊–B_{M−1}, Tᵢ–Tᵢ₊₁, Bᵢ–Bᵢ₊₁, Tᵢ–Bᵢ,

  which is the planar dual of **Γ_M = (path v₁…v_M) + two adjacent apexes A, B joined to every vᵢ**
  (M + 2 vertices, 3M edges, 2M triangular faces). Γ_M is 3-connected for M ≥ 2, so the abstract isomorphism
  fixes the plane embedding (Whitney).

## 3. Why this should hold for every M (proof sketch)

**Input (Lodge–Luo–Mukherjee, "Circle packings, kissing reflection groups and critically fixed anti-rational maps",
Forum Math. Sigma 2022, arXiv:2007.03558, Thm 1.1 and §4).** For every simple 2-connected plane graph Γ with d + 1
vertices there is a critically fixed anti-rational map R_Γ of degree d, unique up to Möbius conjugacy, whose
Tischler graph is dual to Γ; R_Γ is topologically conjugate on its Julia set to the Nielsen map of the kissing
reflection group of the circle packing of Γ.

**Claim D.** For Γ = Γ_M, R_Γ is conjugate to a lens map f(z) = conj(γ z + Σⱼ mⱼ/(z − xⱼ)) with 0 < γ < 1, real
xⱼ, all mⱼ > 0 and source 0. Consequently a collapsed maximal lens with M positive masses and shear exists for
every M.

*Sketch.*
1. *Symmetry.* Γ_M has two orientation-reversing automorphisms that fix the edge AB: σ₁ swaps A and B and fixes the
   path; σ₂ reverses the path and fixes A, B. By uniqueness up to Möbius conjugacy (Thurston rigidity for
   postcritically finite maps), each σᵢ is realised by an anti-Möbius involution commuting with R_Γ; both fix the
   repelling fixed point p_AB that corresponds to the edge AB.
2. *Normal form.* Conjugate so that p_AB = ∞ and the two involutions are z ↦ z̄ and z ↦ −z̄. Since ∞ is a simple
   fixed point and not critical, R_Γ = conj(r) with r(z) = γz + β + Σⱼ mⱼ/(z − xⱼ), where the xⱼ are the M finite
   preimages of ∞ (one in each disk of a path vertex). Commuting with z ↦ z̄ forces real coefficients and real
   poles; commuting with z ↦ −z̄ forces r odd, so β = 0 (source 0). ∞ is repelling, so |γ| < 1, and γ ≠ 0.
3. *Signs.* The real axis is the fixed line of σ₁. It contains, in order, E₋, the disks of v₁ … v_M with the
   tangency points between consecutive ones, E₊, and p_AB = ∞; its two ends near ∞ lie in the immediate basins of
   E₋ and E₊. The basin of E₊ is invariant, so r maps large positive reals to large positive reals: γ > 0. The only
   real stationary points are E± (the only faces fixed by σ₁ are ABv₁ and ABv_M), and E₊ ∈ (x_M, ∞) is a local
   extremum of r there; so r has the same sign at both ends of (x_M, ∞), which forces r → +∞ at x_M⁺, i.e. m_M > 0.
   Between consecutive poles r has no stationary point, so it is monotone there and consecutive residues have the
   same sign. Hence every mⱼ > 0.
4. *Count.* f = R_Γ is hyperbolic and postcritically finite, so every fixed point is non-degenerate. For an
   orientation-reversing map of the sphere of degree d the Lefschetz number is 1 − d, with index +1 at each
   attracting and −1 at each repelling fixed point. With 2d − 2 attracting fixed points (the critical points),
   there are 3d − 3 = 3M repelling ones. One of them is ∞, so f has 2M + 3M − 1 = 5M − 1 finite fixed points, and
   none is a pole. So the lens has exactly 5M − 1 images — the An–Evans maximum — without using Lemma C.

**What is not yet rigorous.** Step 1 (realising the graph automorphisms equivariantly) and the order statement in
step 3 (the conjugacy of LLM can be taken σ₁-equivariant, so that the order of fixed points, poles and basins on
the real line is the combinatorial one) are standard-looking but are not written out here. Steps 2 and 4 are
elementary.

**Relation to prior work.** Without shear, maximal lenses (5n − 5 images) were linked to critically fixed maps by
C. M. McKay (PhD thesis, Montana State University 2022, Ch. 5, building on Geyer's classification, arXiv:2006.10788):
every maximal lensing map is quasiconformally conjugate near its Julia set to a critically fixed anti-rational map and
so has a Tischler graph; he constructs new maximal examples and leaves open whether a given cubic Tischler graph comes
from a lensing map, the difficulty being the signs of the residues (the masses). Here, with shear, the collapsed lenses
are critically fixed on the nose, and step 3 is a positivity argument of exactly that kind for the symmetric family
Γ_M. Lee & Makarov (arXiv:1411.3415, Props 6.4–6.5) already prove that 5N − 1 images are
attained for every N with 0 < γ < 1 and positive masses (quasiconformal surgery, non-explicit). Claim D would give
an independent proof through circle packings, and it identifies *which* lens does it: the collapsed lens is the
unique critically fixed map of the graph Γ_N.

## 4. Exact members of the family

| M | γ_M | masses (x = positions) | field | status |
|---|---|---|---|---|
| 1 | 1/2 | 1 at 0 | ℚ | classical (Chang–Refsdal) |
| 2 | 1/√3 | 1 at ±a, a² = √3/2 | ℚ(√3) | **Lean: exactly 9 images** (lean/ShearLens/ExactBinary.lean) |
| 3 | (4+√13)/12 | 1 at 0; (10+4√13)/27 at ±x, x² = (16+4√13)/9 | ℚ(√13) | exact algebra + 100-digit numerics (code/exact_trinary.py) |
| ≥4 | 0.6769791889… (M=4) | numerical | ? | no small algebraic relation found: degree ≤ 16 with coefficients ≤ 10⁶, from 150-digit values; the degree-8 hits with 13-digit coefficients are artefacts (they fail at 160 digits) |

For M = 3 the fixed-point polynomial of r∘r has degree 16: 14 roots are the images and the remaining two, ±1.5784…,
form a real 2-cycle of r (not images). For M = 2 the 9 roots of the (degree-9) fixed-point polynomial are exactly
the 9 images, which is what makes the complete Lean proof short.
