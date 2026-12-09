# Collapsed lenses are critically fixed anti-rational maps

Status (tiers as in [LEDGER.md](../LEDGER.md)): §2 is a short written proof [S]; the observations in §4 are computed
[N]; §3 summarises a written proof (full version: paper §5) that rests on published theorems (Lodge–Luo–Mukherjee
2022; Geyer, arXiv:2006.10788v4; Kerékjártó) and has not been checked by a specialist [S]. Nothing in this note is formalised.

## 1. Set-up

A lens of N point masses mⱼ > 0 at zⱼ with real external shear γ and source w has images at the solutions of

  z̄ = r(z),  r(z) = w̄ + γ z + Σⱼ mⱼ/(z − zⱼ),

i.e. at the finite fixed points of the anti-rational map f(z) = conj(r(z)) of degree d = N + 1 (γ ≠ 0). A
**stationary point** is a zero of r′. For γ ≠ 0, ∞ is a simple pole of r, so r has exactly 2d − 2 = 2N critical
points, all finite: the stationary points. The lens is **collapsed** (for w) when every stationary point is an
image, r(c) = c̄; equivalently, f fixes each of its critical points: f is a *critically fixed* anti-rational map.

## 2. Collapsed implies maximal

**Proposition 1.** Let γ ≠ 0 and suppose the 2N stationary points are simple and all images. Then 0 < |γ| < 1 and
the lens has exactly 5N − 1 images, 2N of positive and 3N − 1 of negative parity.

*Proof.* f is critically fixed, hence postcritically finite with every critical point superattracting: f is
hyperbolic. A fixed point of f other than the critical ones cannot be attracting or neutral (an attracting or
parabolic fixed point attracts a critical point, which would then not be fixed, and a hyperbolic map has no
irrationally neutral cycles); so every other fixed point is repelling. In particular ∞, a fixed point with
multiplier of modulus 1/|γ|, is repelling: |γ| < 1. Near a fixed point with f(z) ≈ conj(a·(z − z₀)) + z₀, the
Lefschetz index is the sign of det(I − Df) = 1 − |a|², i.e. +1 at attracting and −1 at repelling fixed points, and
the Lefschetz number of an orientation-reversing map of the sphere of degree d is 1 − d. Hence
2N − n_rep = 1 − (N + 1), n_rep = 3N, and f has 5N fixed points on the sphere. One is ∞; none is a pole of r
(poles map to ∞). So there are exactly 5N − 1 images; the parity of an image is the sign of 1 − |r′|², i.e.
attracting = positive. ∎

This is the counting argument of Khavinson–Neumann (and An–Evans) run in the equality case; it makes maximality of a
collapsed lens a finite algebraic condition. It gives the exact counts for M = 2 (also proved in Lean) and M = 3
(`code/exact_trinary.py`, where collapse is verified exactly over ℚ(√13)).

## 3. A collapsed maximal lens with positive masses for every M

Let Γ_M be the plane graph with vertices v₁, …, v_M (a path) and two apexes A, B, each joined to every vᵢ and to each
other (M + 2 vertices, 3M edges, 2M triangular faces). It is simple and 2-connected, and 3-connected for M ≥ 2.

**Inputs.**
* (LLM) Lodge–Luo–Mukherjee, Forum Math. Sigma 10 (2022) e3, Thm 1.1: for every simple 2-connected plane graph Γ
  with d + 1 vertices there is a critically fixed anti-rational map R_Γ of degree d, unique up to Möbius
  conjugacy, whose Tischler graph T is dual to Γ (faces of T ↔ vertices of Γ, critical points ↔ faces of Γ,
  repelling fixed points ↔ edges of Γ).
* (G1) Geyer, arXiv:2006.10788, Thm 4.3: T is a connected bipartite plane graph whose vertices are the fixed points of
  f; repelling vertices have degree 2; every face U of T is a Jordan domain and f maps U anti-conformally onto
  Ĉ ∖ Ū; in particular each face contains exactly one preimage of every point outside its closure.
* (G2) Geyer, Thm 5.14 (with Cor. 3.10): for an unobstructed (topological) Tischler graph with at least three
  vertices there is an anti-rational map corresponding to it that is symmetric under the graph's full symmetry
  group, the symmetries acting by Möbius and anti-Möbius maps that commute with f.
* (K) Kerékjártó: an orientation-reversing involution of a closed disk is conjugate to a reflection; its fixed set is
  an arc joining two boundary points.

**Theorem D.** For every M ≥ 2, R_{Γ_M} is Möbius-conjugate to a lens map f(z) = conj(γ z + Σⱼ mⱼ/(z − xⱼ)) with
0 < γ < 1, real distinct xⱼ and every mⱼ > 0; by Proposition 1 it is a collapsed lens with source 0 and exactly
5M − 1 images.

The full proof is in the paper, `paper/main.tex` §5 (Theorem 6). It runs in six steps (the paper's Theorem 6 is stated as conditional on these citations):
1. Every face of Γ_M is a triangle, so every critical point is a degree-3 vertex of T and hence simple (G1).
2. (G2) applies: by Geyer Thm 5.9, T is obstructed exactly when two faces share two edges, i.e. the dual graph has a
   double edge. Γ_M is simple, so T is unobstructed; it has 2M critical and 3M repelling vertices (≥ 3).
   The two reflections σ₁ (swap A, B) and σ₂ (reverse the path) are realised by commuting anti-Möbius involutions
   ψ₁, ψ₂ fixing p_AB (G2). Their squares and their commutator fix every critical point, so they are the identity.
3. Normalise p_AB = ∞, ψ₁ = conj and ψ₂ = −conj. This gives real coefficients and an odd r.
4. ∞ = p_AB is a degree-2 vertex of T on the arc crossing edge AB, so only U_A and U_B meet there and ∞ ∉ closure(U_{vⱼ}).
   Each path face U_{vⱼ} maps onto the complement of its closure, so it holds exactly one preimage of ∞. These M
   points and ∞ are all d = M + 1 preimages, so xⱼ ∈ U_{vⱼ}, and it is real because ψ₁ preserves U_{vⱼ}.
5. By Kerékjártó's theorem the fixed circle of ψ₁ crosses each U_{vⱼ} in one arc. Its endpoints are the two
   σ₁-fixed vertices on ∂U_{vⱼ}. Chaining these arcs with the two rays at p_AB gives a Jordan curve inside ℝ̂, so it is
   all of ℝ̂, and E₋ < x₁ < … < x_M < E₊.
6. Invariance of the fixed ray (E₊, ∞) and monotonicity between poles give γ > 0 and every mⱼ > 0.

**Status.** The proof is complete given the cited theorems, but no specialist in anti-holomorphic dynamics has checked
it yet. The check that matters most is that (G2) applies to the dual of Γ_M in the form used.

**Relation to prior work.** Without shear, maximal lenses (5n − 5 images) were linked to critically fixed maps by
C. M. McKay (PhD thesis, Montana State University 2022, Ch. 5, building on Geyer's classification): every maximal
lensing map is quasiconformally conjugate near its Julia set to a critically fixed anti-rational map and so has a
Tischler graph; he constructs new maximal examples and leaves open whether a given cubic Tischler graph comes from a
lensing map, the difficulty being the signs of the residues (the masses). Here, with shear, the collapsed lenses are
critically fixed on the nose, and steps 3–5 settle the signs for the symmetric family Γ_M. Lee & Makarov
(arXiv:1411.3415, Props 6.4–6.5) already prove that 5N − 1 images are attained for every N with 0 < γ < 1 and
positive masses (quasiconformal surgery, non-explicit); Theorem D gives an independent proof and identifies the lens:
the critically fixed map of Γ_N.

## 4. Numerical observations (M ≤ 15)

For the collapsed collinear symmetric lenses of `data/collapsed_bases.json` (source 0):

* the 2M stationary points are the 2M positive-parity images, and the masses are all positive with
  E₋ < x₁ < … < x_M < E₊ on the real axis, as Theorem D predicts;
* following the three fixed internal rays from every stationary point (M ≤ 10, `code/bases_check.py`), each ray
  lands at a repelling fixed point (a negative-parity image, or ∞), every landing point receives exactly two rays,
  and the graph on the stationary points with an edge per landing point is the closed ladder
  E₋–E₊, E₋–T₁, E₋–B₁, E₊–T_{M−1}, E₊–B_{M−1}, Tᵢ–Tᵢ₊₁, Bᵢ–Bᵢ₊₁, Tᵢ–Bᵢ, the planar dual of Γ_M
  (3-connected, so the abstract isomorphism fixes the embedding). So these numerical lenses are the R_{Γ_M} of
  Theorem D.

## 5. Exact members of the family

| M | γ_M | masses (x = positions) | field | status |
|---|---|---|---|---|
| 1 | 1/2 | 1 at 0 | ℚ | classical (Chang–Refsdal) |
| 2 | 1/√3 | 1 at ±a, a² = √3/2 | ℚ(√3) | **Lean: exactly 9 images**, real Jacobians +1 (×4), −2 (×5) |
| 3 | (4+√13)/12 | 1 at 0; (10+4√13)/27 at ±x, x² = (16+4√13)/9 | ℚ(√13) | exact collapse + Proposition 1: exactly 14 images |
| ≥4 | 0.6769791889… (M=4) | numerical | ? | no small algebraic relation found: degree ≤ 16 with coefficients ≤ 10⁶, from 150-digit values; the degree-8 hits with 13-digit coefficients are artefacts (they fail at 160 digits) |

For M = 3 the fixed-point polynomial of r∘r has degree 16: 14 roots are the images and the remaining two, ±1.5784…,
form a real 2-cycle of r (not images). For M = 2 the 9 roots of the degree-9 fixed-point polynomial are exactly the
9 images, which is what makes the complete Lean proof short.
