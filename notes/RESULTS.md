# Maximal point lenses with external shear: explicit lenses attaining 5N − 1

Drew Carlson. Research note, 8 December 2026 (UTC). Tiers in brackets refer to [LEDGER.md](../LEDGER.md).

## 1. The question

A lens of N point masses mⱼ > 0 at zⱼ, with real external shear γ (|γ| ≠ 1) and no convergence, has lens equation

  w = z − γ z̄ − Σⱼ mⱼ / (z̄ − z̄ⱼ),   equivalently  z̄ = r(z),  r(z) = w̄ + γz + Σⱼ mⱼ/(z − zⱼ).

An & Evans (2006, §8) proved that there are at most 5N − 1 images (Khavinson–Neumann alone give 5N). Lee & Makarov
(arXiv:1411.3415, Props 6.4–6.5) proved that 5N − 1 is attained for every N with 0 < γ < 1 and positive masses,
by a skinny-ellipse packing and quasiconformal surgery; their lenses are not explicit. Sète, Luce & Liesen (2015)
build maximal lenses without shear by inserting one small mass at a time and remark that an analogous statement
holds with shear.

This note asks for **explicit** maximal lenses with shear, with proofs a reader can check mechanically, and for the
structure behind them.

## 2. Results

**Theorem 1 (exact binary lens) [K].** Let s > 0 with s² = 3, γ = s/3 = 1/√3, and a² = s/2. The lens with unit masses
at ±a, shear γ and source 0 has exactly nine images,

  ±(3+s)/2,  ±i(3−s)/2,  0,  (s/2)(±1 ± i),

and these are distinct. The derivative r′ vanishes at the first four (so every stationary point of r is an image),
equals −s at 0 and s at the last four; the Jacobian determinant of the lens map (proved in Lean to equal 1 − |r′|²)
is +1 at four images and −2 at five.
*Proof in Lean 4 / Mathlib* (`lean/ShearLens/ExactBinary.lean`): eliminating z̄ from z̄ = r(z) and z = r(z̄) gives
a degree-9 polynomial that factors as (2/9)·∏(z − zₖ) over the nine points (certificates found by a generator and
re-checked by `ring`); conversely each point satisfies the equation. The proof does not use the An–Evans bound.

**Theorem 2 (certified maximal lenses) [C].** For each N = 1, …, 45 the lens recorded in `data/maximal_lenses.json`
(positive rational masses, rational 0 < γ < 1, source 0) has at least 5N − 1 distinct images, 2N of positive and
3N − 1 of negative parity; with the An–Evans bound, exactly 5N − 1. *Proof:* for each image a box of radius 10⁻¹³
is shown by the interval Krawczyk test to contain a unique solution; the boxes are disjoint and avoid the masses;
the sign of the Jacobian is constant on each box (`code/verify_certificates.py`, which reads the data as exact
rationals and shares no code with the search). The smallest Jacobian singular value over all images is about
2 × 10⁻⁴, the smallest image separation about 9 × 10⁻⁵: the margins are ~10⁹ box radii.

**Construction.** A lens is *collapsed* if every stationary point c of r (r′(c) = 0) is an image (r(c) = c̄). For
M = 1, …, 15 we found collapsed collinear lenses symmetric about both axes (`data/collapsed_bases.json`) [N]; their
shears γ_M = 0.5, 0.5774, 0.6338, 0.6770, 0.7111, 0.7387, 0.7614, 0.7806, 0.7969, 0.8109, 0.8231, 0.8339, 0.8434,
0.8519, 0.8595 increase towards 1. The masses are close to 1 − x²/a² on an interval, with neighbouring masses
spaced like nearly touching disks. For N, take the base with M = ⌈N/3⌉ masses and add k = N − M masses ε = 10⁻⁸
simultaneously at k of its 2M stationary images (Lemma 4). Every lens of Theorem 2 is certified directly, so
Theorem 2 does not depend on Lemma 4.

**Proposition 3 (exact M = 3) [A + Proposition 5].** γ = (4 + √13)/12, a unit mass at 0 and masses (10 + 4√13)/27 at ±x with
x² = (16 + 4√13)/9, source 0: a collapsed lens with exactly 14 = 5·3 − 1 images. The stationary points are
±2√((4+√13)/3) and the roots c of q(z) = z⁴ + ((8√13 − 32)/3) z² + 16/9; these have |c|² = 4/3, and
r(z) − 4/(3z) = (4+√13) q(z) / (12 z (z² − x²)), so r(c) = 4/(3c) = c̄ exactly; the count then follows from
Proposition 5; the fixed-point polynomial of r∘r has degree 16,
whose two extra roots ±1.5784… form a real 2-cycle of r. For M ≥ 4 no low-degree algebraic expression was found.

**Lemma 4 (simultaneous insertion) [S].** Suppose a lens with M masses has 5M − 1 non-degenerate images of w, and
k of them are simple stationary points c₁, …, c_k (r′(cᵢ) = 0 ≠ r″(cᵢ)). Then for small ε > 0 one can add a mass ε
near each cᵢ, at positions pᵢ = cᵢ + O(ε), to obtain a lens with M + k masses and 5(M + k) − 1 images.
*Sketch.* Near cᵢ put z = pᵢ + √ε v. The local equation is a point lens perturbed by the cubic term √ε (r″/2) v̄²
plus the local source offset δᵢ/√ε; when |δᵢ| < κ ε |r″(cᵢ)| the Einstein ring breaks into six non-degenerate
images, replacing the one at cᵢ (net +5). The inserted masses disturb each other's sources by O(ε), the same order
as the window, so the positions are solved jointly (ηᵢ(pᵢ) = δᵢ, a contraction with Jacobian I + O(ε)); all other
images persist because they are non-degenerate. Inserting the masses one at a time does not work: the stationary
points created next to a new ε-mass sit at distance ~ε^{1/3} with source values ~ε^{1/3}, outside the next window.
*Corollary.* A collapsed maximal M-lens yields maximal lenses for every N ∈ [M, 3M].

**Proposition 5 (collapsed implies maximal) [S, short].** A lens with shear γ ≠ 0 whose 2N stationary points are simple
and are all images has exactly 5N − 1 images (and 0 < |γ| < 1): the map f = conj(r) is then critically fixed and
hyperbolic, and the Lefschetz count gives 3N repelling fixed points besides the 2N critical ones, one of them ∞.
This is the Khavinson–Neumann counting argument in the equality case; it proves Proposition 3's count.

**Theorem 6 (collapsed lenses for every M) [S].** For every M ≥ 2 the critically fixed anti-rational map of the plane
graph Γ_M (a path on M vertices plus two adjacent apexes joined to every path vertex; Lodge–Luo–Mukherjee 2022) is
conjugate to a lens map with 0 < γ < 1 and positive masses on a line, hence (Proposition 5) a collapsed maximal lens.
The proof uses Geyer's symmetric realisation theorem to make the map commute with a reflection, the face structure
of its Tischler graph to place one pole in each path-vertex face on the real axis, and a monotonicity argument along
the real axis for the signs of the masses. For M ≤ 10 the numerical base lenses have exactly this structure (their
Tischler graphs are dual to Γ_M). In the shear-free setting maximal lenses were related to critically fixed maps by
McKay (2022), who left the positivity of the masses as the open difficulty. This gives a second proof of the
Lee–Makarov theorem, with an identified lens for each N. Full proof and what a referee should check:
[COLLAPSED_LENSES.md](COLLAPSED_LENSES.md).

## 3. Over-focused lenses (κ > 1)

For N = 1, 4 = 5·1 − 1 images occur in the fish-tail pockets of An & Evans §7. The insertion mechanism fails for
κ > 1: dividing the lens equation by 1 − κ < 0 turns every mass effectively negative, and a small inserted mass then
removes images (3 or 1 were observed instead of a gain). Whether 5N − 1 is attained for κ > 1 and N ≥ 2 is open here.

## 4. Negative results

* Inserting masses one at a time fails (see Lemma 4).
* Random binary + shear lenses: none of 12,000 sampled stationary points (3,000 lenses) had a 9-image source;
  collapse is a special condition.
* The Riccati relation r′Q = r² − z² holds for the M = 1, 2 collapsed lenses; its β ≠ 0 branch gives γ = M/(M+1)
  but non-physical (negative or complex) masses for M ≥ 2, and the physical collapsed lenses for M ≥ 3 are not of
  Riccati type.
* A Rhie ring with a central mass and shear did no better than without shear (15 images for N = 4).

## 5. Open

1. Referee-level checking of Theorem 6 (the use of Geyer's Thm 5.14 and the real-line order argument).
2. A rigorous write-up of Lemma 4 (only needed for the explicit N ∈ [M, 3M] construction).
3. Kernel-checked certificates for N ≥ 3 (interval enclosures in Lean), or the exact M = 3 lens in Lean.
4. Closed forms or asymptotics of γ_M (1 − γ_M ≈ 0.6/√M numerically).

## References

* J. H. An and N. W. Evans, The Chang–Refsdal lens revisited, MNRAS 369 (2006) 317–334.
* D. Khavinson and G. Neumann, On the number of zeros of certain rational harmonic functions, Proc. AMS 134 (2006).
* S.-Y. Lee and N. Makarov, Sharpness of connectivity bounds for quadrature domains, arXiv:1411.3415.
* O. Sète, R. Luce and J. Liesen, Creating images by adding masses to gravitational point lenses, Gen. Relativ.
  Gravit. 47 (2015) 42.
* R. Lodge, Y. Luo and S. Mukherjee, Circle packings, kissing reflection groups and critically fixed anti-rational
  maps, Forum Math. Sigma 10 (2022) e3; arXiv:2007.03558.
* L. Geyer, Classification of critically fixed anti-rational maps, arXiv:2006.10788.
* C. M. McKay, Critically fixed anti-rational maps, Tischler graphs, and their applications, PhD thesis, Montana State
  University, 2022.
* S. H. Rhie, n-point gravitational lenses with 5(n−1) images, arXiv:astro-ph/0305166.

## Acknowledgement

The searches, certificates, Lean proofs and drafts were developed with Claude (Anthropic), an AI assistant, under the
author's direction; the author is responsible for the content.
