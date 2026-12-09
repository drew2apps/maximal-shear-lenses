# Maximal point lenses with external shear

A lens of N point masses with external shear γ has at most **5N − 1** images (An & Evans 2006). This repository
gives **explicit, machine-checked lenses that attain the bound**, and a structural explanation of where they come
from.

What is here, by strength of evidence (full table: [LEDGER.md](LEDGER.md)):

| Result | Evidence |
|---|---|
| **Exact binary lens.** Unit masses at ±a, a² = √3/2, shear γ = 1/√3, source 0: the lens equation has **exactly 9 = 5·2 − 1 solutions**, listed in closed form; 4 of them are the stationary points of the lens map. | Lean 4 + Mathlib, kernel-checked, standard axioms only ([lean/](lean/)). The proof computes the whole solution set; it does not use the An–Evans bound. |
| **Certified maximal lenses for N = 1 … 45.** For each N an explicit lens (positive rational masses, 0 < γ < 1, source 0) with 5N − 1 images. | Interval-arithmetic Krawczyk certificates from exact rational data, checked by an independent verifier ([code/verify_certificates.py](code/verify_certificates.py)); "exactly" uses the An–Evans upper bound. |
| **Exact collapsed lens with three masses** in ℚ(√13): γ = (4+√13)/12, exactly 14 images. | Exact algebra over ℚ(√13) shows every stationary point is an image ([code/exact_trinary.py](code/exact_trinary.py)); the count follows from a Lefschetz argument for collapsed lenses ([notes/COLLAPSED_LENSES.md](notes/COLLAPSED_LENSES.md) §2). |
| **Collapsed lenses = critically fixed anti-rational maps.** A lens whose stationary points are all images has exactly 5M − 1 images. The base lenses' Tischler graphs are dual to the graph Γ_M (a path plus two adjacent apexes), checked for M ≤ 10; a written argument via circle packings (Lodge–Luo–Mukherjee) and symmetry gives a collapsed maximal lens with positive masses for every M. | Computation (M ≤ 10) + written, unrefereed argument ([notes/COLLAPSED_LENSES.md](notes/COLLAPSED_LENSES.md)). |

| **Certified benchmark for microlensing codes.** 38 lens/source cases (planet, planet + moon, two planets, binary star + planet with shear, two maximal lenses), sources up to 10⁻¹⁰ from caustics: complete image sets, parities and magnification enclosures. | Every root of the exact image polynomial certified and classified ([data/benchmark/](data/benchmark/), [code/certified_images.py](code/certified_images.py)). |

**Prior work.** That 5N − 1 is attained for every N (0 < γ < 1, positive masses) was proved by Lee & Makarov
(arXiv:1411.3415, Props 6.4–6.5) by quasiconformal surgery, without explicit lenses. The upper bound is An & Evans
(MNRAS 369, 317, 2006, §8); single-mass insertion is Sète, Luce & Liesen (2015). Without shear, maximal lenses were tied to critically fixed anti-rational maps by McKay (2022, thesis) using Geyer's
classification. What is new here is explicit:
closed-form and certified lenses, a complete formal proof for N = 2, and the link to critically fixed maps and
circle packings. See [notes/RESULTS.md](notes/RESULTS.md) for the full account and references.

## Layout

```
README.md  LEDGER.md  REPRODUCE.md  LICENSE  CITATION.cff  MANIFEST.sha256
code/      search (lensimg, lensinsert, sweep, search_bases), independent verifier, negative tests, base-lens checks,
           exact M=3 lens, certified image solver and benchmark
data/      collapsed_bases.json (base lenses M = 1..15), maximal_lenses.json (N = 1..45), benchmark/ (formats: data/README.md)
lean/      Lean 4 project: ShearLens/ExactBinary.lean (generated, with its generator in lean/gen/), Jacobian.lean, checks, audit
logs/      sweep, verifier, base checks, Lean build and axiom audit
notes/     RESULTS.md (the research note), COLLAPSED_LENSES.md (collapsed ⇒ maximal; critically fixed maps; Theorem D)
paper/     main.tex, main.pdf (draft)
```

## Quick check

```
pip install mpmath sympy
python3 code/verify_certificates.py        # certifies all 45 lenses from data/ (a few minutes)
python3 code/test_verifier_negative.py     # forged certificates are refused
cd lean && lake exe cache get && lake build # the exact binary lens, kernel-checked
```

[REPRODUCE.md](REPRODUCE.md) has the pinned versions and the full recipe.

## Authors

Drew Carlson ([ORCID 0009-0002-2198-2181](https://orcid.org/0009-0002-2198-2181)). Searches, code and formal
proofs were developed with an AI assistant (Claude, Anthropic); see the acknowledgement in
[notes/RESULTS.md](notes/RESULTS.md). The results have not yet been reviewed by outside experts.
