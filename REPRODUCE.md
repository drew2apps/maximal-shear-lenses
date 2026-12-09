# Reproducing the results

## Pins

| Component | Version |
|---|---|
| Python | 3.10 or later (tested with 3.12) |
| mpmath | see `requirements.txt` |
| sympy | see `requirements.txt` |
| Lean | `leanprover/lean4:v4.33.1` (`lean/lean-toolchain`) |
| Mathlib | commit `0df444a360eaa60ab8c11dca51a86af692955474` (`lean/lakefile.toml`, `lean/lake-manifest.json`) |

## Steps (from the repository root)

| Step | Command | Time | Checks |
|---|---|---|---|
| 0 | `python3 code/check_manifest.py` | seconds | every file matches `MANIFEST.sha256`, no unlisted files |
| 1 | `python3 code/verify_certificates.py` | ~1 min | ledger row 5: 45 lenses certified from `data/maximal_lenses.json`; exit 0 iff all pass |
| 2 | `python3 code/test_verifier_negative.py` | ~1 min | ledger row 7: 20 forgeries refused, 2 controls accepted |
| 3 | `python3 code/bases_check.py 10` | ~15 min | ledger rows 8, 10: collapse, 5M − 1 images, Tischler graph = ladder, real-axis order (M ≤ 10) |
| 4 | `python3 code/exact_trinary.py` | ~3 min | ledger row 9: exact M = 3 lens |
| 4a | `python3 code/check_benchmark.py` | ~1 min | ledger row 16: every benchmark case re-certified from its exact data |
| 4b | `python3 code/search_bases.py 9 12` | ~3 min | reproduces the M = 9 … 12 bases of `data/collapsed_bases.json` digit for digit (seed 7) |
| 5 | `python3 code/sweep.py --write` | ~20 min | regenerates `data/maximal_lenses.json` and `logs/sweep_run.log` from `data/collapsed_bases.json` (search; floating point) |
| 6 | `cd lean && lake exe cache get && lake build` | ~5 min with the Mathlib cache | ledger rows 1–4 |
| 7 | `cd lean && python3 gen/gen_exact_binary.py /tmp/E.lean && cmp /tmp/E.lean ShearLens/ExactBinary.lean` | ~1 min | the Lean file is exactly what the generator writes |
| 8 | `cd lean && python3 scripts/gen_audit.py && lake env lean scripts/Audit.lean > audit.txt && python3 scripts/check_audit.py audit.txt` | ~1 min | every declaration uses only `propext`, `Classical.choice`, `Quot.sound` |

Step 5 is the untrusted search. Certification (step 1) does not depend on how the data were found. The committed
data were produced by step 5 with Python 3.13 / mpmath 1.3.0; an earlier version of the same search on another
machine (Python 3.10) produced lenses that differ in low-order digits and were also all certified, so byte-identical
reruns across machines are not claimed. Scripts write files only with `--write`; `verify_certificates.py --write`
also writes `data/certificates.json` (every box and enclosure, ~5 MB, not committed).

The continuous-integration workflow `.github/workflows/ci.yml` runs steps 0, 1, 2, 4, 4a, 6, 7 and 8 on every push and uploads `data/certificates.json` (every box and enclosure) as a run artifact.

## What a rerun does not show

* The **An–Evans upper bound** (used for "exactly 5N − 1" in step 1) is quoted, not re-proved. The Lean result
  (step 6) does not need it.
* **Claim D** (collapsed maximal lenses for every M) and **Lemma C** are written arguments; no script checks them.
* Steps 3 and 4 are numerical or mixed exact/numerical evidence, not certificates.
* The base lenses for M = 3 … 8 and 13 … 15 come from searches whose starts were not recorded; `search_bases.py`
  (seed 7) reproduces M = 9 … 12. `bases_check.py` re-checks the stored values, and step 5 uses them as given.

## Where the Lean build was run

The Lean files were compiled with `lake build` on the pinned toolchain and Mathlib commit inside a container on the
author's machine, with module paths mapped to an existing project (`ShearLens.X` → `<project>.Lensing.X`); build log
and axiom audit: `logs/lean_build.log`, `logs/lean_audit.log`. The standalone project in `lean/` is the same source
with its own `lakefile.toml`; it also builds as published on GitHub's runner (CI run 48168826028, commit 35eefea:
`lean` job, including the hardening checks and the axiom audit, in 5 min 20 s; `certificates` job in 48 s).
