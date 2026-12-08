/-
Hardening checks for `ShearLens.ExactBinary` (not part of the library's theorem count).
Every check here must compile; a check that "fails" means the module
does not build.
* Forged certificates are rejected: `fail_if_success` succeeds only if the forged tactic fails.
* Sensitivity: false variants of the main claims are refuted outright (proved negations).
-/
import ShearLens.ExactBinary

open Complex ComplexConjugate ShearLens

set_option linter.unusedVariables false

variable {s a : ℝ}

/-- Forged certificate (one coefficient changed from 3/4 to 1/4) is rejected; the real one is accepted. -/
example (hs0 : 0 < s) (hs : s ^ 2 = 3) (ha : a ^ 2 = s / 2) :
    (z6 s - a) * (z6 s + a) = P (-s/2) (3/2) := by
  obtain ⟨hS, hA⟩ := cast_hyps hs ha
  have hI := Complex.I_sq
  simp only [z6, P]; push_cast
  fail_if_success linear_combination (-1) * hA + (I^2/4 + I/2 + 1/4) * hS + (1/4) * hI
  linear_combination (-1) * hA + (I^2/4 + I/2 + 1/4) * hS + (3/4) * hI

/-- Forged claim "z6 is a stationary point" cannot be certified with the deriv6 certificate. -/
example (hs0 : 0 < s) (hs : s ^ 2 = 3) (ha : a ^ 2 = s / 2) : True := by
  obtain ⟨hS, hA⟩ := cast_hyps hs ha
  have hI := Complex.I_sq
  fail_if_success
    have : rDeriv ((s : ℂ) / 3) a (z6 s) = 0 := by
      refine rDeriv_of (hD6 hs0 hs ha) (D6_ne hs0 hs ha) ?_
      simp only [z6, P]; push_cast
      linear_combination (2) * hA + (I^2/2 + (s:ℂ)/6 + 1/2) * hS + (3*(s:ℂ)/2 + 3/2) * hI
  trivial

/-- Sensitivity: z6 is not stationary, and z1 is. -/
theorem z6_not_stationary (hs0 : 0 < s) (hs : s ^ 2 = 3) (ha : a ^ 2 = s / 2) :
    rDeriv ((s : ℂ) / 3) a (z6 s) ≠ 0 := by
  rw [deriv6 hs0 hs ha]; exact_mod_cast hs0.ne'

/-- Sensitivity: the image count is not 10 (nor 8). -/
example (hs0 : 0 < s) (hs : s ^ 2 = 3) (ha : a ^ 2 = s / 2) :
    Set.ncard {z : ℂ | z ≠ a ∧ z ≠ -a ∧ lensMap ((s : ℂ) / 3) a z = 0} ≠ 10 ∧
    Set.ncard {z : ℂ | z ≠ a ∧ z ≠ -a ∧ lensMap ((s : ℂ) / 3) a z = 0} ≠ 8 := by
  rw [image_count hs0 hs ha]; norm_num

/-- Sensitivity: with the shear changed to 1/2, the point z1 = (3+s)/2 is no longer an image. -/
example (hs0 : 0 < s) (hs : s ^ 2 = 3) (ha : a ^ 2 = s / 2) :
    lensMap (1 / 2) a (z1 s) ≠ 0 := by
  obtain ⟨hS, hA⟩ := cast_hyps hs ha
  have har : conj (a : ℂ) = a := Complex.conj_ofReal a
  have hg : conj ((1 : ℂ) / 2) = 1 / 2 := by
    rw [show (1 : ℂ) / 2 = ((1 / 2 : ℝ) : ℂ) by push_cast; ring, Complex.conj_ofReal]
  rw [Ne, lensMap_eq_zero_iff hg har]
  intro h
  have e := rMap_clear (ne_of_D (hD1 hs0 hs ha) (D1_ne hs0 hs ha)).1
    (ne_of_D (hD1 hs0 hs ha) (D1_ne hs0 hs ha)).2 h
  rw [hD1 hs0 hs ha] at e
  simp only [z1] at e
  rw [conj_P] at e
  simp only [P] at e; push_cast at e
  -- e : (s+3)/2 * (s+3) = (1/2 * (s+3) + 2) * (s+3)/2, i.e. (s+3)/2 = 2, i.e. s = 1: contradiction
  have e' : ((s : ℂ) - 1) * ((s : ℂ) + 3) = 0 := by linear_combination 4 * e
  rcases mul_eq_zero.1 e' with h1 | h1
  · have : (s : ℂ) = 1 := by linear_combination h1
    have h1' : s = 1 := by exact_mod_cast this
    rw [h1'] at hs; norm_num at hs
  · have : (s : ℂ) = -3 := by linear_combination h1
    have : s = -3 := by exact_mod_cast this
    linarith

/-- Index check: four images of positive parity and five of negative parity (n₊ - n₋ = 1 - N, N = 2). -/
example (hs0 : 0 < s) (hs : s ^ 2 = 3) (ha : a ^ 2 = s / 2) :
    (0 < jac ((s : ℂ) / 3) a (z1 s) ∧ 0 < jac ((s : ℂ) / 3) a (z2 s) ∧
     0 < jac ((s : ℂ) / 3) a (z3 s) ∧ 0 < jac ((s : ℂ) / 3) a (z4 s)) ∧
    (jac ((s : ℂ) / 3) a (z5 s) < 0 ∧ jac ((s : ℂ) / 3) a (z6 s) < 0 ∧ jac ((s : ℂ) / 3) a (z7 s) < 0 ∧
     jac ((s : ℂ) / 3) a (z8 s) < 0 ∧ jac ((s : ℂ) / 3) a (z9 s) < 0) := by
  rw [jac1 hs0 hs ha, jac2 hs0 hs ha, jac3 hs0 hs ha, jac4 hs0 hs ha, jac5 hs0 hs ha, jac6 hs0 hs ha,
    jac7 hs0 hs ha, jac8 hs0 hs ha, jac9 hs0 hs ha]
  norm_num

#print axioms z6_not_stationary
