/-
The quantity `jac g a z = 1 - |r'(z)|^2` of `ShearLens.ExactBinary` is the Jacobian determinant of the lens map
`lensMap g a : ℂ → ℂ`, viewed as a map ℝ² → ℝ² (real Fréchet derivative), at every point away from the masses.
So the parities of the nine images (four with Jacobian 1, five with Jacobian -2) are those of the actual lens map.
-/
import ShearLens.ExactBinary

open Complex ComplexConjugate

namespace ShearLens

/-- The real Jacobian determinant of the lens map at `z`. -/
noncomputable def realJac (g a z : ℂ) : ℝ :=
  LinearMap.det ((fderiv ℝ (lensMap g a) z : ℂ →L[ℝ] ℂ) : ℂ →ₗ[ℝ] ℂ)

/-- For real `g, a` the lens map is `z ↦ z - conj (r z)`. -/
lemma lensMap_eq {g a : ℂ} (hg : conj g = g) (ha : conj a = a) (z : ℂ) :
    lensMap g a z = z - conj (rMap g a z) := by
  have h := congrArg conj (conj_lensMap hg ha z)
  simp only [Complex.conj_conj, map_sub] at h
  rw [h]

/-- The determinant of the real-linear map `v ↦ v - conj (v * c)` is `1 - |c|^2`. -/
lemma det_id_sub_conj_mul (c : ℂ) :
    LinearMap.det ((ContinuousLinearMap.id ℝ ℂ -
      (Complex.conjCLE : ℂ →L[ℝ] ℂ).comp ((ContinuousLinearMap.toSpanSingleton ℂ c).restrictScalars ℝ) :
        ℂ →L[ℝ] ℂ) : ℂ →ₗ[ℝ] ℂ) = 1 - Complex.normSq c := by
  rw [← LinearMap.det_toMatrix Complex.basisOneI, Matrix.det_fin_two]
  simp [LinearMap.toMatrix_apply, Complex.normSq_apply]
  ring

/-- `jac` is the real Jacobian determinant of the lens map (away from the masses, for real `g, a`). -/
theorem realJac_eq {g a z : ℂ} (hg : conj g = g) (ha : conj a = a) (h1 : z - a ≠ 0) (h2 : z + a ≠ 0) :
    realJac g a z = jac g a z := by
  have hr : HasFDerivAt (rMap g a)
      ((ContinuousLinearMap.toSpanSingleton ℂ (rDeriv g a z)).restrictScalars ℝ) z := by
    exact (hasDerivAt_rMap (g := g) h1 h2).hasFDerivAt.restrictScalars ℝ
  have hc : HasFDerivAt (fun w => conj (rMap g a w))
      ((Complex.conjCLE : ℂ →L[ℝ] ℂ).comp ((ContinuousLinearMap.toSpanSingleton ℂ (rDeriv g a z)).restrictScalars ℝ)) z :=
    (Complex.conjCLE : ℂ →L[ℝ] ℂ).hasFDerivAt.comp z hr
  have hL : HasFDerivAt (lensMap g a)
      (ContinuousLinearMap.id ℝ ℂ -
        (Complex.conjCLE : ℂ →L[ℝ] ℂ).comp ((ContinuousLinearMap.toSpanSingleton ℂ (rDeriv g a z)).restrictScalars ℝ)) z := by
    have hf : lensMap g a = fun w => w - conj (rMap g a w) := funext (lensMap_eq hg ha)
    rw [hf]
    exact (hasFDerivAt_id z).sub hc
  rw [realJac, hL.fderiv, det_id_sub_conj_mul, jac]

section Binary
variable {s a : ℝ}

/-- The real Jacobian of the lens map at the nine images: +1 at z₁..z₄, -2 at z₅..z₉. -/
theorem realJac_images (hs0 : 0 < s) (hs : s ^ 2 = 3) (ha : a ^ 2 = s / 2) :
    (∀ k : Fin 9, k.val < 4 → realJac ((s : ℂ) / 3) a (img s k) = 1) ∧
    (∀ k : Fin 9, 4 ≤ k.val → realJac ((s : ℂ) / 3) a (img s k) = -2) := by
  have har : conj (a : ℂ) = a := Complex.conj_ofReal a
  have nz : ∀ k : Fin 9, img s k - a ≠ 0 ∧ img s k + a ≠ 0 := by
    intro k
    fin_cases k
    exacts [ne_of_D (hD1 hs0 hs ha) (D1_ne hs0 hs ha), ne_of_D (hD2 hs0 hs ha) (D2_ne hs0 hs ha),
      ne_of_D (hD3 hs0 hs ha) (D3_ne hs0 hs ha), ne_of_D (hD4 hs0 hs ha) (D4_ne hs0 hs ha),
      ne_of_D (hD5 hs0 hs ha) (D5_ne hs0 hs ha), ne_of_D (hD6 hs0 hs ha) (D6_ne hs0 hs ha),
      ne_of_D (hD7 hs0 hs ha) (D7_ne hs0 hs ha), ne_of_D (hD8 hs0 hs ha) (D8_ne hs0 hs ha),
      ne_of_D (hD9 hs0 hs ha) (D9_ne hs0 hs ha)]
  constructor
  · intro k hk
    rw [realJac_eq conj_g har (nz k).1 (nz k).2]
    fin_cases k <;> simp at hk
    exacts [jac1 hs0 hs ha, jac2 hs0 hs ha, jac3 hs0 hs ha, jac4 hs0 hs ha]
  · intro k hk
    rw [realJac_eq conj_g har (nz k).1 (nz k).2]
    fin_cases k <;> simp at hk
    exacts [jac5 hs0 hs ha, jac6 hs0 hs ha, jac7 hs0 hs ha, jac8 hs0 hs ha, jac9 hs0 hs ha]

end Binary
end ShearLens

#print axioms ShearLens.realJac_eq
#print axioms ShearLens.realJac_images
