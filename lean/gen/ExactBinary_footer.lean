/-- Every solution of the lens equation away from the masses is one of the nine points. -/
theorem classification @@HYP@@ (z : ℂ) (h1 : z ≠ a) (h2 : z ≠ -a)
    (hL : lensMap ((s : ℂ) / 3) a z = 0) : ∃ k, img s k = z := by
@@PRE@@  have har : conj (a : ℂ) = a := Complex.conj_ofReal a
  rw [lensMap_eq_zero_iff conj_g har] at hL
  have hz1 : z - a ≠ 0 := sub_ne_zero.2 h1
  have hz2 : z + a ≠ 0 := fun h0 => h2 (eq_neg_of_add_eq_zero_left h0)
  have hw1 : conj z - a ≠ 0 := by
    intro h0; apply h1
    have h3 := congrArg conj (sub_eq_zero.1 h0)
    simpa using h3
  have hw2 : conj z + a ≠ 0 := by
    intro h0; apply h2
    have h3 := congrArg conj (eq_neg_of_add_eq_zero_left h0)
    simpa using h3
  have hL2 : z = rMap ((s : ℂ) / 3) a (conj z) := by
    have h3 := congrArg conj hL
    rw [conj_rMap conj_g har] at h3
    simpa using h3
  have hw := rMap_clear hz1 hz2 hL
  have hz := rMap_clear hw1 hw2 hL2
  -- eliminating conj z: an explicit degree-9 polynomial in z vanishes
  have hR : @@R@@ = 0 := by
    linear_combination @@DD@@ ^ 3 * hz - @@H@@ * hw - @@QA@@ * hA - @@QS@@ * hS
  -- and it factors over the nine images
  have hF : (2 / 9 : ℂ) * (z - z1 s) * (z - z2 s) * (z - z3 s) * (z - z4 s) * (z - z5 s)
      * (z - z6 s) * (z - z7 s) * (z - z8 s) * (z - z9 s) = 0 := by
    simp only [z1, z2, z3, z4, z5, z6, z7, z8, z9, P]; push_cast
    linear_combination hR - @@FA@@ * hA - @@FS@@ * hS - @@FI@@ * hI
  simp only [mul_eq_zero, sub_eq_zero] at hF
  rcases hF with (((((((((h | h) | h) | h) | h) | h) | h) | h) | h) | h)
  · norm_num at h
  · exact ⟨0, h.symm⟩
  · exact ⟨1, h.symm⟩
  · exact ⟨2, h.symm⟩
  · exact ⟨3, h.symm⟩
  · exact ⟨4, h.symm⟩
  · exact ⟨5, h.symm⟩
  · exact ⟨6, h.symm⟩
  · exact ⟨7, h.symm⟩
  · exact ⟨8, h.symm⟩

/-- The image set of the lens is exactly the nine explicit points. -/
theorem image_set @@HYP@@ :
    {z : ℂ | z ≠ a ∧ z ≠ -a ∧ lensMap ((s : ℂ) / 3) a z = 0} = Set.range (img s) := by
  ext z
  constructor
  · rintro ⟨h1, h2, hL⟩
    exact classification hs0 hs ha z h1 h2 hL
  · rintro ⟨k, rfl⟩
    fin_cases k
    exacts [image1 hs0 hs ha, image2 hs0 hs ha, image3 hs0 hs ha, image4 hs0 hs ha,
      image5 hs0 hs ha, image6 hs0 hs ha, image7 hs0 hs ha, image8 hs0 hs ha, image9 hs0 hs ha]

/-- The nine images are pairwise distinct. -/
theorem img_injective (hs0 : 0 < s) (hs : s ^ 2 = 3) : Function.Injective (img s) := by
  have b1 : (17 / 10 : ℝ) < s := by nlinarith
  have b2 : s < 18 / 10 := by nlinarith
  intro i j h
  rw [img_eq, img_eq] at h
  obtain ⟨h1, h2⟩ := P_inj h
  fin_cases i <;> fin_cases j <;> first
    | rfl
    | (exfalso; norm_num [xs, ys] at h1; done)
    | (exfalso; norm_num [xs, ys] at h2; done)
    | (exfalso; norm_num [xs, ys] at h1 h2; linarith)

/-- Exactly nine images: `5 N - 1` with `N = 2`. -/
theorem image_count @@HYP@@ :
    Set.ncard {z : ℂ | z ≠ a ∧ z ≠ -a ∧ lensMap ((s : ℂ) / 3) a z = 0} = 9 := by
  classical
  have hr : Set.range (img s) = ↑(Finset.univ.image (img s)) := by
    rw [Finset.coe_image, Finset.coe_univ, Set.image_univ]
  rw [image_set hs0 hs ha, hr, Set.ncard_coe_finset,
    Finset.card_image_of_injective _ (img_injective hs0 hs)]
  simp

/-- Non-vacuity: the hypotheses are satisfiable (s = √3, a = √(√3/2)). -/
theorem hyps_satisfiable : ∃ s a : ℝ, 0 < s ∧ s ^ 2 = 3 ∧ a ^ 2 = s / 2 ∧ 0 < a :=
  ⟨Real.sqrt 3, Real.sqrt (Real.sqrt 3 / 2), by positivity, Real.sq_sqrt (by norm_num),
    Real.sq_sqrt (by positivity), by positivity⟩

end Binary
end ShearLens

#print axioms ShearLens.image_set
#print axioms ShearLens.image_count
#print axioms ShearLens.jac1
#print axioms ShearLens.jac6
#print axioms ShearLens.hasDerivAt_rMap
#print axioms ShearLens.hyps_satisfiable
