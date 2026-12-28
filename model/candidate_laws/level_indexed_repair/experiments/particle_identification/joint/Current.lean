import Screen.ElectroweakBreakingComposition

/-! Neutral-current comparison on the standard lepton weights.
The two neutral gauge coordinates have the convention of
`ElectroweakBreakingComposition`. Responses are signed generator coefficients
in a common calibration. The physical right-handed charged lepton is the
conjugate of the left-handed singlet eᶜ in the exterior table. -/
namespace OPH.JointCurrent

open OPH.ElectroweakBreakingComposition

/-- Coupling of a neutral direction (a,b) to weights (T₃,Y). -/
noncomputable def response (g g' a b t₃ y : ℝ) : ℝ := g * a * t₃ + g' * b * y

noncomputable abbrev leftCharged (g g' a b : ℝ) : ℝ := response g g' a b (-1/2) (-1/2)
noncomputable abbrev rightCharged (g g' a b : ℝ) : ℝ := response g g' a b 0 (-1)
noncomputable abbrev leftNeutrino (g g' a b : ℝ) : ℝ := response g g' a b (1/2) (-1/2)

/-- The signed chiral difference and the neutral-lepton response cancel. -/
theorem chiral_difference (g g' a b : ℝ) :
    leftCharged g g' a b - rightCharged g g' a b = -leftNeutrino g g' a b := by
  unfold leftCharged rightCharged leftNeutrino response
  ring

theorem equal_chiral_iff_neutrino_zero (g g' a b : ℝ) :
    leftCharged g g' a b = rightCharged g g' a b ↔ leftNeutrino g g' a b = 0 := by
  have key := chiral_difference g g' a b
  constructor <;> intro h <;> linarith

/-- The zero is exactly the unique line parameter of the existing gauge theorem. -/
theorem neutrino_zero_iff_photon_line (g g' a b : ℝ) (hg : 0 < g) :
    leftNeutrino g g' a b = 0 ↔
      ∃! t : ℝ, (⟨0, 0, a, b⟩ : EWParam) = ⟨0, 0, g' * t, g * t⟩ := by
  rw [← stabilizer_exactly_one_line g g' 1 hg (by norm_num),
    infAction_vacuum_zero_iff g g' 1 hg (by norm_num)]
  change g * a * (1/2) + g' * b * (-1/2) = 0 ↔
    (0 : ℝ) = 0 ∧ (0 : ℝ) = 0 ∧ g' * b = g * a
  simp only [true_and]
  constructor <;> intro h <;> linarith

/-- On any nonzero photon direction the charged response has the sign and
magnitude of minus the common generator coupling times the line coordinate. -/
theorem charged_on_photon (g g' t : ℝ) :
    leftCharged g g' (g' * t) (g * t) = -(g * g' * t) ∧
    rightCharged g g' (g' * t) (g * t) = -(g * g' * t) := by
  constructor <;> simp only [leftCharged, rightCharged, response] <;> ring

theorem charged_nonzero (g g' a b : ℝ) (hg : 0 < g) (hg' : 0 < g')
    (direction : (a, b) ≠ (0, 0)) (dark : leftNeutrino g g' a b = 0) :
    leftCharged g g' a b ≠ 0 ∧ rightCharged g g' a b ≠ 0 := by
  obtain ⟨t, h, _⟩ := (neutrino_zero_iff_photon_line g g' a b hg).mp dark
  have ha : a = g' * t := congrArg EWParam.a3 h
  have hb : b = g * t := congrArg EWParam.b h
  have ht : t ≠ 0 := by
    intro zero
    apply direction
    simp [ha, hb, zero]
  rw [ha, hb]
  obtain ⟨l, r⟩ := charged_on_photon g g' t
  rw [l, r]
  exact ⟨neg_ne_zero.mpr (mul_ne_zero (mul_ne_zero hg.ne' hg'.ne') ht),
    neg_ne_zero.mpr (mul_ne_zero (mul_ne_zero hg.ne' hg'.ne') ht)⟩

end OPH.JointCurrent
