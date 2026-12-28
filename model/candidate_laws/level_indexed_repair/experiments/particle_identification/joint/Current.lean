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

/-- A weak component with weights (t,y−t) couples through the neutral doublet
component to a weak singlet of hypercharge y. The unknown y cancels. -/
theorem linked_weights (g g' a b t y : ℝ) :
    response g g' a b t (y-t) - response g g' a b 0 y = t*(g*a - g'*b) := by
  unfold response
  ring

/-- Difference of two reduced rates after absorbing the sign of the
isospin step into the right-hand amplitude. -/
noncomputable def rateDifference (r d : ℝ) : ℝ := (r+d)^2-r^2

theorem two_rate_identity (r s d : ℝ) :
    (rateDifference r d - rateDifference s d)*(r+s) = 2*d*(r^2-s^2) := by
  unfold rateDifference
  ring

theorem distinct_rates_force_zero_step {r s d : ℝ}
    (hr : rateDifference r d = 0) (hs : rateDifference s d = 0)
    (gap : r^2 ≠ s^2) : d = 0 := by
  have h := two_rate_identity r s d
  rw [hr, hs] at h
  have prod : (2*d)*(r^2-s^2)=0 := by linarith
  rcases mul_eq_zero.mp prod with hzero | hzero
  · linarith
  · exact (gap (sub_eq_zero.mp hzero)).elim

/-- Equal chiral rates on two probes with different right-hand reduced
rates select the unbroken electroweak field direction. -/
theorem rate_only_photon_line {g g' a b r s : ℝ} (hg : 0 < g)
    (one : rateDifference r ((g*a-g'*b)/2) = 0)
    (two : rateDifference s ((g*a-g'*b)/2) = 0) (gap : r^2 ≠ s^2) :
    ∃! t : ℝ, (⟨0,0,a,b⟩ : EWParam) = ⟨0,0,g'*t,g*t⟩ := by
  apply (neutrino_zero_iff_photon_line g g' a b hg).mp
  have h := distinct_rates_force_zero_step one two gap
  unfold leftNeutrino response
  linarith

theorem finite_rate_error {r s d e f : ℝ}
    (hr : |rateDifference r d| ≤ e) (hs : |rateDifference s d| ≤ f) :
    |2 * d| * |r^2 - s^2| ≤ (e + f) * (|r| + |s|) := by
  have h : |rateDifference r d - rateDifference s d| ≤ e+f := by
    rw [sub_eq_add_neg]
    exact (abs_add_le ..).trans (add_le_add hr (by simpa using hs))
  calc
    _ = |(rateDifference r d - rateDifference s d)*(r+s)| := by
      rw [two_rate_identity]
      exact (abs_mul _ _).symm
    _ = _ := abs_mul _ _
    _ ≤ (e+f)*(|r|+|s|) := mul_le_mul h (abs_add_le ..) (abs_nonneg _)
      (le_trans (abs_nonneg _) h)

end OPH.JointCurrent
