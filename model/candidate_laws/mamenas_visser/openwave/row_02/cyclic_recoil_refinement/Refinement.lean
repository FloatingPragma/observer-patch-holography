import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.CyclicRecoilRefinement

private theorem twice_cos_half_sq (x : ℝ) :
    2 * Real.cos (x / 2) ^ 2 = 1 + Real.cos x := by
  have double := Real.cos_two_mul (x / 2)
  rw [show 2 * (x / 2) = x by ring] at double
  linarith only [double]

/-- The coarse period and the two-step refined period can be compared by
    their independently timed cosine readings in the same full-period unit. -/
theorem refinement_cos_gap {Ec Ef g q : ℝ}
    (coarse : Real.cos Ec = Real.cos g * Real.cos q)
    (fine : Real.cos (Ef / 2) = Real.cos (g / 2) * Real.cos (q / 2)) :
    Real.cos Ec - Real.cos Ef = (1 - Real.cos g) * (1 - Real.cos q) / 2 := by
  have fineFull := (twice_cos_half_sq Ef).symm
  rw [fine] at fineFull
  calc
    Real.cos Ec - Real.cos Ef =
        Real.cos g * Real.cos q - (2 * (Real.cos (g / 2) * Real.cos (q / 2)) ^ 2 - 1) := by
      rw [coarse]
      linarith only [fineFull]
    _ = Real.cos g * Real.cos q -
        ((2 * Real.cos (g / 2) ^ 2) * (2 * Real.cos (q / 2) ^ 2) / 2 - 1) := by
      ring
    _ = (1 - Real.cos g) * (1 - Real.cos q) / 2 := by
      rw [twice_cos_half_sq, twice_cos_half_sq]
      ring

/-- Positive standing and winding angles give a strictly larger refined
    phase when both clocks are read on the principal branch. -/
theorem refining_increases_phase {Ec Ef g q : ℝ}
    (coarse : Real.cos Ec = Real.cos g * Real.cos q)
    (fine : Real.cos (Ef / 2) = Real.cos (g / 2) * Real.cos (q / 2))
    (coarseRange : Ec ∈ Set.Icc 0 Real.pi) (fineRange : Ef ∈ Set.Icc 0 Real.pi)
    (standingRange : g ∈ Set.Ioc 0 Real.pi) (windingRange : q ∈ Set.Ioc 0 Real.pi) :
    Ec < Ef := by
  have zeroRange : (0 : ℝ) ∈ Set.Icc 0 Real.pi := ⟨le_rfl, Real.pi_pos.le⟩
  have standingCos : Real.cos g < 1 := by
    simpa only [Real.cos_zero] using Real.strictAntiOn_cos zeroRange
      ⟨standingRange.1.le, standingRange.2⟩ standingRange.1
  have windingCos : Real.cos q < 1 := by
    simpa only [Real.cos_zero] using Real.strictAntiOn_cos zeroRange
      ⟨windingRange.1.le, windingRange.2⟩ windingRange.1
  have gap := refinement_cos_gap coarse fine
  have positiveGap : 0 < (1 - Real.cos g) * (1 - Real.cos q) / 2 :=
    div_pos (mul_pos (sub_pos.mpr standingCos) (sub_pos.mpr windingCos)) (by norm_num)
  by_contra! order
  have reverseGap := Real.strictAntiOn_cos.antitoneOn fineRange coarseRange order
  linarith only [gap, positiveGap, reverseGap]

/-- At zero winding the coarse and refined periods read the same principal
    standing line. -/
theorem same_rest_line {Ec Ef g : ℝ}
    (coarse : Real.cos Ec = Real.cos g)
    (fine : Real.cos (Ef / 2) = Real.cos (g / 2))
    (coarseRange : Ec ∈ Set.Icc 0 Real.pi) (fineRange : Ef ∈ Set.Icc 0 Real.pi) :
    Ec = Ef := by
  have restCoarse : Real.cos Ec = Real.cos g * Real.cos 0 := by
    simpa only [Real.cos_zero, mul_one] using coarse
  have restFine : Real.cos (Ef / 2) = Real.cos (g / 2) * Real.cos (0 / 2) := by
    simpa only [zero_div, Real.cos_zero, mul_one] using fine
  have gap := refinement_cos_gap restCoarse restFine
  simp only [Real.cos_zero, sub_self, mul_zero, zero_div] at gap
  exact Real.strictAntiOn_cos.injOn coarseRange fineRange (sub_eq_zero.mp gap)

end OPH.MamenasVisser.CyclicRecoilRefinement
