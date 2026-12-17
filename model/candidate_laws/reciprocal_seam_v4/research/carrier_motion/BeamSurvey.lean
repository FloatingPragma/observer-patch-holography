import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Consequences of the class response and two finite, independently
normalized filters. The exchange and moment identities are checked on
all three probes in test_beam_survey.py. -/
namespace ReciprocalSeamV4.BeamSurvey

noncomputable def gEcho (z : ℝ) : ℝ := 1/4 + 9*z/16
noncomputable def gPulse (z : ℝ) : ℝ := 1/3 - 3*z/10

theorem independent (z : ℝ) :
    gPulse z - 1/3 = -(8/15)*(gEcho z - 1/4) := by
  unfold gPulse gEcho
  ring

theorem split :
    gPulse (1/18) - gPulse (-1/9) = -1/20 ∧
    gEcho (1/18) - gEcho (-1/9) = 3/32 := by
  unfold gPulse gEcho
  constructor <;> ring

/-- The three return weights retain their total as the source changes. -/
theorem mass (z : ℝ) :
    (1+(4/21+3*z/7)) + 2*(2/3)*(1-9*z/8) + (10/21)*(1+9*z/4) = 3 := by
  ring

/-- On the two-dimensional test plane the filtered zero mode has
minimum weight at least one seventh on the full reference split. -/
theorem floor (z : ℝ) (hz : -1/9 ≤ z) : 1/7 ≤ 4/21 + 3*z/7 := by
  linarith

/-- If only one mode lies above .99, take the plane direction
orthogonal to its projection. In that direction, s ≥ r/100. -/
theorem resolution (r s ε : ℝ)
    (hl : 1/7 - (81/49)*ε ≤ r) (hu : s ≤ (162/49)*ε)
    (hgap : r/100 ≤ s) : 7/16281 ≤ ε := by
  linarith

theorem distinguish (r s ε : ℝ)
    (hl : 1/7 - (81/49)*ε ≤ r) (hu : s ≤ (162/49)*ε)
    (herr : ε ≤ 1/10000) : s < r/100 := by
  linarith

/-- Apply this to each quadratic form of a positive spectral weight.
An interior mixture can vanish only in a direction invisible to both
endpoints. The measure identity uses the same time samples. -/
theorem interior (a b x y : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hx : 0 ≤ x) (hy : 0 ≤ y) :
    a*x+b*y=0 ↔ x=0 ∧ y=0 := by
  constructor
  · intro h
    have l : a*x = 0 := by
      linarith [mul_nonneg ha.le hx, mul_nonneg hb.le hy]
    have r : b*y = 0 := by linarith
    exact ⟨(mul_eq_zero.mp l).resolve_left ha.ne',
      (mul_eq_zero.mp r).resolve_left hb.ne'⟩
  · rintro ⟨rfl,rfl⟩
    ring

theorem sameKernel (a b c d x y : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    a*x+b*y=0 ↔ c*x+d*y=0 :=
  (interior a b x y ha hb hx hy).trans (interior c d x y hc hd hx hy).symm

assert_no_sorry independent
assert_no_sorry split
assert_no_sorry mass
assert_no_sorry floor
assert_no_sorry resolution
assert_no_sorry distinguish
assert_no_sorry sameKernel

end ReciprocalSeamV4.BeamSurvey
