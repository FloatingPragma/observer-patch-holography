import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.StationarityReadout

namespace MV.ConditionedEquilibrium

/-- Two fair sharp tags, vetoed only if the herald opens and their AB sign is negative. -/
theorem dimer_moment :
    let eq : ℚ := 1 - (8/27)*(1/3)
    let ne : ℚ := 1 - (8/27)*(1/2)
    (eq-ne)/(eq+ne) = 2/71 ∧ (eq+ne)/2 = 71/81 := by norm_num

/-- Genuine entropy curvature remains after the positive geometric contribution. -/
theorem certified_margin :
    (0.57:ℚ) < 1/(1+2/71)^2 - 3/8 := by norm_num

/-- A varying edge or a varying within-fiber word has strictly negative second variation. -/
theorem strict_full_word_curvature (q shape fiber : ℝ)
    (s : 0 ≤ shape) (f : 0 ≤ fiber) (nz : 0 < shape ∨ 0 < fiber)
    (cert : q ≤ -((1/(1+2/71)^2) - 3/8)*shape - fiber) : q < 0 := by
  norm_num at cert
  rcases nz with h | h <;> linarith

open scoped Topology in
/-- The strict quadratic bound descends to a same-volume upper ceiling without
    recalibrating the independently frozen price on that path. -/
theorem stationary_on_saturated_chart
    (vol s a : ℝ → ℝ) (η μ ds da : ℝ)
    (fixed : ∀ᶠ x in 𝓝 (0:ℝ), vol x = vol 0)
    (localBound : ∀ᶠ x in 𝓝 (0:ℝ), s x + η*a x - μ*vol x ≤ s 0 + η*a 0 - μ*vol 0)
    (hs : HasDerivAt s ds 0) (ha : HasDerivAt a da 0) :
    ds + η*da = 0 := by
  apply OPH.EinsteinBranch.StationarityReadout.saturated_ceiling_on_fixed_volume_path
    vol s a (fun v ↦ s 0 + η*a 0 + μ*(v-vol 0)) η ds da fixed
  · exact localBound.mono fun x hx ↦ by linarith
  · ring
  · exact hs
  · exact ha

/-- Positive ordinary price and measured entropy surplus force an area deficit. -/
theorem strict_area_response (ds da η : ℝ) (pos : 0 < η) (surplus : 0 < ds)
    (balance : ds + η*da = 0) : da < 0 := by
  by_contra! h
  linarith [mul_nonneg pos.le h]

assert_no_sorry dimer_moment
assert_no_sorry certified_margin
assert_no_sorry strict_full_word_curvature
assert_no_sorry stationary_on_saturated_chart
assert_no_sorry strict_area_response
end MV.ConditionedEquilibrium
