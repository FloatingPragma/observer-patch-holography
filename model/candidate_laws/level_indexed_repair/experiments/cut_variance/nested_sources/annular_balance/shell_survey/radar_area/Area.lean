import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.RadarArea

/-- A finite angular partition of a ray. The right-hand premise is certified
by the static optical metric and the conserved impact parameter. -/
theorem angular_lower {ι : Type*} (steps : Finset ι) (angle length : ι → ℝ)
    (b θ : ℝ) (hb : 0 ≤ b) (coverage : θ ≤ ∑ i ∈ steps, angle i)
    (ray : ∀ i ∈ steps, b * angle i ≤ length i) :
    b * θ ≤ ∑ i ∈ steps, length i := by
  calc
    b * θ ≤ b * ∑ i ∈ steps, angle i := mul_le_mul_of_nonneg_left coverage hb
    _ = ∑ i ∈ steps, b * angle i := Finset.mul_sum ..
    _ ≤ ∑ i ∈ steps, length i := Finset.sum_le_sum ray

/-- Auditable error propagation, in one stationary observer's light-distance units.
The inputs allow uncertain return length, angle, bearing and radial mismatch. -/
theorem radius_interval (r l δ θ s lmin lmax θmin θmax smin : ℝ)
    (hr : 0 ≤ r) (ht : 0 < θmin) (hs : 0 < smin)
    (hθlo : θmin ≤ θ) (hθhi : θ ≤ θmax) (hslo : smin ≤ s)
    (hllo : lmin ≤ l) (hlhi : l ≤ lmax)
    (shortest : l ≤ r * θ + δ) (bearing : r * (θ*s) ≤ l) :
    (lmin - δ)/θmax ≤ r ∧ r ≤ lmax/(θmin*smin) := by
  constructor
  · apply (div_le_iff₀ (lt_of_lt_of_le ht (hθlo.trans hθhi))).2
    have h := mul_le_mul_of_nonneg_left hθhi hr
    linarith
  · apply (le_div_iff₀ (mul_pos ht hs)).2
    have hprod : θmin*smin ≤ θ*s :=
      mul_le_mul hθlo hslo hs.le (ht.le.trans hθlo)
    exact (mul_le_mul_of_nonneg_left hprod hr).trans (bearing.trans hlhi)

/-- A patch on a round shell has area Ωr². -/
theorem area_interval (Ω low r high : ℝ) (hΩ : 0 ≤ Ω) (hl : 0 ≤ low)
    (hlr : low ≤ r) (hrh : r ≤ high) : Ω*low^2 ≤ Ω*r^2 ∧ Ω*r^2 ≤ Ω*high^2 := by
  have hr : 0 ≤ r := hl.trans hlr
  constructor <;> apply mul_le_mul_of_nonneg_left _ hΩ
  · nlinarith [mul_nonneg (sub_nonneg.mpr hlr) (add_nonneg hr hl)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr hrh) (add_nonneg (hr.trans hrh) hr)]

assert_no_sorry angular_lower
assert_no_sorry radius_interval
assert_no_sorry area_interval
end OPH.RadarArea
