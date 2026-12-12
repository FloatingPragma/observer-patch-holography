import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace RayFrequency

/-- a,p,b are the cosines of launch, opening and incidence.
The first factor vanishes at the sharp radius threshold. -/
def slack (a p b u : ℝ) : ℝ :=
  a^2 * (1-p^2) * (1-u^2) - (p-u)^2 * (b^2-a^2)

theorem factors (a p b u : ℝ) :
    slack a p b u = ((b-p*a)*u-(p*b-a)) * (p*b+a-(b+p*a)*u) := by
  unfold slack
  ring

/-- u is obtained from the independently measured frequency ratio:
m = uρ. Only in the small opening regime do we need the angular
inequality. Vanishing of the frequency slack forces angular saturation. -/
theorem frequency {a p b u m ρ : ℝ}
    (ha : 0 < a) (hp : 0 < p) (hb : 0 < b) (hp1 : p < 1)
    (hd : 0 < b-p*a) (hr : 0 < ρ)
    (ray : m = u*ρ)
    (bound : u < p → 0 ≤ slack a p b u) :
    ρ*(p*b-a) ≤ m*(b-p*a) ∧
    (ρ*(p*b-a) = m*(b-p*a) → u < p ∧ slack a p b u = 0) := by
  have gap : 0 < (b-p*a)*p-(p*b-a) := by
    have prod := mul_pos ha (mul_pos (sub_pos.mpr hp1) (show 0 < 1+p by linarith))
    linarith
  have positive : u < p → 0 < p*b+a-(b+p*a)*u := by
    intro h
    have hbp := add_pos hb (mul_pos hp ha)
    linarith [mul_pos hbp (sub_pos.mpr h)]
  have exactgap : m*(b-p*a) - ρ*(p*b-a) = ρ*((b-p*a)*u-(p*b-a)) := by
    rw [ray]
    ring
  constructor
  · have h : 0 ≤ (b-p*a)*u-(p*b-a) := by
      rcases lt_or_ge u p with h | h
      · have hm := bound h
        rw [factors] at hm
        exact nonneg_of_mul_nonneg_left hm (positive h)
      · linarith [mul_nonneg hd.le (sub_nonneg.mpr h)]
    linarith [mul_nonneg hr.le h]
  · intro h
    have hz : (b-p*a)*u-(p*b-a) = 0 :=
      (mul_eq_zero.mp (show ρ*((b-p*a)*u-(p*b-a)) = 0 by linarith)).resolve_left hr.ne'
    have lt : u < p := by
      by_contra! hh
      linarith [mul_nonneg hd.le (sub_nonneg.mpr hh)]
    exact ⟨lt, by rw [factors,hz,zero_mul]⟩

assert_no_sorry factors
assert_no_sorry frequency
end RayFrequency
