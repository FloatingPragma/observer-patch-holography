import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Angular control for crossed tags. The oblique ray and clock
response equations are inputs. The bearing difference z is independent
of the clock drifts in this model. -/

namespace ReciprocalSeam.TagBearing

variable {A B p z c d J C t dx dy zc bc : ℝ}

/-- p is the launch log-sine slope and z is incidence minus launch. -/
theorem angles (hp : p = -c*A - d*B) (hz : z = 8*A/5) (hd : 0 < d) :
    A = 5*z/8 ∧ B = (-p - c*(5*z/8))/d := by
  constructor
  · rw [hz]
    ring
  · rw [eq_div_iff hd.ne', hp, hz]
    ring

/-- Substitute the two angular estimates directly into the clock equations.
The travel coefficient t must be nonzero to identify the common drift. -/
theorem drifts (hp : p = -c*A - d*B) (hz : z = 8*A/5) (hd : 0 < d)
    (ratio : zc = z + dy - dx) (time : bc = J*(A+B) + C*A + t*dx) (ht : t ≠ 0) :
    let a := 5*z/8
    let b := (-p - c*a)/d
    let x := (bc - J*(a+b) - C*a)/t
    dx = x ∧ dy = zc - z + x := by
  obtain ⟨ha, hb⟩ := angles hp hz hd
  have hx : dx = (bc - J*(A+B) - C*A)/t := by
    rw [eq_div_iff ht, time]
    ring
  have hy : dy = zc - z + dx := by
    rw [ratio]
    ring
  rw [ha, hb] at hx
  exact ⟨hx, hy.trans (congrArg (fun u => zc - z + u) hx)⟩

theorem common_iff (μ : ℝ) (hp : p = -c*A - d*B) (hz : z = 8*A/5) (hd : 0 < d) :
    p = -(c+d)*μ ∧ z = 8*μ/5 ↔ A = μ ∧ B = μ := by
  constructor
  · rintro ⟨pμ, zμ⟩
    obtain ⟨ha, hb⟩ := angles hp hz hd
    constructor
    · rw [ha, zμ]
      ring
    · rw [hb, pμ, zμ, div_eq_iff hd.ne']
      ring
  · rintro ⟨ha, hb⟩
    rw [hp, hz, ha, hb]
    exact ⟨by ring, rfl⟩

/-- A common additive log-sine error leaves z fixed but biases B. -/
theorem bearing_bias {e : ℝ} (hp : p = -c*A - d*B + e)
    (hz : z = 8*A/5) (hd : 0 < d) :
    (-p - c*(5*z/8))/d = B - e/d := by
  rw [div_eq_iff hd.ne', sub_mul, div_mul_cancel₀ _ hd.ne', hp, hz]
  ring

assert_no_sorry angles
assert_no_sorry drifts
assert_no_sorry common_iff
assert_no_sorry bearing_bias

end ReciprocalSeam.TagBearing
