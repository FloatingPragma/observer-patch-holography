import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.CircularSource

/-- An increasing areal radius, a free circular timelike tracer and a null
bearing on the same static shell imply C' = sqrt(f)(1−β²). Here N is the
lapse, C the optical angular radius, p the logarithmic radial-lapse
derivative N'/N, and y=dr/dℓ. The circular radial equation is a premise. -/
theorem circumferential_gradient (C p d y z : ℝ) (radius : y = d+C*p)
    (free : C*p*(1-z) = d*z) : d = y*(1-z) := by
  rw [radius]
  linarith only [free]

/-- Squared quantities use the same unknown intrinsic beat across the
tracers. At the centre Y is squared beats per radian, o is squared orbital
angular frequency in emitter-beat units, and n² is the squared shell lapse.
These two independent measurements remove n². -/
theorem interval_radius (Y o n₂ R₂ z : ℝ) (hn : n₂ ≠ 0) (hz : z < 1)
    (beat : Y*o=n₂*(1-z)) (orbit : o*R₂=n₂*z) : R₂=Y*z/(1-z) := by
  apply (eq_div_iff (by linarith : 1-z≠0)).2
  have h : n₂*(R₂*(1-z)-Y*z)=0 := by linear_combination Y*orbit - R₂*beat
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left hn)

/-- f and R² determine (ν* a r²/c³)², since a r/c² = f z. -/
theorem squared_reading (f R₂ Y k z : ℝ) (hz : z<1)
    (bearing : k=f*(1-z)^2) (radius : R₂=Y*z/(1-z)) :
    f = k/(1-z)^2 ∧ R₂*(f*z)^2 = Y*k^2*z^3/(1-z)^5 := by
  have nonzero : 1-z ≠ 0 := by linarith
  rw [radius,bearing]
  constructor <;> field_simp

/-- A test of the local vacuum algebra uses no numerical mass or G. It
does not enforce a common mass across distinct measured areal radii. -/
theorem vacuum_test (f k z : ℝ) (hz : z<1) (bearing : k=f*(1-z)^2) :
    (1+2*z)*k=(1-z)^2 ↔ f*z=(1-f)/2 := by
  rw [bearing]
  have nonzero : (1-z)^2 ≠ 0 := pow_ne_zero _ (by linarith)
  constructor
  · intro h
    have eq : ((1+2*z)*f-1)*(1-z)^2 = 0 := by linear_combination h
    have eq' := (mul_eq_zero.mp eq).resolve_right nonzero
    linarith only [eq']
  · intro h
    linear_combination 2*(1-z)^2*h

assert_no_sorry circumferential_gradient
assert_no_sorry interval_radius
assert_no_sorry squared_reading
assert_no_sorry vacuum_test
end OPH.CircularSource
