import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Timed

/-- Read the three instantaneous writes. No support, balance or inverse is assumed. -/
theorem recover {a b c x y z : ℝ}
    (h₁ : a = -x/9)
    (h₂ : b = -13*x/54 + y/9)
    (h₃ : c = -137*x/486 + 13*y/54 + z/9) :
    x = -9*a ∧ y = 9*b - 39*a/2 ∧ z = 9*c - 39*b/2 + 233*a/12 := by
  constructor
  · linarith
  constructor <;> linarith

/-- A simultaneous reading of known total. The gain may have either sign. -/
theorem packed {x y S g : ℝ} (gain : g ≠ 0) (total : x + y = S)
    (same : (g*(y-x)/9)^2 = (g*S/9)^2) :
    (x = 0 ∧ y = S) ∨ (x = S ∧ y = 0) := by
  have h : (g*g)*(x*y) = 0 := by
    rw [← total] at same
    linarith only [same]
  rcases mul_eq_zero.mp ((mul_eq_zero.mp h).resolve_left (mul_ne_zero gain gain)) with hx | hy
  · left
    exact ⟨hx, by linarith⟩
  · right
    exact ⟨by linarith, hy⟩

/-- Signed traces read against a fixed independent parent. No total or
return is assumed in either disjunct. -/
theorem endpoints {a b c x y z S : ℝ}
    (h₁ : a = -x/9)
    (h₂ : b = -13*x/54 + y/9)
    (h₃ : c = -137*x/486 + 13*y/54 + z/9)
    (seen : (a = -S/9 ∧ b = -13*S/54 ∧ c = -137*S/486) ∨
            (a = 0 ∧ b = S/9 ∧ c = 7*S/54)) :
    (x = S ∧ y = 0 ∧ z = 0) ∨ (x = 0 ∧ y = S ∧ z = -S) := by
  obtain ⟨hx,hy,hz⟩ := recover h₁ h₂ h₃
  rcases seen with ⟨ha,hb,hc⟩ | ⟨ha,hb,hc⟩
  · left
    exact ⟨by linarith, by linarith, by linarith⟩
  · right
    exact ⟨by linarith, by linarith, by linarith⟩

assert_no_sorry recover
assert_no_sorry packed
assert_no_sorry endpoints

end ReciprocalSeam.Timed
