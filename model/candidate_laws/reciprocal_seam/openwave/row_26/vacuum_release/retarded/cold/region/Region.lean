import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional implications for the matched opening. Blank, scalar gains,
geometric interpretation and calibration must be checked separately. -/
namespace ReciprocalSeam.Region
noncomputable section
set_option autoImplicit false

/-- A common interior moment drops out. An additive prefix does not. -/
theorem compare (a b m i p x y : ℝ)
    (ha : a*x = a^2*m-i+a*p) (hb : b*y = b^2*m-i+b*p) :
    b*y-a*x = (b^2-a^2)*m + (b-a)*p := by
  rw [ha, hb]
  ring

/-- Matching paired slopes leaves a nonzero single-ball difference. -/
theorem moment (r m h x : ℝ) (hm : 0 < m)
    (ha : h = m*r) (hb : r*x = m*(r^2-1/4)) :
    0 < r*(h-x) := by
  rw [ha]
  nlinarith

/-- The common echo velocity cancels from the calibration. -/
theorem cadence (v τ h p w s : ℝ) (hw : w ≠ 0)
    (history : 3*v*τ*s = 2*h*w) (stress : v*s = p*w) :
    3*p*τ = 2*h := by
  apply mul_right_cancel₀ hw
  linear_combination history - 3*τ*stress

/-- Two directions at one common station eliminate its lapse. -/
theorem anisotropy (u v ν d ρ er et : ℝ) (hd : 0 ≤ d) (hp : 0 ≤ ρ)
    (radial : 3*ρ*d-(u/2-ν) ≤ er) (tangent : v/2-ν-ρ*d ≤ et) :
    (v-u)/2 ≤ er+et ∧ (v-u)/2+2*ρ*d ≤ er+et := by
  have h := mul_nonneg hp hd
  constructor <;> linarith

/-- With only the optical readings, the ordinary static relation would
predict a definite mass and a different tangential coefficient. -/
theorem inferred (u v ν d μ : ℝ) (radial : u/2-ν=3*d)
    (tangent : v/2-ν=d) (clock : ν= -μ) (mass : μ=u/2) :
    μ=3*d/2 ∧ u=3*d ∧ v= -d := by
  constructor
  · linarith
  constructor <;> linarith

assert_no_sorry compare
assert_no_sorry moment
assert_no_sorry cadence
assert_no_sorry anisotropy
assert_no_sorry inferred

end
end ReciprocalSeam.Region

namespace ReciprocalSeam.Region
set_option autoImplicit false

/-- g is normalized to four records per pitch. A round trip takes
2 R/c comparisons and reading every k comparisons gives g/(2 k c).
The stress target is π/c. No positive integral fixed k works on this interval. -/
theorem integerPeriod (g p : ℝ) (k : ℕ) (lo : 4*p < g) (hi : g < 6*p)
    : g ≠ 2*p*(k:ℝ) := by
  intro he
  rcases Nat.lt_or_ge k 3 with h | h
  · have hk : (k:ℝ) ≤ 2 := by exact_mod_cast Nat.le_of_lt_succ h
    nlinarith
  · have hk : (k:ℝ) ≥ 3 := by exact_mod_cast h
    nlinarith

assert_no_sorry integerPeriod
end ReciprocalSeam.Region
