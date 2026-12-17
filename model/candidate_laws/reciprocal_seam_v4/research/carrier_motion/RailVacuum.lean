import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebraic implications of matched surface spectra, clock and entropy comparisons. -/
namespace ReciprocalSeamV4.RailVacuum

theorem opticalRatio (U g w d₀ d₁ : ℝ)
    (pos : 0 < U) (mono : d₀ = 2 - 2*g - 2*w*U) (dip : d₁ = d₀-2*U) :
    (d₀-d₁)/2 = U ∧ (2-2*g-d₀)/(d₀-d₁) = w := by
  rw [dip, mono]
  have h : (2-2*g-2*w*U)-(2-2*g-2*w*U-2*U) ≠ 0 := by linarith
  constructor
  · ring
  · apply (div_eq_iff h).2
    ring

theorem secondShell (z k w u q : ℝ) (diff : k ≠ 1)
    (pair : k*(1-2*w-q) = z^2*(1-2*u)-q) :
    q = (z^2*(1-2*u)-k*(1-2*w))/(1-k) := by
  apply (eq_div_iff (by exact sub_ne_zero.mpr (Ne.symm diff))).2
  linarith

theorem horizonDifference (x y h m n : ℝ)
    (before : 2*m = x*(1-h*x^2)) (after : 2*n = y*(1-h*y^2)) :
    2*(n-m) = (x-y)*(h*(x^2+x*y+y^2)-1) := by
  linarith

theorem localChange (a b R m n q : ℝ)
    (before : R*a^2 = R*(1-q)-2*m)
    (after : R*b^2 = R*(1-q)-2*n) :
    R*(a-b)*(a+b) = 2*(n-m) := by
  linarith

/-- P is pi. A positive cosmological area loss is a negative change of area. -/
theorem secant (x y a b R P D B : ℝ) (nd : D ≠ 0)
    (radius : R*(a-b)*(a+b) = (x-y)*D)
    (temp : B*D = P*(x+y)*(a+b)) :
    4*P*(x^2-y^2) = 4*B*(R*(a-b)) := by
  apply mul_right_cancel₀ nd
  calc
    _ = 4*P*(x+y)*((x-y)*D) := by ring
    _ = 4*(P*(x+y)*(a+b))*(R*(a-b)) := by rw [← radius]; ring
    _ = _ := by rw [← temp]; ring

theorem responseResidual (B η E L s area t r : ℝ)
    (geom : area = -4*B*L)
    (therm : -t ≤ s-B*E ∧ s-B*E ≤ t)
    (balance : -r ≤ s+η*area ∧ s+η*area ≤ r) :
    -(t+r) ≤ B*(4*η*L-E) ∧ B*(4*η*L-E) ≤ t+r := by
  rw [geom] at balance
  constructor <;> linarith

theorem predictedChange (w v a b q d : ℝ)
    (before : a^2 = 1-2*w-q) (after : b^2 = 1-2*v-q) (budget : d = a-b) :
    v-w = a*d-d^2/2 := by
  rw [budget]
  linarith

assert_no_sorry opticalRatio
assert_no_sorry secondShell
assert_no_sorry horizonDifference
assert_no_sorry localChange
assert_no_sorry secant
assert_no_sorry responseResidual
assert_no_sorry predictedChange

end ReciprocalSeamV4.RailVacuum
