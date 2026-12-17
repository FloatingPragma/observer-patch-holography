import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Endpoint prediction on the five-holder strict release. -/
namespace ReciprocalSeamV4.DriftSignal

/-- Sum the divergence over a separated suffix. An oriented face
    with zero divergence cannot give its sole crossing a coefficient. -/
theorem bridge (a b c d : ℝ)
    (last : d = 0) (next : c-d=0)
    (third : b-c=0) (first : a-b=0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 := by
  exact ⟨by linarith, by linarith, by linarith, last⟩

/-- If two alternatives annihilate every retained score difference,
    a nonzero omitted term is a genuine ambiguity. -/
theorem last_term (a x y u v r : ℝ)
    (ha : a ≠ 0) (different : x ≠ y)
    (left : u=r+a*x) (right : v=r+a*y) : u ≠ v := by
  intro eq
  apply different
  apply mul_left_cancel₀ ha
  linarith

/-- Bound the two cross terms and the outside block of a residual.
    The supported block vanishes exactly by the score construction. -/
theorem leak (p q e : ℝ)
    (hq : 0 ≤ q) (hp : 0 ≤ p) (h : p*p ≤ 52 / 10^13)
    (cost : e ≤ (2*p+p*p)*q) : e ≤ 46/10^7*q := by
  have a : p ≤ 229/10^8 := by nlinarith
  have b : 2*p+p*p ≤ 46/10^7 := by linarith
  exact cost.trans (mul_le_mul_of_nonneg_right b hq)

/-- A rate estimate and the separately held frequency. -/
theorem check (err : ℝ)
    (he : err ≤ 1431*(21/10^8)+80*(46/10^7)) :
    err < 76/10^5 := by linarith

assert_no_sorry bridge
assert_no_sorry last_term
assert_no_sorry leak
assert_no_sorry check

end ReciprocalSeamV4.DriftSignal
