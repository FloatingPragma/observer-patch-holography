import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One-sided ceilings, paired radial contractions and shell averages.
The transfer to proper areas, the release law and the radial integrals are
independent hypotheses, derived or qualified separately in NOTE.md. -/
namespace ReciprocalSeam.Shell.Pooled
set_option autoImplicit false

/-- A right derivative suffices for the lower bound. -/
theorem ceiling (s a η C k ea es : ℝ) (density : 0 < η)
    (sat : s + η*a ≤ es) (geometry : a+C*k ≥ -ea) :
    s-es-η*ea ≤ η*C*k := by
  nlinarith [mul_le_mul_of_nonneg_left geometry density.le]

/-- The reverse inequality uses the other side of stationarity. -/
theorem reverseCeiling (s a η C k ea es : ℝ) (density : 0 < η)
    (sat : -es ≤ s + η*a) (geometry : a+C*k ≤ ea) :
    η*C*k ≤ s+es+η*ea := by
  nlinarith [mul_le_mul_of_nonneg_left geometry density.le]

/-- Equal records kill every common local improvement, including a
footprint chosen separately at each age and compared to its own blank. -/
theorem matched {I X : Type*} (source blank : I → X)
    (same : ∀ i, source i = blank i) (f : I → X → ℝ) (i : I) :
    f i (source i) - f i (blank i) = 0 := by simp [same]

theorem silent (k plus minus p e₀ e₁ e₂ : ℝ)
    (tilt : plus+minus-8*k = 6*p)
    (rest : |k| ≤ e₀) (outward : |plus| ≤ e₁) (inward : |minus| ≤ e₂) :
    6*|p| ≤ e₁+e₂+8*e₀ := by
  obtain ⟨_,_⟩ := abs_le.mp rest
  obtain ⟨_,_⟩ := abs_le.mp outward
  obtain ⟨_,_⟩ := abs_le.mp inward
  rcases le_total p 0 with h|h
  · rw [abs_of_nonpos h]
    linarith
  · rw [abs_of_nonneg h]
    linarith

/-- At boost γ, g is γ² and the radial flux f has opposite signs. -/
theorem tilt (g k p plus minus f ep em : ℝ)
    (outward : plus=g*k+(g-1)*p+f) (inward : minus=g*k+(g-1)*p-f)
    (hp : -ep ≤ plus) (hm : -em ≤ minus) :
    -(ep+em) ≤ 2*(g-1)*p+2*g*k := by linarith

/-- With a total upper estimate, integrate the shell inequality against
d log R. L is the logarithmic width and err includes all residuals. -/
theorem outer (L Q M m avg weightedMass err : ℝ)
    (length : 0 < L) (lower : Q ≤ m) (mass : L*m ≤ weightedMass)
    (pool : weightedMass - 4/3*(M-m) ≤ L*(avg+err)) :
    L*Q-4/3*(M-Q) ≤ L*(avg+err) := by
  linarith [mul_le_mul_of_nonneg_left lower length.le]

/-- Weighted, integrated dynamics on a finite set of subintervals.
q and v integrate the mass and the shell reading with different weights.
pot drops out at every interior boundary. -/
theorem telescope (N : ℕ) (pot : ℕ → ℝ) (q v : ℕ → ℝ)
    (cell : ∀ i, i < N → v i = pot i - pot (i+1) - q i) :
    ∑ i ∈ Finset.range N, v i = pot 0 - pot N - ∑ i ∈ Finset.range N, q i := by
  induction N with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ,
      ih (fun i hi => cell i (Nat.lt_succ_of_lt hi)), cell n n.lt_succ_self]
    ring

/-- Survey-only lower bound. The inner allowance includes any violation
of rest positivity or a lower-survey calibration. -/
theorem annulus (J Y L Q m q el eq err : ℝ)
    (pos : 0 < J) (inner : L-el ≤ m) (pair : q ≤ Q+eq)
    (dynamics : (1+J)*m-q ≤ J*(Y+err)) :
    (1+J)*L-Q-((1+J)*el+eq+J*err) ≤ J*Y := by
  nlinarith [mul_le_mul_of_nonneg_left inner (show 0 ≤ 1+J by linarith)]

theorem inward (J Y score error : ℝ)
    (pos : 0 < J) (bound : score-error ≤ J*Y) (margin : error < score) :
    0 < Y := by
  by_contra! h
  linarith [mul_nonpos_of_nonneg_of_nonpos pos.le h]

assert_no_sorry ceiling
assert_no_sorry reverseCeiling
assert_no_sorry matched
assert_no_sorry silent
assert_no_sorry tilt
assert_no_sorry outer
assert_no_sorry telescope
assert_no_sorry annulus
assert_no_sorry inward
end ReciprocalSeam.Shell.Pooled
