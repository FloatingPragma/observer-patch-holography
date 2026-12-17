import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-!
Finite part of the radius-two test. The primary census and the transmission
experiment in aperture.py check the coefficients used by these implications.
-/
namespace V5Common.Aperture

open Real

/-- The two gates with one shared parent cannot be counted separately. -/
theorem shared (a b : ℝ) : a + (1-a)*b = 1-(1-a)*(1-b) := by ring

/-- Write f n for the sum of the entries of the n-th power of the surviving
transition matrix. Row normalization gives this exact one-step loss. -/
theorem residence (tail f : ℕ → ℝ) (norm : ∀ n, tail n = f n - f (n+1))
    (n : ℕ) : ∑ i ∈ Finset.range n, tail i = f 0 - f n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih, norm]
    ring

/-- Equal exterior launch rates induce flux-weighted entry frequencies. -/
theorem entry_weight (x y a b : ℝ) (h : x+y ≠ 0) :
    (x+y)*((x*a+y*b)/(x+y)) = x*a+y*b := by
  rw [mul_comm, div_mul_cancel₀ _ h]

/-- Full criterion in the four-word cell. Equal tr and equal counted volume
allow independent changes of the two bit frequencies. -/
theorem calibrated (g eta a b : ℝ) (positive : 0 < eta) :
    (∀ x y : ℝ, g*x+eta*(a*x+b*y)=0) ↔ g+eta*a=0 ∧ b=0 := by
  constructor
  · intro h
    constructor
    · simpa using h 1 0
    · have hb : eta*b=0 := by simpa using h 0 1
      exact (mul_eq_zero.mp hb).resolve_left positive.ne'
  · rintro ⟨h,rfl⟩ x y
    linear_combination x*h

/-- Merging one equally weighted pair in each panel removes half a bit at J=0
and two thirds at J=1. -/
theorem external_residual (g b : ℝ) :
    g + ((-g) + b/2 - 2*b/3) = -(b/6) := by ring

/-- A two-to-one cell with unchanged aperture gives a nonzero residual at every gain. -/
theorem equal_flux (a eta : ℝ) : 0 < log 2 + eta*(a-a) := by
  rw [sub_self,mul_zero,add_zero]
  exact Real.log_pos (by norm_num)

/-- Minimum error budget for any calibration depending only on the shared flux. -/
theorem error_floor (a c e : ℝ) (hi : |log 2-a-c| ≤ e) (lo : |0-a-c| ≤ e) :
    log 2/2 ≤ e := by
  rw [abs_le] at hi lo
  linarith [hi.2,lo.1]

assert_no_sorry shared
assert_no_sorry residence
assert_no_sorry entry_weight
assert_no_sorry calibrated
assert_no_sorry external_residual
assert_no_sorry equal_flux
assert_no_sorry error_floor

end V5Common.Aperture
