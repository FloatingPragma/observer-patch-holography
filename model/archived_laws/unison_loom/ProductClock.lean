import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra of two clock comparisons. The Gaussian model, angular
detector, sampling of the action and physical clocks are hypotheses. -/
namespace Loom.ProductClock

-- A measured impulse with a nonzero projected force fixes its gain.
theorem kick {b b' v y : ℝ} (ne : v ≠ 0) (a : y=b*v) (c : y=b'*v) :
    b=b' := mul_right_cancel₀ ne (a.symm.trans c)

-- Agreement of two signed determinant axes permits integer windings.
-- A pair with no nontrivial integer relation removes that ambiguity.
theorem drift {x y p d e : ℝ} (period : p ≠ 0) (nz : x ≠ 0)
    (indep : ∀ i j : ℤ, (i:ℝ)*y=(j:ℝ)*x → i=0)
    {m n : ℤ} (a : (d-e)*x=p*(m:ℝ)) (b : (d-e)*y=p*(n:ℝ)) :
    d=e := by
  have h : (m:ℝ)*y=(n:ℝ)*x := by
    apply mul_left_cancel₀ period
    rw [← mul_assoc, ← a, ← mul_assoc p, ← b]
    ring
  have hm := indep m n h
  rw [hm, Int.cast_zero, mul_zero] at a
  exact sub_eq_zero.mp ((mul_eq_zero.mp a).resolve_right nz)

-- The time-dependent weight can have a different value at every step.
theorem interval {m : ℝ} (h : ℝ) (hm : m ≠ 0) : (m*h)*(h/m)=h^2 := by
  field_simp

theorem same_period {a b m n : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hm : m ≠ 0) (hn : n ≠ 0)
    (impulse : m*a=n*b) (turn : a/m=b/n) : a=b := by
  have sq : a^2=b^2 := by
    rw [← interval a hm, ← interval b hn, impulse, turn]
  exact (mul_eq_zero.mp (show (a-b)*(a+b)=0 by nlinarith)).resolve_right
    (by linarith) |> sub_eq_zero.mp

theorem steady {h g : ℝ} (hh : 0 < h)
    (equal : h=h*Real.exp (-g)) : g=0 := by
  have h1 : Real.exp (-g)=1 := mul_left_cancel₀ hh.ne' (by rw [mul_one, ← equal])
  rw [← Real.exp_zero] at h1
  exact neg_eq_zero.mp (Real.exp_injective h1)

-- Adjacent finite log bins must satisfy this order. Infinite tails
-- are retained separately in the numerical relaxation.
theorem transition {a b s g x y : ℝ}
    (first : x ≤ (a+1)*s) (second : b*s ≤ y)
    (rate : y+2*g ≤ x) : 2*g ≤ (a+1-b)*s := by
  linarith

-- Dropping either matching of the two normalization factors destroys
-- identification. These two weights can mimic a constant product clock.
theorem separate_weights {h : ℝ} (b d : ℝ) (hh : h ≠ 0) (hd : d ≠ 0) :
    (b/h)*h=b ∧ h/(h/d)=d := by
  constructor <;> field_simp

assert_no_sorry kick
assert_no_sorry drift
assert_no_sorry interval
assert_no_sorry same_period
assert_no_sorry steady
assert_no_sorry transition
assert_no_sorry separate_weights

end Loom.ProductClock
