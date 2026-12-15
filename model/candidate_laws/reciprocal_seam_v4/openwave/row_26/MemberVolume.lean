import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The reference volume unit is the one with three unit pair contrasts.
These are inequalities on probabilities and on a comparison Gram matrix. -/
namespace ReciprocalSeam.MemberVolume
open Real

noncomputable def h (x : ℝ) := -x * log x
noncomputable def cap (q : ℝ) := h (1-q) + 2*h (q/2)
noncomputable def slope (q : ℝ) := log (1-q) - log (q/2)

theorem support (x y : ℝ) (hx : 0 ≤ x) (hy : 0 < y) :
    h x ≤ -x * log y + y - x := by
  rcases hx.eq_or_lt with rfl | he
  · simp [h, hy.le]
  have hn := mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos hy he)) he.le
  rw [log_div hy.ne' he.ne', mul_sub, mul_sub, mul_div_cancel₀ _ he.ne'] at hn
  unfold h
  linarith

/-- a,b,c are probabilities for zero, one and two lower answers.
b is also the mean squared difference of two lower indicators. -/
theorem member (a b c q : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (total : a+b+c=1) (hq : 0<q) (hu : q<1) :
    h a + h b + h c ≤ cap q + (1-b-q) * slope q := by
  have left := support a (q/2) ha (by linarith)
  have mid := support b (1-q) hb (by linarith)
  have right := support c (q/2) hc (by linarith)
  have eq := congrArg (fun x : ℝ => x*log (q/2)) total
  dsimp only at eq
  unfold cap slope h at *
  linarith

/-- Use any positive q on the rising branch with cap q no larger than
the measured mean entropy, e.g. after subtracting its uncertainty.
The last two hypotheses define squared normalized direct and dual volumes. -/
theorem volume (x y z q H v w : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (hq : 0<q) (hu : q<2/3)
    (average : H ≤ cap q + (1-(x+y+z)/3-q)*slope q)
    (reading : cap q ≤ H) (direct : v^2=x*y*z) (dual : w^2*(x*y*z)=1) :
    v^2 ≤ (1-q)^3 ∧ 1 ≤ w^2*(1-q)^3 := by
  have pos : 0 < slope q := sub_pos.mpr (log_lt_log (by linarith) (by linarith))
  have gap : 0 ≤ 1-(x+y+z)/3-q := by
    by_contra! hn
    linarith [mul_neg_of_neg_of_pos hn pos]
  have pair (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
      0 ≤ (a-b)^2*(a+b+7*c) :=
    mul_nonneg (sq_nonneg _) (by linarith)
  have am : x*y*z ≤ ((x+y+z)/3)^3 := by
    linarith only [pair x y z hx hy hz, pair y z x hy hz hx, pair z x y hz hx hy]
  have bound := am.trans (pow_le_pow_left₀ (by linarith : 0 ≤ (x+y+z)/3)
      (by linarith : (x+y+z)/3 ≤ 1-q) 3)
  constructor
  · exact direct.trans_le bound
  · exact dual.symm.trans_le (mul_le_mul_of_nonneg_left bound (sq_nonneg _))

/-- With an unused edge linking two independent components, for any third
indicator at least one of these two factorizations supplies its triple. -/
theorem triple (a b j aj bj abj : ℝ)
    (factor : (aj = a*j ∧ abj = a*bj) ∨ (bj = b*j ∧ abj = b*aj)) :
    abj = b*aj+a*bj-j*a*b := by
  rcases factor with ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩ <;> ring

assert_no_sorry member
assert_no_sorry volume
assert_no_sorry triple
end ReciprocalSeam.MemberVolume
