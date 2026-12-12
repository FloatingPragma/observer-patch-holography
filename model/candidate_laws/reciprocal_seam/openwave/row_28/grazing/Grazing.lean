import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace Grazing
/-- Differentiate F=(1-x²)G - (qₐ²-x²q²), where G=g² and
(x²q²)'=2x G (1-D). -/
theorem derivative (x G dG D : ℝ) :
    (1-x^2)*dG - 2*x*G + 2*x*G*(1-D) = (1-x^2)*dG - 2*x*G*D := by
  ring

/-- The mean value theorem supplies the secant. R and T are the
two nonnegative terms in the negative derivative of F. -/
theorem comparison {u : ℝ} (F R T : ℝ → ℝ) (h1 : F 1 = 0)
    (secant : ∀ x y, u ≤ x → x < y → y ≤ 1 →
        ∃ t, x < t ∧ t < y ∧ F x - F y = (y-x)*(R t + T t))
    (signs : ∀ t, u < t → t < 1 → 0 ≤ R t ∧ 0 ≤ T t) :
    (∀ x, u ≤ x → x ≤ 1 → 0 ≤ F x) ∧
    (F u = 0 → ∀ x y, u ≤ x → x < y → y ≤ 1 →
      ∃ t, x < t ∧ t < y ∧ R t = 0 ∧ T t = 0) := by
  have hm : ∀ x y, u ≤ x → x ≤ y → y ≤ 1 → F y ≤ F x := by
    intro x y hx h hy
    rcases h.eq_or_lt with eq | lt
    · rw [eq]
    obtain ⟨t,lo,hi,hs⟩ := secant x y hx lt hy
    have p := signs t (hx.trans_lt lo) (hi.trans_le hy)
    apply sub_nonneg.mp
    rw [hs]
    exact mul_nonneg (sub_nonneg.mpr h) (add_nonneg p.1 p.2)
  have low : ∀ x, u ≤ x → x ≤ 1 → 0 ≤ F x :=
    fun x hx h => h1.symm.trans_le (hm x 1 hx h le_rfl)
  refine ⟨low, ?_⟩
  intro eq x y hx h hy
  obtain ⟨t,lo,hi,hs⟩ := secant x y hx h hy
  have p := signs t (hx.trans_lt lo) (hi.trans_le hy)
  have small := hm u x le_rfl hx (h.le.trans hy)
  have nonneg := low y (hx.trans h.le) hy
  have zero : R t + T t ≤ 0 := by
    by_contra! pos
    have := mul_pos (sub_pos.mpr h) pos
    linarith
  exact ⟨t,lo,hi,by linarith,by linarith⟩

assert_no_sorry derivative

/-- s = a²/b², e = sin² β, L = Λ a²/3. -/
theorem scale {s e L : ℝ} (ne : e < 1)
    (ray : e * (1-L) = s-L) : L = (s-e)/(1-e) := by
  apply (eq_div_iff (show 1-e ≠ 0 by linarith)).mpr
  linarith

theorem two_turns {q : ℝ} (h : q = 588/2537) (k : q = 243/344) : False := by
  linarith

assert_no_sorry comparison
assert_no_sorry scale
assert_no_sorry two_turns
end Grazing
