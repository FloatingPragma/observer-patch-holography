import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Observable time comparisons for an identified outward and return pair.
The source identity, proper clock conversion and physical propagation rule
must be checked separately. -/

namespace Loom.Returns
noncomputable section

-- Length of the available conformal interval in units of the scale at launch.
def budget (h x : ℝ) := 1 - Real.exp (-h*x)

theorem mono {h x y : ℝ} (hh : 0 < h) (hxy : x ≤ y) :
    budget h x ≤ budget h y := by
  unfold budget
  exact sub_le_sub_left (Real.exp_le_exp.mpr
    (mul_le_mul_of_nonpos_left hxy (neg_nonpos.mpr hh.le))) _

-- An isolated launch sends a nonzero unit. A register that reads just the
-- incoming partner load, before the last redistribution, sees the difference.
theorem read_tag {b k : ℤ} (h : k ≠ 0) (hb : b = 0 ∨ b = 1) :
    (1 + k*b ≠ 1 ↔ b = 1) := by
  rcases hb with rfl | rfl <;> simp [h]

-- Two paths across a fixed comoving separation in one direction.
-- g is the later scale factor divided by the earlier one. w and v
-- are the mean radial speeds weighted by the conformal time element.
theorem leg {g h x y v w : ℝ} (hh : 0 < h) (hx : 0 < x)
    (hw : 0 ≤ w) (order : y ≤ x)
    (travel : w * budget h y = (g*v) * budget h x) :
    g*v ≤ w := by
  have hpos : 0 < budget h x := by
    unfold budget
    exact sub_pos.mpr (Real.exp_lt_one_iff.mpr (mul_neg_of_neg_of_pos (neg_neg_of_pos hh) hx))
  apply le_of_mul_le_mul_right _ hpos
  rw [← travel]
  exact mul_le_mul_of_nonneg_left (mono hh order) hw

-- A and C each record matched gaps between the two pulses, with their
-- own rates. No equality between the two station clocks is required.
-- a is the gap from the first to the second launch at A, c the gap at C.
theorem repeat_bound {h a c x y u v p q r s : ℝ}
    (hh : 0 < h) (hx : 0 < x) (hu : 0 < u) (hp : 0 ≤ p) (hr : 0 ≤ r) (hs : 0 ≤ s)
    (outgap : y-x = c-a) (backgap : v-u = a-c)
    (outward : p * budget h y = (Real.exp (h*a)*q) * budget h x)
    (inward : r * budget h v = (Real.exp (h*c)*s) * budget h u) :
    Real.exp (h*a)*q ≤ p ∨ Real.exp (h*a)*s ≤ r := by
  rcases le_total c a with ca | ac
  · exact Or.inl (leg hh hx hp (by linarith) outward)
  · have grow : Real.exp (h*a) ≤ Real.exp (h*c) :=
      Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left ac hh.le)
    exact Or.inr ((mul_le_mul_of_nonneg_right grow hs).trans
      (leg hh hu hr (by linarith) inward))

theorem no_repeat {h a c x y u v q s : ℝ}
    (hh : 0 < h) (ha : 0 < a) (hx : 0 < x) (hu : 0 < u) (hq : 0 < q) (hs : 0 < s)
    (outgap : y-x = c-a) (backgap : v-u = a-c)
    (outward : q * budget h y = (Real.exp (h*a)*q) * budget h x)
    (inward : s * budget h v = (Real.exp (h*c)*s) * budget h u) : False := by
  have pos : 1 < Real.exp (h*a) := Real.one_lt_exp_iff.mpr (mul_pos hh ha)
  rcases repeat_bound hh hx hu hq.le hs.le hs.le outgap backgap outward inward with ho | hi
  · exact (lt_mul_of_one_lt_left hq pos).not_ge ho
  · exact (lt_mul_of_one_lt_left hs pos).not_ge hi

assert_no_sorry read_tag
assert_no_sorry mono
assert_no_sorry leg
assert_no_sorry repeat_bound
assert_no_sorry no_repeat
end
end Loom.Returns
