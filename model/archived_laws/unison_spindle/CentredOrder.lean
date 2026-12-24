import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Clock offsets cancel in reciprocal comparisons. The order used here
is a hypothesis about first imports, not a measurement of optical travel. -/
namespace Spindle.CentredOrder

/-- An import in each direction by elapsed time at most u. -/
theorem upper {a b a' b' u d : ℝ}
    (ab : a + d ≤ b') (ba : b + d ≤ a')
    (clockA : a' - a ≤ u) (clockB : b' - b ≤ u) : d ≤ u := by
  linarith

/-- An absence in each direction after at least l. Faithful reflection
of the two missing comparisons is essential to the hypotheses. -/
theorem lower {a b a' b' l d : ℝ}
    (ab : b' < a + d) (ba : a' < b + d)
    (clockA : l ≤ a' - a) (clockB : l ≤ b' - b) : l < d := by
  linarith

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The two diagonals are AB and CD. See also Loom.Cutoff.quadrangle. -/
theorem four (a b c d : E) :
    ‖a-b‖^2 + ‖c-d‖^2 ≤ ‖a-c‖^2 + ‖a-d‖^2 + ‖b-c‖^2 + ‖b-d‖^2 := by
  have h := sq_nonneg ‖(a-c)-(d-b)‖
  simp only [norm_sub_sq_real, inner_sub_left, inner_sub_right] at h ⊢
  rw [real_inner_comm b d, real_inner_comm b c] at h
  linarith

/-- The computed integer bounds suffice in any real inner product space. -/
theorem obstruction (a b c d : E) (lo hi : ℝ)
    (diagonals : lo < ‖a-b‖^2 + ‖c-d‖^2)
    (sides : ‖a-c‖^2 + ‖a-d‖^2 + ‖b-c‖^2 + ‖b-d‖^2 ≤ hi)
    (gap : hi ≤ lo) : False := by
  linarith [four a b c d]

/-- L2 homes A=0 B=208 C=104 D=296. Allow every individual optical
step in [9/10, 11/10]. No station has a prescribed starting time. -/
theorem levelTwo (a b c d : E)
    (ab : 22*(9/10:ℝ) < ‖a-b‖) (cd : 22*(9/10:ℝ) < ‖c-d‖)
    (ac : ‖a-c‖ ≤ 13*(11/10:ℝ)) (ad : ‖a-d‖ ≤ 10*(11/10:ℝ))
    (bc : ‖b-c‖ ≤ 10*(11/10:ℝ)) (bd : ‖b-d‖ ≤ 13*(11/10:ℝ)) : False := by
  have h₁ : (22*(9/10:ℝ))^2 < ‖a-b‖^2 := by nlinarith
  have h₂ : (22*(9/10:ℝ))^2 < ‖c-d‖^2 := by nlinarith
  have h₃ : ‖a-c‖^2 ≤ (13*(11/10:ℝ))^2 := by nlinarith [norm_nonneg (a-c)]
  have h₄ : ‖a-d‖^2 ≤ (10*(11/10:ℝ))^2 := by nlinarith [norm_nonneg (a-d)]
  have h₅ : ‖b-c‖^2 ≤ (10*(11/10:ℝ))^2 := by nlinarith [norm_nonneg (b-c)]
  have h₆ : ‖b-d‖^2 ≤ (13*(11/10:ℝ))^2 := by nlinarith [norm_nonneg (b-d)]
  linarith [four a b c d]

/-- A metric lying inside every open arrival bin has precisely the
desired relation at integral lags. -/
theorem bin (k d : ℕ) (r : ℝ) (lo : (d:ℝ) - 1 < r) (hi : r ≤ d) :
    r ≤ k ↔ d ≤ k := by
  constructor
  · intro h
    by_contra hc
    have hk : k+1 ≤ d := Nat.succ_le_of_lt (Nat.lt_of_not_le hc)
    have h' : (k:ℝ)+1 ≤ d := by exact_mod_cast hk
    linarith
  · intro h
    exact hi.trans (by exact_mod_cast h)

assert_no_sorry upper
assert_no_sorry lower
assert_no_sorry four
assert_no_sorry obstruction
assert_no_sorry levelTwo
assert_no_sorry bin

end Spindle.CentredOrder
