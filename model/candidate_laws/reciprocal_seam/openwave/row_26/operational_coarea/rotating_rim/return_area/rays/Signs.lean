import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The clear path sets the zero. The times and turns of the three
    nontrivial masks enter separately. The ray construction is external. -/
namespace OPH.ReciprocalSeam.RaySigns

def mean (p k y b c : ℝ) := p*y + (1-p)*k*(b+c)

theorem signed (p k y b c : ℝ) (hp : 0 ≤ p) (hq : p ≤ 1) (hk : 0 ≤ k)
    (hy : y ≤ 0) (hb : b ≤ 0) (hc : c ≤ 0) :
    mean p k y b c ≤ 0 := by
  exact add_nonpos (mul_nonpos_of_nonneg_of_nonpos hp hy)
    (mul_nonpos_of_nonneg_of_nonpos (mul_nonneg (sub_nonneg.mpr hq) hk) (add_nonpos hb hc))

theorem contrast (p q k y b c : ℝ) :
    mean q k y b c - mean p k y b c = (q-p)*(y-k*(b+c)) := by
  unfold mean
  ring

/-- If the Y closure is transparent and both spare closures advance
the arrival, the higher-work sample has a relative delay. -/
theorem transverse (p q k b c : ℝ) (hp : p < q) (hk : 0 < k)
    (hb : b < 0) (hc : c < 0) :
    0 < mean q k 0 b c - mean p k 0 b c := by
  rw [contrast]
  exact mul_pos (sub_pos.mpr hp)
    (sub_pos.mpr (mul_neg_of_pos_of_neg hk (add_neg hb hc)))

/-- The sum over three equally rotated mask assignments has a fixed
sign even though a single orientation can reverse the contrast. -/
theorem rotated (p q k y b c : ℝ) :
    (mean q k y b c - mean p k y b c) +
    (mean q k b c y - mean p k b c y) +
    (mean q k c y b - mean p k c y b) = (q-p)*(1-2*k)*(y+b+c) := by
  unfold mean
  ring

/-- The supporting planes at entry and exit have nonnegative
multipliers for the upper crossing. Their sum signs the turn. -/
theorem turn (a b c l r : ℝ) (hl : 0 ≤ l) (hr : 0 ≤ r)
    (entry : b-a=l) (exit : c-b=r) : a ≤ c := by
  linarith

assert_no_sorry signed
assert_no_sorry contrast
assert_no_sorry transverse
assert_no_sorry rotated
assert_no_sorry turn
end OPH.ReciprocalSeam.RaySigns
