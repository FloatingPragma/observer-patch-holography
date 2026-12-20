import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite accounting on the three Knot preparations. This file starts
from the checked witness contractions, endpoint identities or calibrated
ray speed bounds. The receipt checks, quantum interpretation and sampling
bounds are separate. -/
namespace UnisonKnot.Work

/-- An exact dual witness fixes the minimum squared field norm.
Here w = Dᵀv and the first hypothesis follows from Dm = Dw. -/
theorem charge_floor {ι : Type} (s : Finset ι) (w m : ι → ℝ)
    (gauss : ∑ i ∈ s, w i * m i = ∑ i ∈ s, (w i)^2)
    (cost : ∑ i ∈ s, (w i)^2 = 53/10) :
    53/10 ≤ ∑ i ∈ s, (m i)^2 := by
  have h : 0 ≤ ∑ i ∈ s, ((m i)^2 - 2*(w i*m i) + (w i)^2) := by
    apply Finset.sum_nonneg
    intro i _
    nlinarith [sq_nonneg (m i - w i)]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum] at h
  linarith

/-- Even the weaker staggered bound leaves a positive deficit.
Use V₀ < 129/1000 and a conservative lower bound of 0.165. -/
theorem required_release (k cost opening : ℝ)
    (floor : 53/10 ≤ k) (bound : k/18 ≤ cost)
    (initial : opening ≤ 129/1000) : 165/1000 < cost - opening := by
  linarith

/-- Even a nonlocal endpoint price, with distinct opening and
closing conventions, misses one of the two circuit work readings. -/
theorem closed_route {α : Type} (before after : α → ℝ) (a b c d : α)
    (start : a = c) (finish : b = d) :
    5/24 ≤ |before a - after b| ∨ 5/24 ≤ |before c - after d - 5/12| := by
  subst c
  subst d
  by_cases h : 5/24 ≤ before a - after b
  · exact Or.inl (le_trans h (le_abs_self _))
  · right
    exact le_trans (by linarith : 5/24 ≤ -(before a - after b - 5/12)) (neg_le_abs _)

/-- Given the two calibrated speed inequalities and the trace
bounds on the two variances, each setting has this cost floor.
The contrasts may be signed in either direction. -/
theorem two_rays (x y sd st nd nt k : ℝ)
    (doublet : |6*x| ≤ sd) (triplet : |6*y| ≤ st)
    (d : 2*sd^2 ≤ nd) (t : 2*st^2 ≤ nt)
    (trace : nd + nt = 10*k) :
    (36/5)*(x^2+y^2) ≤ k := by
  have u := mul_self_le_mul_self (abs_nonneg _) doublet
  have v := mul_self_le_mul_self (abs_nonneg _) triplet
  rw [abs_mul_abs_self] at u v
  nlinarith

/-- Average across arbitrary settings. No equal strengths assumed. -/
theorem average {ι : Type} (s : Finset ι) (x y k : ι → ℝ) (a b : ℝ)
    (localCost : ∀ i ∈ s, (36/5)*((x i)^2+(y i)^2) ≤ k i)
    (mx : ∑ i ∈ s, x i = s.card * a)
    (my : ∑ i ∈ s, y i = s.card * b) :
    s.card * ((36/5)*(a^2+b^2)) ≤ ∑ i ∈ s, k i := by
  have h : ∑ i ∈ s, ((72/5)*a*x i + (72/5)*b*y i - (36/5)*(a^2+b^2)) ≤
      ∑ i ∈ s, k i := by
    apply Finset.sum_le_sum
    intro i hi
    nlinarith [localCost i hi, sq_nonneg (x i - a), sq_nonneg (y i - b)]
  rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum,
    ← Finset.mul_sum, mx, my, Finset.sum_const, nsmul_eq_mul] at h
  linarith

/-- Four costs from two paths and two exits. With independent prices
per write the interaction vanishes. At least one absolute error is
1/12 or larger. The first price may depend on the full first record.
The second may depend on edge-indexed load words, here equal on the two
routes within each exit. It cannot read back the earlier field. -/
theorem independent_writes (short long free separate : ℝ) :
    1/12 ≤ |short+free-11/12| ∨ 1/12 ≤ |long+free-11/12| ∨
    1/12 ≤ |short+separate-7/12| ∨ 1/12 ≤ |long+separate-11/12| := by
  by_cases a : 1/12 ≤ |short+free-11/12|
  · exact Or.inl a
  by_cases b : 1/12 ≤ |long+free-11/12|
  · exact Or.inr (Or.inl b)
  by_cases c : 1/12 ≤ |short+separate-7/12|
  · exact Or.inr (Or.inr (Or.inl c))
  have ha := (abs_lt.mp (lt_of_not_ge a)).1
  have hb := (abs_lt.mp (lt_of_not_ge b)).2
  have hc := (abs_lt.mp (lt_of_not_ge c)).2
  right
  right
  right
  apply le_trans _ (neg_le_abs _)
  linarith

/-- In this class the two exits determine the coefficient of f·g.
The return follows when its overlap contrast is -1. -/
theorem memory_price (base price : ℝ)
    (free : base - 2*price = 0) (separate : base = 1/3) :
    price = 1/6 ∧ base - price = 1/6 := by
  constructor <;> linarith

assert_no_sorry independent_writes
assert_no_sorry memory_price
assert_no_sorry charge_floor
assert_no_sorry required_release
assert_no_sorry closed_route
assert_no_sorry two_rays
assert_no_sorry average

end UnisonKnot.Work
