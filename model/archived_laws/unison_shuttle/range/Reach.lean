import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Conditional bounds for one inertial clock. Timed causal propagation and
the integrated stress balances are hypotheses. The last result uses a finite
energy sum on the later cut. It does not assert a continuum limit. -/
namespace Shuttle.Reach

/-- A station event at unknown coordinate time u lies between two reference
readings p,f. A causal station history reaches radius x at reference time t. -/
theorem cone (p f t u x y : ℝ) (outward : y ≤ u-p) (inward : y ≤ f-u)
    (station : x ≤ y + |u-t|) : x ≤ max (t-p) (f-t) := by
  rcases le_total u t with h | h
  · rw [abs_of_nonpos (sub_nonpos.mpr h)] at station
    exact le_trans (by linarith : x ≤ t-p) (le_max_left _ _)
  · rw [abs_of_nonneg (sub_nonneg.mpr h)] at station
    exact le_trans (by linarith : x ≤ f-t) (le_max_right _ _)

/-- The triangular stress average q uses second moments A,B,C at the
beginning, middle and end of an interval of total length d. -/
theorem triangular (A B C E d q r s : ℝ) (pos : 0 < E) (middle : 0 ≤ B)
    (left : A ≤ E*r^2) (right : C ≤ E*s^2)
    (balance : A+C-2*B = E*q*d^2/2) : q*d^2 ≤ 2*(r^2+s^2) := by
  by_contra! bad
  have large := mul_lt_mul_of_pos_left bad pos
  linarith

/-- The uniform average uses the change in the radial momentum moment.
The endpoint inequalities follow from causal flux and confinement. -/
theorem uniform (J K E d q r s : ℝ) (pos : 0 < E)
    (left : -(E*r) ≤ J) (right : K ≤ E*s)
    (balance : K-J = E*q*d) : q*d ≤ r+s := by
  by_contra! bad
  have large := mul_lt_mul_of_pos_left bad pos
  linarith

/-- A common enlargement a on both cuts for a traceless source. -/
theorem extraRadius (d r s a : ℝ) (extra : 0 ≤ a)
    (needed : 1*d ≤ (r+a)+(s+a)) : max 0 ((d-r-s)/2) ≤ a := by
  exact max_le extra (by linarith)

/-- Pointwise bound. m is energy, x the radius, and j the moment of
the energy flux at this location. -/
theorem point (m x j s d : ℝ) (mass : 0 ≤ m) (speed : j ≤ x*m)
    (radius : 0 ≤ s) (time : s < d) :
    m*(d-s)^2 ≤ x^2*m - 2*d*j + d^2*m + (if s < x then m else 0)*(d-s)^2 := by
  have flux := mul_le_mul_of_nonneg_left speed
    (by linarith : 0 ≤ 2*d)
  split
  · linarith [mul_nonneg (sq_nonneg (x-d)) mass]
  · have h : (d-s)^2 ≤ (x-d)^2 := by nlinarith
    linarith [mul_le_mul_of_nonneg_right h mass]

/-- Given the two integrated balances for a conserved traceless source,
its initial second moment bounds the energy still inside radius s.
E is total energy. I and J are initial moments. At the later cut m, x,
j are the energy, radius and radial flux moment of each summand. -/
theorem outside {ι : Type*} (t : Finset ι) (m x j : ι → ℝ)
    (E I J d r s : ℝ) (pos : 0 < E) (radius : 0 ≤ s) (time : s < d)
    (mass : ∀ i ∈ t, 0 ≤ m i) (speed : ∀ i ∈ t, j i ≤ x i*m i)
    (initial : I ≤ E*r^2) (energy : ∑ i ∈ t, m i = E)
    (flux : ∑ i ∈ t, j i = J + d*E)
    (moment : ∑ i ∈ t, (x i)^2*m i = I + 2*d*J + d^2*E) :
    1 - (r/(d-s))^2 ≤ (∑ i ∈ t, if s < x i then m i else 0)/E := by
  have h := Finset.sum_le_sum (s := t) fun i hi =>
    point (m i) (x i) (j i) s d (mass i hi) (speed i hi) radius time
  rw [← Finset.sum_mul, Finset.sum_add_distrib, Finset.sum_add_distrib,
    Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.sum_mul,
    moment, energy, flux] at h
  rw [div_pow, le_div_iff₀ pos, sub_mul, one_mul, div_mul_eq_mul_div,
    sub_le_comm, le_div_iff₀ (sq_pos_of_pos (sub_pos.mpr time))]
  linarith

assert_no_sorry cone
assert_no_sorry triangular
assert_no_sorry uniform
assert_no_sorry extraRadius
assert_no_sorry point
assert_no_sorry outside
#print axioms outside

end Shuttle.Reach
