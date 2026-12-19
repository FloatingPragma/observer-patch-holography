import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Local four-momentum bookkeeping in units c = 1. Each p is the
projection onto the chosen direction of motion. No incoming radiation. -/
namespace Shuttle.Kicks

noncomputable section

def kick (m v : ℝ) := m*v/(1+v)

/-- Finite sums of future causal outgoing momenta still obey both
projected cone inequalities, including for nonparallel rays. -/
theorem rays {ι : Type*} (s : Finset ι) (e p : ι → ℝ)
    (causal : ∀ i ∈ s, -p i ≤ e i ∧ p i ≤ e i) :
    -(∑ i ∈ s, p i) ≤ ∑ i ∈ s, e i ∧ (∑ i ∈ s, p i) ≤ ∑ i ∈ s, e i := by
  constructor
  · rw [← Finset.sum_neg_distrib]
    exact Finset.sum_le_sum fun i hi => (causal i hi).1
  · exact Finset.sum_le_sum fun i hi => (causal i hi).2

/-- W is the launch recoil, and also the flight momentum v E. -/
theorem flight (m v : ℝ) (hv : 0 < v) :
    v * (m - kick m v) = kick m v := by
  have h : kick m v * (1+v) = m*v := by
    unfold kick
    exact div_mul_cancel₀ _ (by linarith)
  linarith

/-- A single backward launch ray and single forward braking ray attain
the speed and leave strictly positive mass at rest. -/
theorem feasible (m v : ℝ) (hm : 0 < m) (hv : 0 < v) (hs : v < 1) :
    let w := kick m v
    0 < w ∧ w < m-w ∧ 0 < m-2*w ∧
    (m-w)+w = m ∧ v*(m-w)+(-w) = 0 ∧
    (m-2*w)+w = m-w ∧ v*(m-w) = w := by
  have pos : 0 < kick m v := div_pos (mul_pos hm hv) (by linarith)
  have h := flight m v hv
  have moving : 0 < m - kick m v := by
    by_contra! bad
    have := mul_nonpos_of_nonneg_of_nonpos hv.le bad
    linarith
  have := mul_lt_mul_of_pos_right hs moving
  dsimp
  refine ⟨pos, ?_, ?_, ?_, ?_, ?_, h⟩ <;> linarith

/-- A constant four-momentum during flight, and arbitrary launch and
brake emissions with the indicated causal inequalities. U and V are
their total energies, p and q their projected total momenta. -/
theorem minimum (m v E r U V p q : ℝ) (hv : 0 < v) (hs : v < 1)
    (launch : E+U=m) (recoil : v*E+p=0) (first : -p ≤ U)
    (stop : r+V=E) (braking : q=v*E) (last : q ≤ V) :
    kick m v ≤ U ∧ v*E ≤ V ∧ 2*kick m v ≤ m-r := by
  have h := flight m v hv
  have lower : kick m v ≤ U := by
    by_contra! bad
    have := mul_lt_mul_of_pos_left (by linarith : m-kick m v < E) hv
    linarith
  have cap : E ≤ m-kick m v := by linarith
  have := mul_le_mul_of_nonneg_left cap (by linarith : 0 ≤ 1-v)
  exact ⟨lower, by linarith, by linarith⟩

/-- After both launches the two incoming flight momenta meet at the
midpoint. F and B are the forward and backward energies after contact. -/
theorem collision (m n v : ℝ) (hm : 0 < m) (hn : 0 < n)
    (hv : 0 < v) (hs : v < 1) :
    let w := kick m v
    let z := kick n v
    let F := (m+n-2*z)/2
    let B := (m+n-2*w)/2
    0 < F ∧ 0 < B ∧ F+B = (m-w)+(n-z) ∧
    F-B = v*(m-w)-v*(n-z) := by
  have a := (feasible m v hm hv hs).2.2.1
  have b := (feasible n v hn hv hs).2.2.1
  have c := flight m v hv
  have d := flight n v hv
  dsimp
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

assert_no_sorry rays
assert_no_sorry flight
assert_no_sorry feasible
assert_no_sorry minimum
assert_no_sorry collision

end
end Shuttle.Kicks
