import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Conditional phases on a pair of cyclic assignments. The native records
provide the routes and separate work deposits; they supply no electric character. -/
namespace OPH.CyclicCharge

theorem cycle_offset (p b a t : ℝ) :
    (p+t) + (b+t) - 2*(a+t) = p+b-2*a := by ring

/-- With two equal parent references, the midpoint gives the adjacent-arm
calibration phase at the same setting, including its actual winding. -/
theorem midpoint {p a o : ℝ} (h : 2*(a-o) = p-o) (θ : ℝ) :
    θ*(p+p-2*a) = θ*(p-o) := by
  congr 1
  linarith

/-- Separate parent-plus-two-daughter protocol. The reference has P, P, O.
The phase angles subtract before an ensemble average. -/
theorem daughters {p a b o : ℝ} (balance : a+b=p+o) (θ : ℝ) :
    θ*(p+b-2*a) - θ*(p+p-2*o) = -3*θ*(a-o) := by
  rw [show b = p+o-a by linarith]
  ring

/-- An order-two calibrated adjacent-arm response suffices, independent
of the number of unwrapped turns. Even powers are the whole-unit case. -/
theorem even_phase (z : ℂˣ) (h : z^(2 : ℤ) = 1) (k : ℤ) :
    z ^ (2*k) = 1 := by rw [zpow_mul, h, one_zpow]

theorem odd_phase (z : ℂˣ) (h : z^(2 : ℤ) = 1) (k : ℤ) :
    z ^ (2*k+1) = z := by rw [zpow_add, even_phase z h k, zpow_one, one_mul]

/-- The in-phase loss bounds *all* enrolled exact midpoints. Other
possible daughter charges are unrestricted and contribute nonnegative loss. -/
theorem midpoint_population {ι : Type*} (s : Finset ι)
    (half : ι → Bool) (w v c : ι → ℝ) (vmin r : ℝ)
    (weights : ∀ i ∈ s, 0 ≤ w i) (pos : 0 ≤ vmin) (gain : ∀ i ∈ s, vmin ≤ v i)
    (bound : ∀ i ∈ s, c i ≤ 1) (cal : r ≤ 1) (mid : ∀ i ∈ s, half i = true → c i = r) :
    (∑ i ∈ s, if half i then w i * vmin * (1-r) else 0) ≤
    ∑ i ∈ s, w i * v i * (1-c i) := by
  apply Finset.sum_le_sum
  intro i hi
  cases h : half i with
  | false =>
    simp only [Bool.false_eq_true, ↓reduceIte]
    exact mul_nonneg (mul_nonneg (weights i hi) (le_trans pos (gain i hi)))
      (sub_nonneg.mpr (bound i hi))
  | true =>
    simp only [↓reduceIte, mid i hi h]
    exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (gain i hi) (weights i hi))
      (sub_nonneg.mpr cal)

end OPH.CyclicCharge
