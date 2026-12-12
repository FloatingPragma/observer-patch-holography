import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The electric response to a unit opening with zero magnetic difference.
The last two values are available from the terminal electric and magnetic
records. The index counts common updates of the field. -/
namespace ReciprocalSeam.LocalWait

structure Response (p : ℝ → ℕ → ℝ) : Prop where
  zero : ∀ r, p r 0 = 1
  one : ∀ r, p r 1 = 1 - r
  step : ∀ r n, p r (n+2) = (2-r) * p r (n+1) - p r n

variable {p : ℝ → ℕ → ℝ} (hp : Response p)
include hp

theorem energy (r : ℝ) (n : ℕ) :
    (p r (n+1) - p r n)^2 + r * p r (n+1) * p r n = r := by
  induction n with
  | zero => rw [hp.one, hp.zero]; ring
  | succ n ih =>
    rw [hp.step]
    calc
      _ = (p r (n+1) - p r n)^2 + r * p r (n+1) * p r n := by ring
      _ = _ := ih

theorem pair_identity (r : ℝ) (n : ℕ) :
    r * (4 - (p r (n+1) + p r n)^2) = (4-r) * (p r (n+1) - p r n)^2 := by
  linarith only [energy hp r n]

theorem zero_mode (n : ℕ) : p 0 (n+1) = 1 ∧ p 0 n = 1 := by
  induction n with
  | zero => simp [hp.one, hp.zero]
  | succ n ih =>
    exact ⟨by rw [hp.step, ih.1, ih.2]; norm_num, ih.1⟩

theorem pair_le {r : ℝ} (hr : 0 ≤ r) (hu : r ≤ 1) (n : ℕ) :
    p r (n+1) + p r n ≤ 2 := by
  rcases hr.eq_or_lt with h|h
  · subst r
    rw [(zero_mode hp n).1, (zero_mode hp n).2]
    norm_num
  have h₁ : 0 ≤ r * (4 - (p r (n+1) + p r n)^2) := by
    rw [pair_identity hp]
    exact mul_nonneg (by linarith) (sq_nonneg _)
  have h₂ := nonneg_of_mul_nonneg_right h₁ h
  nlinarith only [h₂, sq_nonneg (p r (n+1) + p r n - 2)]

theorem pair_lt {r : ℝ} (hr : 0 ≤ r) (hu : r ≤ 1) (n : ℕ)
    (h : p r (n+1) ≠ 1) : p r (n+1) + p r n < 2 := by
  refine lt_of_le_of_ne (pair_le hp hr hu n) fun he => h ?_
  have id := pair_identity hp r n
  rw [he] at id
  have hz : (4-r) * (p r (n+1) - p r n)^2 = 0 := by linarith only [id]
  have hd := (mul_eq_zero.mp hz).resolve_left (by linarith)
  nlinarith only [hd, he]

omit hp in
/-- A final write subtracts the opening difference. The last magnetic reading
supplies the last electric update, so the previous electric sample is redundant. -/
theorem terminal (x a b : ℝ) :
    2 * (x*b - x) - x*(b-a) = x*(b+a-2) := by ring

/-- The spectral weights are squared projections of the two-seam direction.
The signed local contrast has sign opposite to every nonzero transfer. -/
theorem signed {ι : Type*} (s : Finset ι) (r w : ι → ℝ) (n : ℕ)
    (bounds : ∀ i ∈ s, 0 ≤ r i ∧ r i ≤ 1)
    (weights : ∀ i ∈ s, 0 ≤ w i)
    (active : ∃ j ∈ s, 0 < w j ∧ p (r j) (n+1) ≠ 1)
    {x : ℝ} (hx : x ≠ 0) :
    x * (x * ∑ i ∈ s, w i * (p (r i) (n+1) + p (r i) n - 2)) < 0 := by
  rw [← mul_assoc]
  apply mul_neg_of_pos_of_neg (mul_self_pos.mpr hx)
  have z : (∑ _i ∈ s, (0 : ℝ)) = 0 := by simp
  rw [← z]
  apply Finset.sum_lt_sum
  · intro i hi
    exact mul_nonpos_of_nonneg_of_nonpos (weights i hi)
      (sub_nonpos.mpr (pair_le hp (bounds i hi).1 (bounds i hi).2 n))
  · obtain ⟨i, hi, hw, hn⟩ := active
    exact ⟨i, hi, mul_neg_of_pos_of_neg hw
      (sub_neg.mpr (pair_lt hp (bounds i hi).1 (bounds i hi).2 n hn))⟩

assert_no_sorry energy
assert_no_sorry pair_identity
assert_no_sorry zero_mode
assert_no_sorry pair_le
assert_no_sorry pair_lt
assert_no_sorry terminal
assert_no_sorry signed

end ReciprocalSeam.LocalWait
