import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Distinguishing two source preparations using their joint boundary panel.
The conditional meter may use private randomness. Total variation concerns
the whole panel, including shared detector copies and missing readings. -/

open scoped BigOperators
namespace ReciprocalSeam.BoundaryFlux

variable {X Y : Type*} [Fintype X] [Fintype Y]

noncomputable def tv (p q : X → ℝ) : ℝ := (∑ x, |p x - q x|) / 2

theorem common_weight (p q : X → ℝ) (hp : ∑ x, p x = 1) (hq : ∑ x, q x = 1) :
    ∑ x, min (p x) (q x) = 1 - tv p q := by
  have point (x : X) : 2 * min (p x) (q x) = p x + q x - |p x - q x| := by
    rcases le_total (p x) (q x) with h | h
    · rw [min_eq_left h, abs_of_nonpos (sub_nonpos.mpr h)]
      ring
    · rw [min_eq_right h, abs_of_nonneg (sub_nonneg.mpr h)]
      ring
  have h := Finset.sum_congr (s₁ := Finset.univ) rfl (fun x _ => point x)
  rw [← Finset.mul_sum, Finset.sum_sub_distrib, Finset.sum_add_distrib, hp, hq] at h
  unfold tv
  linarith

private theorem risk_sum (p q a b : X → ℝ) (gap : ℝ) (hp : ∀ x, 0 ≤ p x)
    (hq : ∀ x, 0 ≤ q x) (ha : ∀ x, 0 ≤ a x) (hb : ∀ x, 0 ≤ b x)
    (hgap : ∀ x, gap ≤ a x + b x) :
    (∑ x, min (p x) (q x)) * gap ≤ (∑ x, p x * a x) + ∑ x, q x * b x := by
  rw [Finset.sum_mul, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro x _
  calc
    _ ≤ min (p x) (q x) * (a x + b x) :=
      mul_le_mul_of_nonneg_left (hgap x) (le_min (hp x) (hq x))
    _ = _ := mul_add _ _ _
    _ ≤ _ := add_le_add (mul_le_mul_of_nonneg_right (min_le_left _ _) (ha x))
      (mul_le_mul_of_nonneg_right (min_le_right _ _) (hb x))

/-- Every binary decision, including random guessing conditional on the panel,
has equal-prior error at least (1 − TV)/2. -/
theorem decision_error (p q choose : X → ℝ) (hp : ∀ x, 0 ≤ p x) (hq : ∀ x, 0 ≤ q x)
    (np : ∑ x, p x = 1) (nq : ∑ x, q x = 1) (hchoose : ∀ x, 0 ≤ choose x ∧ choose x ≤ 1) :
    (1 - tv p q) / 2 ≤ ((∑ x, p x * choose x) + ∑ x, q x * (1 - choose x)) / 2 := by
  have h := risk_sum p q choose (fun x => 1 - choose x) 1 hp hq
    (fun x => (hchoose x).1) (fun x => sub_nonneg.mpr (hchoose x).2) (fun x => by simp)
  rw [common_weight p q np nq, mul_one] at h
  linarith

/-- This applies to every output event of a common randomized postprocessing:
its conditional probability at panel x is choose x. -/
theorem event_contrast (p q choose : X → ℝ) (hp : ∀ x, 0 ≤ p x) (hq : ∀ x, 0 ≤ q x)
    (np : ∑ x, p x = 1) (nq : ∑ x, q x = 1) (hchoose : ∀ x, 0 ≤ choose x ∧ choose x ≤ 1) :
    |(∑ x, p x * choose x) - ∑ x, q x * choose x| ≤ tv p q := by
  have h := decision_error p q choose hp hq np nq hchoose
  have h' := decision_error q p choose hq hp nq np hchoose
  have symm : tv q p = tv p q := by
    unfold tv
    congr 1
    exact Finset.sum_congr rfl fun x _ => abs_sub_comm _ _
  simp_rw [mul_sub, mul_one, Finset.sum_sub_distrib] at h h'
  rw [nq] at h
  rw [np, symm] at h'
  exact abs_le.mpr ⟨by linarith, by linarith⟩

noncomputable def loss (K : X → Y → ℝ) (meter : Y → ℝ) (t : ℝ) (x : X) : ℝ :=
  ∑ y, K x y * |meter y - t|

/-- If the targets differ by 2g, any common finite randomized flux meter
has worst-arm mean absolute error at least (1 − TV)|g|. -/
theorem source_strength_error (p q : X → ℝ) (K : X → Y → ℝ) (meter : Y → ℝ) (t g : ℝ)
    (hp : ∀ x, 0 ≤ p x) (hq : ∀ x, 0 ≤ q x) (np : ∑ x, p x = 1) (nq : ∑ x, q x = 1)
    (hk : ∀ x y, 0 ≤ K x y) (nk : ∀ x, ∑ y, K x y = 1) :
    (1 - tv p q) * |g| ≤
      max (∑ x, p x * loss K meter t x) (∑ x, q x * loss K meter (t + 2*g) x) := by
  have nonneg (u : ℝ) (x : X) : 0 ≤ loss K meter u x :=
    Finset.sum_nonneg fun y _ => mul_nonneg (hk x y) (abs_nonneg _)
  have distance (x : X) : 2 * |g| ≤ loss K meter t x + loss K meter (t + 2*g) x := by
    unfold loss
    rw [← Finset.sum_add_distrib]
    calc
      _ = ∑ y, K x y * (2 * |g|) := by rw [← Finset.sum_mul, nk, one_mul]
      _ ≤ _ := Finset.sum_le_sum fun y _ => by
        rw [← mul_add]
        apply mul_le_mul_of_nonneg_left _ (hk x y)
        have h := abs_sub_le (t + 2*g) (meter y) t
        rw [show t + 2*g - t = 2*g by ring, abs_mul, abs_of_nonneg (by norm_num : (0:ℝ) ≤ 2),
          abs_sub_comm (t + 2*g) (meter y)] at h
        linarith
  have h := risk_sum p q _ _ _ hp hq (nonneg t) (nonneg (t+2*g)) distance
  rw [common_weight p q np nq] at h
  linarith only [h, le_max_left (∑ x, p x * loss K meter t x) (∑ x, q x * loss K meter (t+2*g) x),
    le_max_right (∑ x, p x * loss K meter t x) (∑ x, q x * loss K meter (t+2*g) x)]

end ReciprocalSeam.BoundaryFlux
