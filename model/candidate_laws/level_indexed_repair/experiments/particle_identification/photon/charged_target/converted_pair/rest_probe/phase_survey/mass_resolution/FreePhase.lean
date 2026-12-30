import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.FreeMassPhase

/-- At fixed momentum, the larger rest mass increases the free positive
energy. Its increase is at most the rest-energy difference (c=1). -/
theorem free_gap {a b Ea Eb p2 : ℝ} (positive : 0 < a) (heavier : a < b)
    (left : a ≤ Ea) (right : b ≤ Eb)
    (shellA : Ea^2=a^2+p2) (shellB : Eb^2=b^2+p2) :
    0 < Eb-Ea ∧ Eb-Ea ≤ b-a := by
  have total : 0 < Eb+Ea := add_pos ((positive.trans heavier).trans_le right)
    (positive.trans_le left)
  have factor : (Eb-Ea)*(Eb+Ea)=(b-a)*(b+a) := by linarith only [shellA,shellB]
  have numerator := mul_pos (sub_pos.mpr heavier) (add_pos (positive.trans heavier) positive)
  constructor
  · by_contra! wrong
    linarith only [mul_nonpos_of_nonpos_of_nonneg wrong total.le,numerator,factor]
  · apply le_of_mul_le_mul_right _ total
    rw [factor]
    exact mul_le_mul_of_nonneg_left (add_le_add right left) (sub_nonneg.mpr heavier.le)

/-- The loss of joint squared overlap in fresh independent trials is at most
the sum of their individual losses. The premise on a single trial comes
from the two-ray phase bound in the accompanying measurement note. -/
theorem product_loss (q : List ℝ) (bounds : ∀ x ∈ q, 0 ≤ x ∧ x ≤ 1) :
    1-q.prod ≤ (q.map (fun x => 1-x)).sum := by
  have nonneg (p : List ℝ) (h : ∀ x ∈ p, 0 ≤ x ∧ x ≤ 1) : 0 ≤ p.prod ∧ p.prod ≤ 1 := by
    induction p with
    | nil => simp
    | cons x xs ih =>
      have hx := h x (List.mem_cons_self)
      have rest := ih (fun v hv => h v (List.mem_cons_of_mem _ hv))
      simp only [List.prod_cons]
      constructor
      · exact mul_nonneg hx.1 rest.1
      · nlinarith only [mul_nonneg hx.1 (sub_nonneg.mpr rest.2),hx.2]
  induction q with
  | nil => simp
  | cons x xs ih =>
    have hx := bounds x (List.mem_cons_self)
    have tail := fun v hv => bounds v (List.mem_cons_of_mem x hv)
    have product := nonneg xs tail
    have previous := ih tail
    simp only [List.map_cons,List.prod_cons,List.sum_cons]
    nlinarith only [previous,mul_nonneg (sub_nonneg.mpr hx.2) (sub_nonneg.mpr product.2)]

end OPH.FreeMassPhase
