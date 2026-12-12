import Conjugates
import LocalWait
import MonicWait

/-! Combine the calibrated moment, the finite normal mode hypotheses and
the monic obstruction. See WAIT.md for their identification with the chart. -/
namespace ReciprocalSeam.AllWait

open Polynomial
open MonicWait

private theorem recurrence : LocalWait.Response (fun r n => p n r) := by
  constructor
  · intro r
    simp [p]
  · intro r
    simp [p]
  · intro r n
    simp [p]

/-- This splitting hypothesis comes from the rational characteristic
polynomial and real symmetric spectrum of the full chart. -/
def spectrum (x : ℝ) : Prop :=
  IsIntegral ℤ x → ∃ (f : ℤ[X]) (s : Multiset ℝ),
    f.coeff 0 ≠ 0 ∧ x ∈ s ∧ (∀ y ∈ s, 0 ≤ y ∧ y ≤ 1) ∧
    f.map (algebraMap ℤ ℝ) = (s.map fun a => X - C a).prod

theorem opposite {ι : Type*} (s : Finset ι) (r w : ι → ℝ) (n : ℕ)
    (bounds : ∀ i ∈ s, 0 ≤ r i ∧ r i ≤ 1)
    (weights : ∀ i ∈ s, 0 ≤ w i)
    (split : ∀ i ∈ s, 0 < r i → r i < 1 → spectrum (r i))
    (moment : 0 < ∑ i ∈ s, w i * (r i * (1 - r i)))
    {x : ℝ} (hx : x ≠ 0) :
    x * (x * ∑ i ∈ s, w i * (p (n+1) (r i) + p n (r i) - 2)) < 0 := by
  apply LocalWait.signed recurrence s r w n bounds weights _ hx
  obtain ⟨j, hj, h⟩ := Finset.exists_ne_zero_of_sum_ne_zero (ne_of_gt moment)
  have b := bounds j hj
  have hw : 0 < w j := lt_of_le_of_ne (weights j hj) (by
    intro e
    simp [← e] at h)
  have h0 : 0 < r j := lt_of_le_of_ne b.1 (by
    intro e
    simp [← e] at h)
  have h1 : r j < 1 := lt_of_le_of_ne b.2 (by
    intro e
    simp [e] at h)
  refine ⟨j,hj,hw,?_⟩
  intro he
  exact Conjugates.not_integral h0 h1 (split j hj h0 h1)
    (integral_of_return (Nat.succ_pos n) he)

theorem calibration {x d gain : ℝ}
    (ref : d * (d * gain) < 0) : x * gain / (d * gain) = x / d := by
  have hg : gain ≠ 0 := by
    intro h
    simp [h] at ref
  exact mul_div_mul_right x d hg

assert_no_sorry opposite
assert_no_sorry calibration
end ReciprocalSeam.AllWait
