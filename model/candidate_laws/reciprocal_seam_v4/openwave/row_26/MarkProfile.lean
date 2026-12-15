import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Finite weighted version of the split comparison in mark_profile.md.
The order, boost inequality, weights and three measured bounds are inputs.
The result covers only the sampled set. No continuum or metric claim.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/MarkProfile.lean -/

namespace ReciprocalSeam.MarkProfile

variable {ι : Type*} {s lo hi : Finset ι} {p d m D : ι → ℝ} {T : ℝ}

private theorem saturate {f : ι → ℝ}
    (weight : ∀ i ∈ s, 0 < p i) (sign : ∀ i ∈ s, 0 ≤ f i)
    (limit : (∑ i ∈ s, p i * f i) ≤ 0) : ∀ i ∈ s, f i = 0 := by
  have pos : ∀ i ∈ s, 0 ≤ p i * f i :=
    fun i hi => mul_nonneg (weight i hi).le (sign i hi)
  have eq := le_antisymm limit (Finset.sum_nonneg pos)
  intro i hi
  exact (mul_eq_zero.mp ((Finset.sum_eq_zero_iff_of_nonneg pos).mp eq i hi)).resolve_left
    (weight i hi).ne'

/-- Even cross-band ordering suffices. The sums are positive-weight
mean comparisons after moving the target inside the sums. -/
theorem split (left : lo.Nonempty) (right : hi.Nonempty)
    (pl : ∀ i ∈ lo, 0 < p i) (pr : ∀ i ∈ hi, 0 < p i)
    (order : ∀ i ∈ lo, ∀ j ∈ hi, m i ≤ m j)
    (inner : (∑ i ∈ lo, p i * (T - m i)) ≤ 0)
    (outer : (∑ j ∈ hi, p j * (m j - T)) ≤ 0) :
    (∀ i ∈ lo, m i = T) ∧ (∀ j ∈ hi, m j = T) := by
  have above : ∀ j ∈ hi, T ≤ m j := by
    intro j hj
    by_contra! bad
    exact inner.not_gt (Finset.sum_pos (fun i h =>
      mul_pos (pl i h) (sub_pos.mpr ((order i h j hj).trans_lt bad))) left)
  have exactRight : ∀ j ∈ hi, m j = T := fun j hj =>
    sub_eq_zero.mp (saturate (f := fun i => m i - T) pr
      (fun i h => sub_nonneg.mpr (above i h)) outer j hj)
  obtain ⟨j, hj⟩ := right
  have below : ∀ i ∈ lo, m i ≤ T := fun i h =>
    (order i h j hj).trans_eq (exactRight j hj)
  exact ⟨fun i h => (sub_eq_zero.mp (saturate (f := fun j => T - m j) pl
    (fun j hj => sub_nonneg.mpr (below j hj)) inner i h)).symm, exactRight⟩

/-- The boosted sign can use any difference stencil on the sampled set.
Its gradient contribution must vanish on constant readings. -/
theorem profile {a : ι → ℝ} {c : ι → ι → ℝ}
    (left : lo.Nonempty) (right : hi.Nonempty)
    (cover : ∀ i ∈ s, i ∈ lo ∨ i ∈ hi)
    (pl : ∀ i ∈ lo, 0 < p i) (pr : ∀ i ∈ hi, 0 < p i)
    (pd : ∀ i ∈ s, 0 < d i) (pa : ∀ i ∈ s, 0 < a i)
    (order : ∀ i ∈ lo, ∀ j ∈ hi, m i ≤ m j)
    (boost : ∀ i ∈ s, 0 ≤ (∑ j ∈ s, c i j * (m j - m i)) + a i * (D i - m i))
    (inner : (∑ i ∈ lo, p i * (T - m i)) ≤ 0)
    (outer : (∑ i ∈ hi, p i * (m i - T)) ≤ 0)
    (flight : (∑ i ∈ s, d i * (D i - T)) ≤ 0) :
    ∀ i ∈ s, m i = T ∧ D i = T := by
  obtain ⟨l, r⟩ := split left right pl pr order inner outer
  have fixed : ∀ i ∈ s, m i = T := fun i h => (cover i h).elim (l i) (r i)
  have sign : ∀ i ∈ s, 0 ≤ D i - T := by
    intro i h
    have zero : (∑ j ∈ s, c i j * (m j - m i)) = 0 :=
      Finset.sum_eq_zero fun j hj => by rw [fixed j hj, fixed i h, sub_self, mul_zero]
    have b := boost i h
    rw [zero, zero_add, fixed i h] at b
    exact nonneg_of_mul_nonneg_right b (pa i h)
  exact fun i hi => ⟨fixed i hi, sub_eq_zero.mp
    (saturate (f := fun j => D j - T) pd sign flight i hi)⟩

assert_no_sorry split
assert_no_sorry profile

end ReciprocalSeam.MarkProfile
