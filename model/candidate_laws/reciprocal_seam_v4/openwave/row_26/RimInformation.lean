import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A finite ceiling on a joint list and its endpoint sign. The two slopes
in the statement are log weights of the calibrated reference, not physical
areas or durations. The comparison permits zero observed frequencies. -/

namespace ReciprocalSeam.RimInformation

open Finset Real

noncomputable def term (x y : ℝ) := x * (log x - log y)

theorem tangent {x y : ℝ} (hx : 0 ≤ x) (hy : 0 < y) :
    x - y ≤ term x y := by
  rcases hx.eq_or_lt with h | h
  · subst x
    simpa [term] using hy.le
  have a := mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos hy h)) h.le
  rw [log_div hy.ne' h.ne', mul_sub x (y / x) 1, mul_div_cancel₀ _ h.ne'] at a
  unfold term
  linarith

variable {ι κ : Type*}

/-- On any branch, forgetting the fine result cannot increase its
contribution to relative entropy. Neither list needs unit mass here. -/
theorem branch (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 < q i)
    (hq' : 0 < ∑ i ∈ s, q i) :
    term (∑ i ∈ s, p i) (∑ i ∈ s, q i) ≤ ∑ i ∈ s, term (p i) (q i) := by
  have hp' := sum_nonneg hp
  rcases hp'.eq_or_lt with hz | pos
  · have zero := (sum_eq_zero_iff_of_nonneg hp).mp hz.symm
    have vanish : (∑ i ∈ s, term (p i) (q i)) = 0 :=
      sum_eq_zero (fun i hi => by simp [term, zero i hi])
    rw [← hz, vanish]
    simp [term]
  let a := (∑ i ∈ s, p i) / (∑ i ∈ s, q i)
  have ha : 0 < a := div_pos pos hq'
  have b : ∀ i ∈ s, p i - a * q i + p i * log a ≤ term (p i) (q i) := by
    intro i hi
    have h := tangent (hp i hi) (mul_pos ha (hq i hi))
    unfold term at *
    rw [log_mul ha.ne' (hq i hi).ne'] at h
    linarith only [h]
  have c := sum_le_sum b
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul] at c
  unfold a at c
  rw [div_mul_cancel₀ _ hq'.ne', log_div pos.ne' hq'.ne', sub_self, zero_add] at c
  exact c

/-- A grouped entropy increment, a signed cost and their reference log
weights give a sharp one-sided bound. The equality at the reference is
independent of physical interpretations of the two records. -/
theorem ceiling (s : Finset κ) (cells : κ → Finset ι)
    (p q : ι → ℝ) (b : κ → ℝ)
    (hp : ∀ j ∈ s, ∀ i ∈ cells j, 0 ≤ p i)
    (hq : ∀ j ∈ s, ∀ i ∈ cells j, 0 < q i)
    (hq' : ∀ j ∈ s, 0 < ∑ i ∈ cells j, q i)
    (hb : ∀ j ∈ s, b j = ∑ i ∈ cells j, p i)
    {dH dJ work hidden β γ w : ℝ}
    (bulk : dH = β * (work + hidden) -
      ∑ j ∈ s, ∑ i ∈ cells j, term (p i) (q i))
    (rim : dJ = (∑ j ∈ s, term (b j) (∑ i ∈ cells j, q i)) - γ * hidden)
    (slope : w * γ = β) (hw : w ≤ 1)
    (norm : (∑ j ∈ s, b j) = ∑ j ∈ s, ∑ i ∈ cells j, q i) :
    dH + w*dJ ≤ β*work - (1-w) *
      ∑ j ∈ s, term (b j) (∑ i ∈ cells j, q i) ∧ dH + w*dJ ≤ β*work := by
  have h : (∑ j ∈ s, term (b j) (∑ i ∈ cells j, q i)) ≤
              ∑ j ∈ s, ∑ i ∈ cells j, term (p i) (q i) := by
    apply sum_le_sum
    intro j hj
    rw [hb j hj]
    exact branch _ _ _ (hp j hj) (hq j hj) (hq' j hj)
  have k : (0 : ℝ) ≤ ∑ j ∈ s, term (b j) (∑ i ∈ cells j, q i) := by
    rw [← sub_self (∑ j ∈ s, b j)]
    conv_lhs => rhs; rw [norm]
    rw [← sum_sub_distrib]
    apply sum_le_sum
    intro j hj
    rw [hb j hj]
    exact tangent (sum_nonneg (hp j hj)) (hq' j hj)
  have hk := mul_nonneg (sub_nonneg.mpr hw) k
  rw [bulk, rim]
  have hs := congrArg (· * hidden) slope
  constructor <;> linarith only [h, hk, hs]

assert_no_sorry tangent
assert_no_sorry branch
assert_no_sorry ceiling

end ReciprocalSeam.RimInformation
