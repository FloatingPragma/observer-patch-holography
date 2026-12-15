import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic.NormNum

/-! Entropies of the 27 ordered labels and the complete nine ordered
letter pairs. The finite divergence helpers from ExteriorBalance.lean
are included here for standalone verification. From the RER Lean directory
run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/OutsideHistory.lean
The score calibration and stationary relations are hypotheses. -/

namespace ReciprocalSeam.OutsideHistory

open Real Finset

variable {n : ℕ}

noncomputable def entropy (p : Fin n → ℝ) : ℝ :=
  -∑ i, p i * log (p i)

noncomputable def D (p r : Fin n → ℝ) : ℝ :=
  ∑ i, p i * (log (p i) - log (r i))

/-- The score uses the reference's log weights on both sets of frequencies. -/
theorem increment (p r : Fin n → ℝ) :
    entropy p - entropy r =
      (∑ i, (r i - p i) * log (r i)) - D p r := by
  simp only [entropy, D, sub_mul, mul_sub, sum_sub_distrib]
  ring

private theorem tangent {a b : ℝ} (ha : 0 ≤ a) (hb : 0 < b) (hne : a ≠ b) :
    a - b < a * (log a - log b) := by
  rcases ha.eq_or_lt with h | h
  · subst a
    simpa using hb
  have hn : b / a ≠ 1 := fun e => hne ((div_eq_one_iff_eq h.ne').mp e).symm
  have u := mul_lt_mul_of_pos_left (log_lt_sub_one_of_pos (div_pos hb h) hn) h
  rw [log_div hb.ne' h.ne', mul_sub a (b / a) 1, mul_div_cancel₀ _ h.ne'] at u
  linarith only [u]

theorem divergence {p r : Fin n → ℝ}
    (hp : ∀ i, 0 ≤ p i) (hr : ∀ i, 0 < r i)
    (sp : ∑ i, p i = 1) (sr : ∑ i, r i = 1) :
    0 ≤ D p r ∧ (p ≠ r → 0 < D p r) := by
  by_cases same : p = r
  · simp [same, D]
  have strict : 0 < D p r := by
    have zero : (∑ i, (p i - r i)) = 0 := by rw [sum_sub_distrib, sp, sr, sub_self]
    rw [← zero]
    unfold D
    apply sum_lt_sum
    · intro i _
      by_cases h : p i = r i
      · simp [h]
      exact (tangent (hp i) (hr i) h).le
    obtain ⟨i, h⟩ := Function.ne_iff.mp same
    exact ⟨i, mem_univ i, tangent (hp i) (hr i) h⟩
  exact ⟨strict.le, fun _ => strict⟩

noncomputable def mean (p f : Fin n → ℝ) : ℝ := ∑ j, p j * f j

private theorem affine {p q f : Fin n → ℝ} {a b : ℝ}
    (sp : ∑ j, p j = 1) (sq : ∑ j, q j = 1)
    (logq : ∀ j, log (q j) = a + b * f j) :
    entropy p - entropy q = -b * (mean p f - mean q f) - D p q := by
  have step : ∀ j, (q j - p j) * log (q j) =
      a * (q j - p j) + b * (q j * f j - p j * f j) := by
    intro j
    rw [logq]
    ring
  rw [increment]
  simp only [step, sum_add_distrib, ← Finset.mul_sum, sum_sub_distrib, sp, sq, mean]
  ring

/-- In row-major order, 00, 11 and 22 are bins 0, 4 and 8. -/
noncomputable def hit (j : Fin 9) : ℝ := if j.val % 4 = 0 then 1 else 0

noncomputable def ref (r : ℝ) (j : Fin 9) : ℝ :=
  if j.val % 4 = 0 then r / 3 else (1 - r) / 6

noncomputable def gap (r : ℝ) : ℝ := log (2 * r / (1 - r))

theorem baseline {r : ℝ} (hr : 1 / 3 < r) (ht : r < 1) :
    0 < gap r ∧ (∀ j, 0 < ref r j) ∧ (∑ j, ref r j = 1) ∧
    mean (ref r) hit = r ∧
    ∀ j, log (ref r j) = log ((1 - r) / 6) + gap r * hit j := by
  have h := sub_pos.mpr ht
  refine ⟨log_pos ((lt_div_iff₀ h).mpr (by linarith)), ?_, ?_, ?_, ?_⟩
  · intro j
    unfold ref
    split <;> linarith
  · norm_num [ref, Fin.sum_univ_succ]
    ring
  · norm_num [mean, ref, hit, Fin.sum_univ_succ]
    ring
  have hg : gap r = log (r / 3) - log ((1 - r) / 6) := by
    unfold gap
    rw [← log_div (show r / 3 ≠ 0 by linarith) (show (1 - r) / 6 ≠ 0 by linarith)]
    congr 1
    field_simp
    ring
  intro j
  by_cases e : j.val % 4 = 0 <;> simp [ref, hit, e, hg]

noncomputable def total (o m i : ℝ) : ℝ := 10 * o + 4 * m + 2 * i

theorem balance {Q Q₀ r r₀ o m i o₀ m₀ i₀ : ℝ}
    (u : Q = o + m + i) (v : Q₀ = o₀ + m₀ + i₀)
    (w : r = (3 - m) / 4) (z : r₀ = (3 - m₀) / 4) :
    Q - Q₀ - 4 * (r - r₀) = (total o m i - total o₀ m₀ i₀) / 2 - 4 * (o - o₀) := by
  unfold total
  linarith

/-- The deficit is the sum of the two complete divergences, with the
exterior one weighted by K. Only its reference is uniform within each
repeat class. The observed nine-bin table can be asymmetric. -/
theorem measured {x x₀ f : Fin 27 → ℝ} {y : Fin 9 → ℝ}
    (hx : ∀ j, 0 ≤ x j) (hx₀ : ∀ j, 0 < x₀ j) (hy : ∀ j, 0 ≤ y j)
    (sx : ∑ j, x j = 1) (sx₀ : ∑ j, x₀ j = 1) (sy : ∑ j, y j = 1)
    {β c r₀ o m i o₀ m₀ i₀ : ℝ} (hβ : 0 < β) (hr : 1 / 3 < r₀) (ht : r₀ < 1)
    (gibbs : ∀ j, log (x₀ j) = c - β * f j)
    (u : mean x f = o + m + i) (v : mean x₀ f = o₀ + m₀ + i₀)
    (w : mean y hit = (3 - m) / 4) (z : r₀ = (3 - m₀) / 4) :
    let K := 4 * β / gap r₀
    let lhs := entropy x - entropy x₀ + K * (entropy y - entropy (ref r₀))
    let rhs := β * ((total o m i - total o₀ m₀ i₀) / 2 - 4 * (o - o₀))
    0 < K ∧ lhs = rhs - D x x₀ - K * D y (ref r₀) ∧ lhs ≤ rhs ∧
      (x ≠ x₀ ∨ y ≠ ref r₀ → lhs < rhs) := by
  obtain ⟨hg, hy₀, sy₀, r, outside⟩ := baseline hr ht
  have inside : ∀ j, log (x₀ j) = c + -β * f j := by
    intro j
    rw [gibbs, neg_mul, sub_eq_add_neg]
  intro K lhs rhs
  have hK : 0 < K := div_pos (mul_pos (by norm_num) hβ) hg
  have he : K * gap r₀ = 4 * β := div_mul_cancel₀ _ hg.ne'
  have eq : lhs = rhs - D x x₀ - K * D y (ref r₀) := by
    unfold lhs rhs
    rw [affine sx sx₀ inside, affine sy sy₀ outside, r, ← balance u v w z]
    rw [mul_sub K, ← mul_assoc K, mul_neg, he]
    ring
  obtain ⟨a, sa⟩ := divergence hx hx₀ sx sx₀
  obtain ⟨b, sb⟩ := divergence hy hy₀ sy sy₀
  have t := mul_nonneg hK.le b
  refine ⟨hK, eq, ?_, ?_⟩
  · linarith only [eq, a, t]
  rintro (h | h)
  · linarith only [eq, sa h, t]
  · linarith only [eq, a, mul_pos hK (sb h)]

assert_no_sorry baseline
assert_no_sorry balance
assert_no_sorry measured

end ReciprocalSeam.OutsideHistory
