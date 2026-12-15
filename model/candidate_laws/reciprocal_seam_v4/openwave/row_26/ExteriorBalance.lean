import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite entropy balance for 27 interior outcomes and three exterior flags.
The signed changes of the two reference log scores are hypotheses.
Zero observed frequencies contribute zero. The reference gives every
outcome positive probability. -/

namespace ReciprocalSeam.ExteriorBalance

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

/-- Any finite change in either recorded distribution makes the combined
entropy strictly smaller when the two reference scores balance. -/
theorem ceiling {x x₀ : Fin 27 → ℝ} {y y₀ : Fin 3 → ℝ}
    (hx : ∀ i, 0 ≤ x i) (hx₀ : ∀ i, 0 < x₀ i)
    (hy : ∀ i, 0 ≤ y i) (hy₀ : ∀ i, 0 < y₀ i)
    (sx : ∑ i, x i = 1) (sx₀ : ∑ i, x₀ i = 1)
    (sy : ∑ i, y i = 1) (sy₀ : ∑ i, y₀ i = 1)
    {q β η ΔH ΔE : ℝ} (_hβ : 0 < β) (hη : 0 < η)
    (inside : ΔH = β * q - D x x₀)
    (outside : ΔE = -(β / η) * q - D y y₀) :
    ΔH + η * ΔE = -D x x₀ - η * D y y₀ ∧
    ΔH + η * ΔE ≤ 0 ∧
    (x ≠ x₀ ∨ y ≠ y₀ → ΔH + η * ΔE < 0) := by
  have eq : ΔH + η * ΔE = -D x x₀ - η * D y y₀ := by
    rw [inside, outside]
    field_simp
    ring
  obtain ⟨a, sa⟩ := divergence hx hx₀ sx sx₀
  obtain ⟨b, sb⟩ := divergence hy hy₀ sy sy₀
  have c := mul_nonneg hη.le b
  refine ⟨eq, ?_, ?_⟩
  · linarith only [eq, a, c]
  rintro (h | h)
  · linarith only [eq, sa h, c]
  · linarith only [eq, a, mul_pos hη (sb h)]

/-- Direct form using the frequencies and their reference scores. -/
theorem measured {x x₀ : Fin 27 → ℝ} {y y₀ : Fin 3 → ℝ}
    (hx : ∀ i, 0 ≤ x i) (hx₀ : ∀ i, 0 < x₀ i)
    (hy : ∀ i, 0 ≤ y i) (hy₀ : ∀ i, 0 < y₀ i)
    (sx : ∑ i, x i = 1) (sx₀ : ∑ i, x₀ i = 1)
    (sy : ∑ i, y i = 1) (sy₀ : ∑ i, y₀ i = 1)
    {q β η : ℝ} (hβ : 0 < β) (hη : 0 < η)
    (inside : ∑ i, (x₀ i - x i) * log (x₀ i) = β * q)
    (outside : ∑ i, (y₀ i - y i) * log (y₀ i) = -(β / η) * q) :
    entropy x + η * entropy y ≤ entropy x₀ + η * entropy y₀ ∧
    (x ≠ x₀ ∨ y ≠ y₀ → entropy x + η * entropy y < entropy x₀ + η * entropy y₀) := by
  have a := increment x x₀
  have b := increment y y₀
  rw [inside] at a
  rw [outside] at b
  obtain ⟨_, upper, strict⟩ := ceiling hx hx₀ hy hy₀ sx sx₀ sy sy₀ hβ hη a b
  constructor
  · linarith only [upper]
  intro h
  linarith only [strict h]

assert_no_sorry increment
assert_no_sorry divergence
assert_no_sorry ceiling
assert_no_sorry measured

end ReciprocalSeam.ExteriorBalance
