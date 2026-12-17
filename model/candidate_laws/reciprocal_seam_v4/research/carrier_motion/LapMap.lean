import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Consequences of a receiver comparison. The numerical bounds on
oscillations and the zero in each column are checked in lap_map.py.
The last two lemmas require an independent calibration at fixed volume. -/
namespace ReciprocalSeamV4.LapMap

variable {I : Type*}

/-- Every proposed column has a vanishing off-diagonal entry. At that
place an admissible alternative can only move down. -/
theorem column_bound (p q : I → I → ℝ) (w : ℝ)
    (zero : ∀ j, ∃ i, i ≠ j ∧ p i j = 0)
    (sign : ∀ i j, i ≠ j → q i j ≤ 0)
    (spread : ∀ i k j, (q i j - p i j) - (q k j - p k j) ≤ w)
    (i j : I) : q i j - p i j ≤ w := by
  obtain ⟨k, h, z⟩ := zero j
  linarith [spread i k j, sign k j h]

/-- A positive gap larger than the column spread removes the last
ambiguity because both arrays conserve constants. -/
theorem unique [Fintype I] (p q : I → I → ℝ) (w : ℝ)
    (zero : ∀ j, ∃ i, i ≠ j ∧ p i j = 0)
    (sign : ∀ i j, i ≠ j → q i j ≤ 0)
    (spread : ∀ i k j, (q i j - p i j) - (q k j - p k j) ≤ w)
    (gap : ∀ i j, p i j < q i j → w < q i j - p i j)
    (balance : ∀ i, ∑ j, p i j = ∑ j, q i j) : q = p := by
  have leq (i j : I) : q i j ≤ p i j := by
    apply le_of_not_gt
    intro h
    exact (not_lt_of_ge (column_bound p q w zero sign spread i j)) (gap i j h)
  funext i j
  apply le_antisymm (leq i j)
  apply le_of_not_gt
  intro h
  have bad : ∑ k, q i k < ∑ k, p i k :=
    Finset.sum_lt_sum (fun k _ => leq i k) ⟨j, Finset.mem_univ j, h⟩
  exact (not_lt_of_ge (balance i).le) bad

/-- The source may have a different history at every write. Within
each off/on pair it contributes the same forcing. -/
theorem pilot {V : Type*} [AddCommGroup V] (step : ℕ → V →+ V)
    (off₀ on₀ off₁ on₁ a b : ℕ → V)
    (initial : on₁ 0 - off₁ 0 = on₀ 0 - off₀ 0)
    (x : ∀ t, off₀ (t+1) = step t (off₀ t) + a t)
    (y : ∀ t, on₀ (t+1) = step t (on₀ t) + a t)
    (u : ∀ t, off₁ (t+1) = step t (off₁ t) + b t)
    (v : ∀ t, on₁ (t+1) = step t (on₁ t) + b t)
    (t : ℕ) : on₁ t - off₁ t = on₀ t - off₀ t := by
  induction t with
  | zero => exact initial
  | succ t ih =>
    rw [x, y, u, v, add_sub_add_right_eq_sub, add_sub_add_right_eq_sub,
      ← map_sub, ← map_sub, ih]

/-- A bound on ONE calibrated contour suffices. S is an interior
record entropy, Q the exterior contribution. The threshold hypothesis
has to cover all the admitted preparations, independently of S. -/
theorem below_contour (s₀ s₁ q₀ q₁ a₁ cut cap d₀ d₁ budget : ℝ)
    (reference : cap - (s₀ + q₀) ≤ d₀)
    (ceiling : s₁ + q₁ ≤ cap + d₁)
    (calibration : cut ≤ a₁ → q₀ - q₁ ≤ budget)
    (surplus : d₀ + d₁ + budget < s₁ - s₀) :
    a₁ < cut := by
  apply lt_of_not_ge
  intro h
  linarith [calibration h]

/-- An unchanged exterior puts a lower bound on the required slack.
No assumption about the direction of an area change enters here. -/
theorem unchanged_exterior (s₀ s₁ q cap d₀ d₁ : ℝ)
    (reference : cap - (s₀ + q) ≤ d₀)
    (ceiling : s₁ + q ≤ cap + d₁) :
    s₁ - s₀ ≤ d₀ + d₁ := by
  linarith

/-- On a shell calibrated by its proper volume increment, transfer
a contour bound to a comparison of independent clock ranges. The
residual includes radial calibration and any unmatched contributions. -/
theorem range_from_contour (s₀ s₁ q₀ q₁ a₀ a₁ cut cap d₀ d₁ budget : ℝ)
    (w r₀ r₁ c ε : ℝ)
    (reference : cap - (s₀ + q₀) ≤ d₀)
    (ceiling : s₁ + q₁ ≤ cap + d₁)
    (calibration : cut ≤ a₁ → q₀ - q₁ ≤ budget)
    (surplus : d₀ + d₁ + budget < s₁ - s₀)
    (hw : 0 < w) (ha : 0 < a₁)
    (clock : r₁ - r₀ = w / a₁ - w / a₀ + c) (hc : -ε ≤ c) :
    w / cut - w / a₀ - ε < r₁ - r₀ := by
  have smaller := below_contour s₀ s₁ q₀ q₁ a₁ cut cap d₀ d₁ budget
    reference ceiling calibration surplus
  have thickness : w / cut < w / a₁ := div_lt_div_of_pos_left hw ha smaller
  linarith

/-- If the previous exterior contribution is constant, an added
record with bounded information cannot absorb an arbitrary gain. -/
theorem extra_word (s₀ s₁ q b₀ b₁ cap d₀ d₁ budget : ℝ)
    (reference : cap - (s₀ + (q + b₀)) ≤ d₀)
    (ceiling : s₁ + (q + b₁) ≤ cap + d₁)
    (bound : b₀ ≤ budget) (nonneg : 0 ≤ b₁) :
    s₁ - s₀ ≤ d₀ + d₁ + budget := by
  linarith

assert_no_sorry range_from_contour
assert_no_sorry extra_word
assert_no_sorry column_bound
assert_no_sorry unique
assert_no_sorry pilot
assert_no_sorry below_contour
assert_no_sorry unchanged_exterior

end ReciprocalSeamV4.LapMap
