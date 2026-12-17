import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite response and reconstruction identities used in Section 20.
The analytic limits, instrument assumptions, the rotation representation
and the rank estimates are proved or stated separately in the paper. -/
namespace ReciprocalSeamV4.SharedHistory

/-- The static term drops out of the second difference. -/
theorem response (c y z g w : ℝ) (hw : w = 18*(1-c)) :
    9*(2*(g+y) - (g+z) - (g+2*c*y-z)) = w*y := by
  rw [hw]
  ring

/-- Real and imaginary parts of the coefficient of one mode in a filter.
The mixed response selects the sign of the target amplitude. -/
theorem filter (x y a b : ℝ) :
    y^2 - 2*a*x*y + (a^2+b^2)*x^2 = (y-a*x)^2 + (b*x)^2 := by ring

/-- A nonzero alternative missed by a projection has positive mean
square error even when the separate variances are both one. -/
theorem best_line (ρ a : ℝ) :
    1-ρ^2 ≤ 1-2*ρ*a+a^2 := by linarith [sq_nonneg (a-ρ)]

/-- The trace budget when a positive eigenvalue occurs at least three times. -/
theorem projection_ceiling (a b c trace : ℝ)
    (hab : a = b) (hac : a = c) (h : a+b+c ≤ trace)
    (ht : trace ≤ 2) : a ≤ 2/3 := by linarith

/-- Projecting every unit vector with error below 1/3 contradicts the mean ceiling. -/
theorem some_missing {n : ℕ} (u : Fin n → ℝ) (hn : 0 < n)
    (h : ∑ i, u i ≤ (n:ℝ)*(2/3)) : ∃ i, 1-u i ≥ 1/3 := by
  by_contra! he
  have hx : ∑ _i : Fin n, (2/3:ℝ) < ∑ i, u i := by
    apply Finset.sum_lt_sum_of_nonempty
    · exact ⟨⟨0,hn⟩, Finset.mem_univ _⟩
    · intro i _
      linarith [he i]
  exact (not_lt_of_ge h) (by simpa using hx)

/-- Remove the acceleration of the moving potential origin in the
interior recurrence. The reference is a pentagon of mass 5/6. -/
theorem relative_step (past atNow future basePast baseNow baseFuture
    neighbours tipSum : ℝ)
    (h : 9*(future-2*atNow+past) = neighbours-6*atNow)
    (g : 9*(baseFuture-2*baseNow+basePast) = (6/5)*(tipSum-5*baseNow)) :
    neighbours-6*baseNow =
    6*(atNow-baseNow) + 9*((future-baseFuture)-2*(atNow-baseNow)+(past-basePast))
       + (6/5)*(tipSum-5*baseNow) := by linarith

/-- Every row follows from its first side value and the sums of neighbours.
This argument applies at each retained time and to every coefficient. -/
theorem next_row (u v : ℕ → ℝ) (n : ℕ) (left : u 0 = v 0)
    (data : ∀ i, i < n → u i + u (i+1) = v i + v (i+1)) :
    ∀ i, i ≤ n → u i = v i := by
  intro i
  induction i with
  | zero => exact fun _ => left
  | succ i ih =>
    intro hi
    linarith [data i hi, ih (Nat.le_of_succ_le hi)]

/-- v is the difference of two fields relative to the chosen corner.
Vanishing recorded data force vanishing of the corner acceleration.
The displayed recurrence is the triangular interior update with the
two terms of the next row isolated. Both ends of the time window
lose one count per recovered row. -/
theorem strip_unique (v : ℕ → ℕ → ℕ → ℝ) (N H : ℕ)
    (sides : ∀ i j t, i+j ≤ N → t ≤ H →
      (i = 0 ∨ i+j = N ∨ j ≤ 1) → v i j t = 0)
    (step : ∀ i j t, i+j+3 ≤ N → t+2 ≤ H →
      v i (j+2) (t+1) + v (i+1) (j+2) (t+1) =
        9*(v (i+1) (j+1) (t+2) - 2*v (i+1) (j+1) (t+1) + v (i+1) (j+1) t)
        + 6*v (i+1) (j+1) (t+1) - v i (j+1) (t+1) - v (i+2) (j+1) (t+1)
        - v (i+1) j (t+1) - v (i+2) j (t+1)) :
    ∀ j i t, i+j ≤ N → t ≤ H → j ≤ t+1 → t+j ≤ H+1 → v i j t = 0 := by
  intro j
  induction j using Nat.strong_induction_on with
  | h j prev =>
    intro i t
    induction i with
    | zero =>
      intro inside time _ _
      exact sides _ _ _ inside time (Or.inl rfl)
    | succ i left =>
      intro inside time lo hi
      by_cases edge : i+1+j = N ∨ j ≤ 1
      · exact sides _ _ _ inside time (Or.inr edge)
      obtain ⟨k,rfl⟩ : ∃ k, j = k+2 := ⟨j-2, by omega⟩
      obtain ⟨s,rfl⟩ : ∃ s, t = s+1 := ⟨t-1, by omega⟩
      have eq := step i k s (by omega) (by omega)
      have lower : ∀ x y z, y ≤ k+1 → x+y ≤ N → s ≤ z → z ≤ s+2 → v x y z = 0 := by
        intro x y z yl xl l u
        exact prev y (by omega) x z xl (by omega) (by omega) (by omega)
      rw [left (by omega) time lo hi] at eq
      rw [lower (i+1) (k+1) (s+2) (by omega) (by omega) (by omega) (by omega),
          lower (i+1) (k+1) (s+1) (by omega) (by omega) (by omega) (by omega),
          lower (i+1) (k+1) s (by omega) (by omega) (by omega) (by omega),
          lower i (k+1) (s+1) (by omega) (by omega) (by omega) (by omega),
          lower (i+2) (k+1) (s+1) (by omega) (by omega) (by omega) (by omega),
          lower (i+1) k (s+1) (by omega) (by omega) (by omega) (by omega),
          lower (i+2) k (s+1) (by omega) (by omega) (by omega) (by omega)] at eq
      linarith

/-- The hidden initial signal vanishes on the sides and is odd under reflection. -/
def alternating (i j k : ℝ) : ℝ := i*j*k*(i-j)*(j-k)*(k-i)

theorem reflection (i j k : ℝ) :
    alternating i j k + alternating j i k = 0 ∧ alternating 0 j k = 0 := by
  unfold alternating
  constructor <;> ring

assert_no_sorry response
assert_no_sorry filter
assert_no_sorry best_line
assert_no_sorry projection_ceiling
assert_no_sorry some_missing
assert_no_sorry relative_step
assert_no_sorry next_row
assert_no_sorry strip_unique
assert_no_sorry reflection
end ReciprocalSeamV4.SharedHistory
