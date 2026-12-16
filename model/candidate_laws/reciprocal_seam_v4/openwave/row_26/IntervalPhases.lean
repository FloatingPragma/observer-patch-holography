import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Static exposure on an integer grid. Natural subtraction gives the
positive part. The common rate, cell weights and matched control are inputs.
The second difference recovers a layer weight without an area interpretation. -/

namespace ReciprocalSeam.IntervalPhases
noncomputable section

variable {ι : Type*} (s : Finset ι) (m : ι → ℝ) (d : ι → ℕ) (b Δ : ℝ)

def count (N : ℕ) : ℝ :=
  b + Δ * ∑ i ∈ s, m i * ((N - d i : ℕ) : ℝ)

theorem forward (N : ℕ) :
    count s m d b Δ (N+1) - count s m d b Δ N =
      Δ * ∑ i ∈ s, if d i ≤ N then m i else 0 := by
  rw [count, count, add_sub_add_left_eq_sub, ← mul_sub, ← Finset.sum_sub_distrib]
  apply congrArg (fun x : ℝ => Δ*x)
  apply Finset.sum_congr rfl
  intro i _
  by_cases h : d i ≤ N
  · rw [if_pos h, show N+1-d i = N-d i+1 by omega, Nat.cast_add, Nat.cast_one]
    ring
  · simp [if_neg h, show N+1-d i = 0 by omega, show N-d i = 0 by omega]

theorem second (N : ℕ) :
    count s m d b Δ (N+2) - 2 * count s m d b Δ (N+1) + count s m d b Δ N =
      Δ * ∑ i ∈ s, if d i = N+1 then m i else 0 := by
  let c := count s m d b Δ
  have regroup : c (N+2) - 2*c (N+1) + c N =
      (c (N+1+1) - c (N+1)) - (c (N+1) - c N) := by ring
  unfold c at regroup
  rw [regroup, forward, forward, ← mul_sub, ← Finset.sum_sub_distrib]
  apply congrArg (fun x : ℝ => Δ*x)
  apply Finset.sum_congr rfl
  intro i _
  split_ifs <;> first | omega | simp

theorem cancel_gain {g r : ℝ} (hg : 0 < g) (hr : 0 < r) (x : ℝ) :
    (g*x)/(g*r) = x/r := by
  field_simp

assert_no_sorry forward
assert_no_sorry second
assert_no_sorry cancel_gain

end
end ReciprocalSeam.IntervalPhases
