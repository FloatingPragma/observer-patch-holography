import Mathlib.Data.Real.Basic
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! One tag on a segment with n interior relays (n+1 links).
Assume a common elapsed period P. From the first forward contact to
the home hit takes n+1 periods. The far turnaround takes one period.
The first protocol matches post-contact clock readings at the two ends
of each contact. The second instead includes opposite-contact waits. These
timing premises and identification of records are external inputs. -/

namespace ReciprocalSeam.EchoClock
noncomputable section

/-- Home midpoint minus far midpoint. -/
def residual (start hit P : ℝ) (n : ℕ) : ℝ :=
  ((start + (start + (n + 1 : ℝ) * P)) - (hit + (hit + P))) / 2

theorem adjacent (start hit P : ℝ) :
    residual start hit P 0 = 0 ↔ start = hit := by
  unfold residual
  norm_num
  constructor <;> intro h <;> linarith

/-- The offsets a,b,c are measured at one common reference count.
Each affine clock gains u per write. The second edge first fires δ
writes after the first. Allow independent errors on all three midpoints. -/
theorem affine_bound (a b c u ε : ℝ) (δ : ℕ) (lo : 1 ≤ δ) (hi : δ ≤ 4)
    (ab : |residual a b (5*u) 0| ≤ ε)
    (bc : |residual (b+δ*u) (c+δ*u) (5*u) 0| ≤ ε)
    (ac : |residual a (c+δ*u) (5*u) 1| ≤ ε) :
    u ≤ 6*ε := by
  obtain ⟨ab₁, ab₂⟩ := abs_le.mp ab
  obtain ⟨bc₁, bc₂⟩ := abs_le.mp bc
  obtain ⟨ac₁, ac₂⟩ := abs_le.mp ac
  interval_cases δ <;>
    norm_num [residual] at ab₁ ab₂ bc₁ bc₂ ac₁ ac₂ <;> linarith

theorem affine_impossible (a b c u : ℝ) (pos : 0 < u) (δ : ℕ)
    (lo : 1 ≤ δ) (hi : δ ≤ 4)
    (ab : residual a b (5*u) 0 = 0)
    (bc : residual (b+δ*u) (c+δ*u) (5*u) 0 = 0) :
    residual a (c+δ*u) (5*u) 1 ≠ 0 := by
  intro ac
  have h := affine_bound a b c u 0 δ lo hi (by simp [ab]) (by simp [bc]) (by simp [ac])
  linarith

/-- The two-edge condition fixes each relay gap. -/
theorem half_period (start hit P : ℝ) :
    residual start hit P 1 = 0 ↔ hit - start = P/2 := by
  norm_num [residual]
  constructor <;> intro h <;> linarith

/-- Given successive matched outward contacts x, half-period gaps
solve every comparison. The outward leg excludes the turnaround.
In particular it is zero for adjacent stations. -/
theorem all_lengths (P : ℝ) (x : ℕ → ℝ)
    (local_gap : ∀ i, x (i+1) - x i = P/2) (n : ℕ) :
    residual (x 0) (x n) P n = 0 ∧ x n - x 0 = n*P/2 := by
  have elapsed : x n - x 0 = n*P/2 := by
    induction n with
    | zero => simp
    | succ i ih =>
      rw [Nat.cast_succ]
      linarith [local_gap i]
  refine ⟨?_, elapsed⟩
  unfold residual
  linarith

assert_no_sorry adjacent
assert_no_sorry affine_bound
assert_no_sorry affine_impossible
assert_no_sorry half_period
assert_no_sorry all_lengths

/- Separate assignment. Forward and return start immediately after the
opposite contact. A far stay and relaunch are supplied. Raw waits d and
5-e are positive, offsets now synchronize the two transit intervals. -/

theorem opposite_waits (d e : ℝ) (hd : 0 < d) (he : e < 5) :
    let r := (d+5-e)/2
    let a := (5-e-d)/2
    0 < r ∧ d+a = r ∧ (5-e)-a = r := by
  dsimp
  constructor
  · linarith
  constructor <;> linarith

/-- F and B accumulate raw forward and return waits respectively.
The offset difference retains the sum of forward waits. -/
theorem opposite_route (d x a F B : ℕ → ℝ) (f₀ : F 0 = 0) (b₀ : B 0 = 0)
    (forward : ∀ i, F (i+1) - F i = d i)
    (back : ∀ i, B (i+1) - B i = 5 - d (i+1))
    (length : ∀ i, x (i+1) - x i = (d i + 5 - d (i+1))/2)
    (offset : ∀ i, a (i+1) - a i = (5 - d (i+1) - d i)/2) (n : ℕ) :
    x n - x 0 = (5*n + d 0 - d n)/2 ∧
    F n + (a n - a 0) = x n - x 0 ∧
    B n - (a n - a 0) = x n - x 0 := by
  induction n with
  | zero => simp [f₀, b₀]
  | succ i ih =>
    obtain ⟨r, f, b⟩ := ih
    rw [Nat.cast_succ]
    refine ⟨?_, ?_, ?_⟩
    · linarith only [length i, r]
    · linarith only [length i, offset i, forward i, f]
    · linarith only [length i, offset i, back i, b]

assert_no_sorry opposite_waits
assert_no_sorry opposite_route

end
end ReciprocalSeam.EchoClock
