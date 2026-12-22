import Mathlib
import Mathlib.Util.AssertNoSorry

namespace ReceiverCapacity

noncomputable def branch : ℕ → ℝ
  | 0 => 1
  | n + 1 => branch n - (branch n)^2/4

theorem prob (n : ℕ) : 0 ≤ branch n ∧ branch n ≤ 1 := by
  induction n with
  | zero => norm_num [branch]
  | succ n ih =>
    rw [branch]
    constructor
    · nlinarith [mul_nonneg ih.1 (sub_nonneg.mpr ih.2)]
    · nlinarith [sq_nonneg (branch n)]

theorem step_mono {a b : ℝ} (h : a ≤ b) (ha : a ≤ 1) (hb : b ≤ 1) :
    a-a^2/4 ≤ b-b^2/4 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ 4-(a+b) by linarith)]

theorem survival_bound (n : ℕ) : branch n ≤ 4/((n:ℝ)+4) := by
  induction n with
  | zero => norm_num [branch]
  | succ n ih =>
    rw [branch]
    push_cast
    have hn : 0 ≤ (n:ℝ) := by positivity
    have hp : 0 < (n:ℝ)+4 := by positivity
    have hnxt : 0 < (n:ℝ)+1+4 := by positivity
    have top : 4/((n:ℝ)+4) ≤ 1 := by
      apply (div_le_iff₀ hp).2
      linarith
    apply (step_mono ih (prob n).2 top).trans
    field_simp
    nlinarith

theorem root_bound {q : ℝ} (h1 : q ≤ 1) :
    1-(1-q/2)^3 ≤ 3*q/2 := by
  nlinarith [mul_nonneg (sq_nonneg q) (show 0 ≤ 6-q by linarith)]

theorem pair_count {m n sumSquares : ℝ} (hn : 0 < n) (h : m^2 ≤ sumSquares) :
    (m/n)^2 ≤ sumSquares/n^2 := by
  rw [div_pow]
  exact (div_le_div_iff_of_pos_right (sq_pos_of_pos hn)).mpr h

/-- A larger vacuum and a smaller vacuum plus constant material agree in
the entire shared past if the extra material has that density there. -/
theorem same_past (matter large small : ℝ) :
    matter+small+(large-small)=matter+large := by ring

theorem future_work {u d : ℝ} :
    let f := d/(1+u^2)
    let slope := -(2*d*u)/(1+u^2)^2
    let p := -f + 2*d*u/(3*(1+u^2)^2)
    slope+3*(f+p)=0 := by
  dsimp
  have h : (1:ℝ)+u^2 ≠ 0 := by positivity
  field_simp
  ring

theorem future_equation_of_state {u : ℝ} (hu : 0 ≤ u) :
    -1 ≤ -1+2*u/(3*(1+u^2)) ∧ -1+2*u/(3*(1+u^2)) ≤ -(2/3:ℝ) := by
  have h : 0 < 3*(1+u^2) := by positivity
  constructor
  · linarith [div_nonneg (show 0 ≤ 2*u by positivity) h.le]
  · have hw : 2*u/(3*(1+u^2)) ≤ 1/3 := by
      apply (div_le_iff₀ h).2
      nlinarith [sq_nonneg (u-1)]
    linarith

theorem vacuum_residual_active (d : ℝ) : d+3*(-d) = -2*d := by ring

assert_no_sorry survival_bound
assert_no_sorry root_bound
assert_no_sorry pair_count
assert_no_sorry same_past
assert_no_sorry future_work
assert_no_sorry future_equation_of_state
assert_no_sorry vacuum_residual_active

end ReceiverCapacity
