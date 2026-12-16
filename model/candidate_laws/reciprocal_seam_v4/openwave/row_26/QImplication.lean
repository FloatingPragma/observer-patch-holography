import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite implications for the signed Q reading. Fixed proper volume and the
physical entropy ceiling, where used, remain experimental hypotheses. -/

namespace ReciprocalSeam.QImplication
open Real
noncomputable section

private def negMulLog (x : ℝ) := -x * log x

private theorem hasDerivAt_negMulLog {x : ℝ} (h : x ≠ 0) :
    HasDerivAt negMulLog (-(log x + 1)) x := by
  convert (hasDerivAt_id' x).neg.mul (hasDerivAt_log h) using 1
  simp only [Pi.neg_apply]
  field_simp
  ring

/-- Shannon entropy of the first answer, with two equally likely signs. -/
def first (p : ℝ) := negMulLog (1-p) + 2 * negMulLog (p/2)
/-- The two answers distinguish four closures. -/
def both (p : ℝ) := 2 * negMulLog ((1-p)/2) + 2 * negMulLog (p/2)
def kl (p q : ℝ) := p*log (p/q) + (1-p)*log ((1-p)/(1-q))

/-- Pointwise modular split for the four equiprobable joint answers.
U is the incoming energy in units of χ and d counts possible continuations. -/
theorem split (U d : ℝ) (read : U = 0 ∧ d = 2 ∨ U = 4/81 ∧ d = 1) :
    -log (1/4) = log 2 + (81/4)*log 2*U + log d := by
  rw [log_div one_ne_zero (by norm_num), log_one, show (4:ℝ) = 2^2 by norm_num, log_pow]
  rcases read with ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩ <;> norm_num <;> ring

private theorem halve (x : ℝ) :
    2 * negMulLog (x/2) = negMulLog x + x*log 2 := by
  rcases eq_or_ne x 0 with h | h
  · simp [h, negMulLog]
  unfold negMulLog
  rw [log_div h (by norm_num)]
  ring

/-- The actual continuation entropy equals the log of the measured extension
count averaged over the first answer, at every setting. -/
theorem extension (p : ℝ) : both p = first p + (1-p)*log 2 := by
  unfold both first
  rw [halve]
  ring

private theorem scale_log (x y : ℝ) (hy : y ≠ 0) :
    x*log (x/y) = x*log x - x*log y := by
  rcases eq_or_ne x 0 with h | h
  · simp [h]
  rw [log_div h hy, mul_sub]

private theorem subtract (p q : ℝ) (hq : q ≠ 0) (hq' : 1-q ≠ 0) :
    first p - first q =
      (p-q)*(log 2 + log (1-q) - log q) - kl p q := by
  unfold first kl
  rw [halve, halve, scale_log _ _ hq, scale_log _ _ hq']
  unfold negMulLog
  ring

/-- Energy readings are in units of χ. The local storage contrast comes
from the independently summed inward currents. -/
theorem exact_balance (p dU : ℝ) (storage : 81*dU = 4*(p-1/2)) :
    first p - first (1/2) = (81/4)*log 2*dU - kl p (1/2) ∧
    both p - both (1/2) = -kl p (1/2) := by
  have s := subtract p (1/2) (by norm_num) (by norm_num)
  rw [show (1:ℝ)-1/2=1/2 by norm_num] at s
  rw [extension, extension]
  constructor <;> linarith only [s, congrArg (fun t => t * log 2) storage]

private theorem log_bounds (x y : ℝ) (hx : 0 ≤ x) (hy : 0 < y) :
    x-y ≤ x*log (x/y) ∧ x*log (x/y) ≤ x*(x/y-1) := by
  rcases hx.eq_or_lt with h | h
  · rw [← h]
    simp [hy.le]
  have n := mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos hy h)) h.le
  constructor
  · rw [show y / x = (x/y)⁻¹ by rw [inv_div], log_inv] at n
    rw [inv_div, mul_sub, mul_div_cancel₀ _ h.ne'] at n
    linarith
  · exact mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos h hy)) h.le

/-- Global maximum and quadratic tolerance for a miss in the nonzero rate. -/
theorem sharp (p : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1) :
    let gap := log 3 - (3/2)*log 2
    gap - (9/2)*(p-2/3)^2 ≤ first p - first (1/2) ∧
    first p - first (1/2) ≤ gap := by
  have m := subtract p (2/3) (by norm_num) (by norm_num)
  have a := log_bounds p (2/3) hp (by norm_num)
  have b := log_bounds (1-p) (1-2/3) (by linarith) (by norm_num)
  have f : first (2/3) = log 3 := by
    unfold first negMulLog
    rw [show (1:ℝ)-2/3=1/3 by norm_num, show (2:ℝ)/3/2=1/3 by norm_num,
      log_div one_ne_zero (by norm_num), log_one]
    ring
  have g : first (1/2) = (3/2)*log 2 := by
    unfold first
    rw [halve, show (1:ℝ)-1/2=1/2 by norm_num]
    unfold negMulLog
    rw [log_div one_ne_zero (by norm_num), log_one]
    ring
  have k : log 2 + log (1-2/3) - log (2/3) = 0 := by
    rw [show (1:ℝ)-2/3=1/3 by norm_num, log_div one_ne_zero (by norm_num),
      log_div (by norm_num) (by norm_num), log_one]
    ring
  rw [f,k] at m
  unfold kl at m
  dsimp only
  have c := add_le_add a.2 b.2
  rw [show p*(p/(2/3)-1) + (1-p)*((1-p)/(1-2/3)-1) = 9/2*(p-2/3)^2 by ring] at c
  constructor <;> linarith only [a.1, b.1, c, m, g]

theorem gap_positive : 0 < log 3 - 3/2*log 2 := by
  have step := log_lt_log (by norm_num : (0:ℝ)<2^3) (by norm_num : (2:ℝ)^3<3^2)
  rw [log_pow,log_pow] at step
  norm_num at step
  linarith

/-- Compare the same volume and a measured area loss L, allowing slack. -/
theorem required_loss (p η L slack : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (budget : first p - first (1/2) ≤ η*L + slack) :
    log 3 - (3/2)*log 2 - (9/2)*(p-2/3)^2 - slack ≤ η*L := by
  linarith only [(sharp p hp hp').1, budget]

/-- If the area readout is a fixed score on the four closures its mean
is affine. Local stationarity then fixes the held mean at 2/3 exactly. -/
theorem held_affine (η A B : ℝ)
    (peak : IsLocalMax (fun p => first p + η*((1-p)*A+p*B)) (1/2)) :
    η * (((1-1/2)*A+(1/2)*B) - ((1-2/3)*A+(2/3)*B)) = log 2 / 6 := by
  have x := (hasDerivAt_id' ((1:ℝ)/2)).const_sub 1
  have y := (hasDerivAt_id' ((1:ℝ)/2)).div_const 2
  have h := (hasDerivAt_negMulLog (by norm_num : (1:ℝ)-1/2 ≠ 0)).comp (1/2) x
  have j := (hasDerivAt_negMulLog (by norm_num : (1:ℝ)/2/2 ≠ 0)).comp (1/2) y
  have a := ((x.mul_const A).add ((hasDerivAt_id' ((1:ℝ)/2)).mul_const B)).const_mul η
  have d := peak.hasDerivAt_eq_zero ((h.add (j.const_mul 2)).add a)
  rw [show (1:ℝ)-1/2=1/2 by norm_num,
    log_div (by norm_num : (1:ℝ)/2 ≠ 0) (by norm_num : (2:ℝ) ≠ 0)] at d
  linarith only [d]

/-- A and B are the quiet and active mean areas in units of η.
A pointwise ratio cap transfers to these two averages. -/
theorem required_capacity (A B r : ℝ) (ratio : A ≤ r*B)
    (held : ((1-1/2)*A+(1/2)*B) - ((1-2/3)*A+(2/3)*B) = log 2 / 6) :
    (r+1)*log 2 ≤ 2*(r-1)*((A+B)/2) := by
  linarith only [ratio, held, congrArg (fun t => r*t) held]

/-- The permutation runs anticlockwise around the convex hull. Fix unused
points and include the origin with zero coordinates. The trace is computed
in proper Cartesian lengths and L is the distance light travels per write. -/
theorem hull_bound {ι : Type*} [Fintype ι] (next : Equiv.Perm ι)
    (x y v : ι → ℝ) (L A floor : ℝ) (pos : 0 < floor)
    (low : ∀ i, floor ≤ v i)
    (trace : ∑ i, v i * (x i ^ 2 + y i ^ 2) = 4 * L^2)
    (cover : 2*A ≤ ∑ i, (x i * y (next i) - y i * x (next i))) :
    floor*A ≤ 2 * L^2 := by
  let r (i : ι) := x i ^ 2 + y i ^ 2
  have wedge : ∀ i, 2*(x i * y (next i) - y i * x (next i)) ≤ r i + r (next i) := by
    intro i
    unfold r
    linarith only [sq_nonneg (x i - y (next i)), sq_nonneg (y i + x (next i))]
  have poly := Finset.sum_le_sum (s := Finset.univ) (fun i _ => wedge i)
  rw [← Finset.mul_sum, Finset.sum_add_distrib, Equiv.sum_comp next r] at poly
  have twice : 2*A ≤ ∑ i, r i := by linarith only [poly,cover]
  have bound : ∑ i, floor * r i ≤ ∑ i, v i * r i := by
    apply Finset.sum_le_sum
    intro i _
    exact mul_le_mul_of_nonneg_right (low i) (add_nonneg (sq_nonneg _) (sq_nonneg _))
  rw [← Finset.mul_sum] at bound
  have t : ∑ i, v i * r i = 4 * L^2 := trace
  linarith only [mul_le_mul_of_nonneg_left twice pos.le, bound, t]

assert_no_sorry hull_bound
assert_no_sorry split
assert_no_sorry extension
assert_no_sorry exact_balance
assert_no_sorry sharp
assert_no_sorry gap_positive
assert_no_sorry required_loss
assert_no_sorry held_affine
assert_no_sorry required_capacity

end
end ReciprocalSeam.QImplication
