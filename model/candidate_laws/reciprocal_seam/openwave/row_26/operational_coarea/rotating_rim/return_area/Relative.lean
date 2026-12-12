import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A comparison of two observable frequencies. Q is the measured joint law of
the masks before the trigger, on its support. The baseline accepts a mask i
with probability 7^(-K i). Its conditional law is the reference P₀. The new
statistic is minus relative entropy against Q. Identifying this statistic
with thermodynamic entropy, or a count with proper area, requires separate
physical hypotheses. No independence of the masks is assumed.
-/

namespace ReciprocalSeam.ReturnArea.Relative
noncomputable section
open Real
set_option autoImplicit false

variable {ι : Type*} [Fintype ι]

/-- Finite relative entropy on the support of the second distribution.
All uses below have positive denominator. A zero numerator contributes zero. -/
def kl (p q : ι → ℝ) := ∑ i, p i * log (p i / q i)

def mean (p : ι → ℝ) (k : ι → ℕ) := ∑ i, p i * (k i : ℝ)

def rate (q : ι → ℝ) (k : ι → ℕ) := ∑ i, q i / 7 ^ k i

def baseline (q : ι → ℝ) (k : ι → ℕ) (i : ι) :=
  (q i / 7 ^ k i) / rate q k

variable (q : ι → ℝ) (k : ι → ℕ)
variable (hq : ∀ i, 0 < q i) (total : ∑ i, q i = 1)

include hq total

theorem rate_pos : 0 < rate q k := by
  have h : (Finset.univ : Finset ι).Nonempty := by
    by_contra he
    rw [Finset.not_nonempty_iff_eq_empty.mp he, Finset.sum_empty] at total
    exact zero_ne_one total
  exact Finset.sum_pos (fun i _ => div_pos (hq i) (by positivity)) h

theorem normalized : ∑ i, baseline q k i = 1 := by
  unfold baseline
  simp_rw [div_eq_mul_inv _ (rate q k)]
  rw [← Finset.sum_mul]
  exact mul_inv_cancel₀ (rate_pos q k hq total).ne'

theorem positive (i : ι) : 0 < baseline q k i :=
  div_pos (div_pos (hq i) (by positivity)) (rate_pos q k hq total)

theorem ratio (i : ι) :
    log (baseline q k i / q i) = -(k i : ℝ) * log 7 - log (rate q k) := by
  have h : (7 : ℝ) ^ k i ≠ 0 := by positivity
  have hu := (hq i).ne'
  rw [log_div (positive q k hq total i).ne' hu, baseline,
      log_div (div_ne_zero hu h) (rate_pos q k hq total).ne', log_div hu h, log_pow]
  ring

theorem decomposition (p : ι → ℝ) (hp : ∑ i, p i = 1) :
    kl p q = kl p (baseline q k) - log 7 * mean p k - log (rate q k) := by
  have term (i : ι) :
      p i * log (p i / q i) =
      p i * log (p i / baseline q k i) -
      log 7 * (p i * (k i : ℝ)) - p i * log (rate q k) := by
    by_cases hz : p i = 0
    · simp [hz]
    have hr := ratio q k hq total i
    rw [log_div (positive q k hq total i).ne' (hq i).ne'] at hr
    rw [log_div hz (hq i).ne', log_div hz (positive q k hq total i).ne']
    linear_combination p i * hr
  unfold kl mean
  simp_rw [term]
  rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
      ← Finset.sum_mul, hp, one_mul]

/-- The exact finite change in the negative divergence, allowing arbitrary
joint reweightings of accepted records, even dropping some outcomes. -/
theorem finite_change (p : ι → ℝ) (hp : ∑ i, p i = 1) :
    kl (baseline q k) q - kl p q =
    log 7 * (mean p k - mean (baseline q k) k) - kl p (baseline q k) := by
  have hz : kl (baseline q k) (baseline q k) = 0 := by
    unfold kl
    exact Finset.sum_eq_zero fun i _ => by
      rw [div_self (positive q k hq total i).ne', log_one, mul_zero]
  rw [decomposition q k hq total (baseline q k) (normalized q k hq total),
      decomposition q k hq total p hp, hz]
  ring

omit hq total in
private theorem bounds (x y : ℝ) (hx : 0 ≤ x) (hy : 0 < y) :
    x - y ≤ x * log (x/y) ∧
    x * log (x/y) ≤ (x-y)^2/y + (x-y) := by
  rcases hx.eq_or_lt with h | h
  · rw [← h]
    constructor
    · simp [hy.le]
    · field_simp
      nlinarith
  constructor
  · have a := mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos hy h)) h.le
    rw [log_div hy.ne' h.ne', mul_sub x (y/x), mul_div_cancel₀ _ h.ne', mul_one] at a
    rw [log_div h.ne' hy.ne']
    linarith
  · refine (mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos (div_pos h hy)) h.le).trans ?_
    field_simp
    nlinarith

/-- The remainder is nonnegative and at most quadratic in the frequency
changes. Thus its first variation at the baseline vanishes. -/
theorem remainder_bounds (p : ι → ℝ) (hp : ∑ i, p i = 1) (pos : ∀ i, 0 ≤ p i) :
    0 ≤ kl p (baseline q k) ∧
    kl p (baseline q k) ≤ ∑ i, (p i - baseline q k i)^2 / baseline q k i := by
  have diff : ∑ i, (p i - baseline q k i) = 0 := by
    rw [Finset.sum_sub_distrib, hp, normalized q k hq total, sub_self]
  have h (i : ι) := bounds _ _ (pos i) (positive q k hq total i)
  constructor
  · rw [← diff]
    exact Finset.sum_le_sum fun i _ => (h i).1
  · have upper := Finset.sum_le_sum (s := Finset.univ) fun i _ => (h i).2
    rw [Finset.sum_add_distrib, diff, add_zero] at upper
    exact upper

assert_no_sorry rate_pos
assert_no_sorry normalized
assert_no_sorry positive
assert_no_sorry ratio
assert_no_sorry decomposition
assert_no_sorry finite_change
assert_no_sorry remainder_bounds
end
end ReciprocalSeam.ReturnArea.Relative
