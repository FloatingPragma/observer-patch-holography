import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Card
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! A finite calibration test for mixtures of charged gate appointments.
The exit calculations give the attenuations and the coefficients of the
three readings. The theorem checks what proportional readings imply about
the signed field work. It assumes the same ticket law at both ends. -/
namespace ReciprocalSeam.Gateway.Transfer
set_option autoImplicit false

variable {ι : Type*} [DecidableEq ι]

/-- Eliminate one attenuation by differencing consecutive moments. -/
theorem moments (z : ι → ℝ) (distinct : Function.Injective z)
    (s : Finset ι) (a : ι → ℝ)
    (zero : ∀ k : ℕ, k < s.card → ∑ j ∈ s, a j * z j ^ k = 0) :
    ∀ j ∈ s, a j = 0 := by
  induction s using Finset.induction_on generalizing a with
  | empty => simp
  | @insert i s hi ih =>
    rw [Finset.card_insert_of_notMem hi] at zero
    have vanish := ih (fun j => a j * (z j - z i)) (by
      intro k hk
      have lo := zero k (Nat.lt_succ_of_lt hk)
      have up := zero (k + 1) (Nat.succ_lt_succ hk)
      calc
        _ = ∑ j ∈ insert i s, a j * (z j - z i) * z j ^ k := by
          rw [Finset.sum_insert hi]
          simp
        _ = (∑ j ∈ insert i s, a j * z j ^ (k + 1)) -
            (∑ j ∈ insert i s, a j * z j ^ k) * z i := by
          rw [Finset.sum_mul, ← Finset.sum_sub_distrib]
          apply Finset.sum_congr rfl
          intro j _
          ring
        _ = 0 := by rw [lo, up, zero_mul, sub_zero])
    have rest : ∀ j ∈ s, a j = 0 := by
      intro j hj
      exact (mul_eq_zero.mp (vanish j hj)).resolve_right
        (fun h => hi (distinct (sub_eq_zero.mp h) ▸ hj))
    intro j hj
    rcases Finset.mem_insert.mp hj with rfl | h
    · have start := zero 0 (Nat.zero_lt_succ _)
      simp only [pow_zero, mul_one, Finset.sum_insert hi, Finset.sum_eq_zero rest,
        add_zero] at start
      exact start
    · exact rest j h

/-- Response to excess variance k times the calibration variance. -/
def reading (s : Finset ι) (vis z a : ι → ℝ) (k : ℕ) : ℝ :=
  ∑ j ∈ s, a j * vis j * (1 - z j ^ k)

/-- p is the unsigned share and b is the signed share times squared winding.
The positive target t includes the known conversion between the two readers. -/
theorem calibration (s : Finset ι) (vis z p b : ι → ℝ) (t : ℝ)
    (visible : ∀ j ∈ s, 0 < vis j) (atten : ∀ j ∈ s, z j < 1)
    (distinct : Function.Injective z)
    (agree : ∀ k : ℕ, 0 < k → k ≤ s.card →
      reading s vis z b k = t * reading s vis z p k) :
    ∀ j ∈ s, b j = t * p j := by
  let a := fun j => (b j - t * p j) * vis j
  have diff : ∀ k : ℕ, k ≤ s.card → ∑ j ∈ s, a j * (1 - z j ^ k) = 0 := by
    intro k hk
    by_cases h : k = 0
    · simp [h]
    calc
      _ = reading s vis z b k - t * reading s vis z p k := by
        unfold reading
        rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl
        intro j _
        dsimp [a]
        ring
      _ = 0 := sub_eq_zero.mpr (agree k (Nat.pos_of_ne_zero h) hk)
  have vanish := moments z distinct s (fun j => a j * (1 - z j)) (by
    intro k hk
    calc
      _ = (∑ j ∈ s, a j * (1 - z j ^ (k + 1))) -
          (∑ j ∈ s, a j * (1 - z j ^ k)) := by
        rw [← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl
        intro j _
        ring
      _ = 0 := by rw [diff (k+1) hk, diff k hk.le, sub_zero])
  intro j hj
  have aj := (mul_eq_zero.mp (vanish j hj)).resolve_right (sub_pos.mpr (atten j hj)).ne'
  exact sub_eq_zero.mp ((mul_eq_zero.mp aj).resolve_right (visible j hj).ne')

/-- At positive constant optical to clock ratio the red minus blue field
work is strictly negative, for any finite number of distinct windings. -/
theorem work_negative (s : Finset ι) (vis z p b : ι → ℝ) (t scale : ℝ)
    (visible : ∀ j ∈ s, 0 < vis j) (atten : ∀ j ∈ s, z j < 1)
    (distinct : Function.Injective z) (norm : ∑ j ∈ s, p j = 1)
    (positive : 0 < t) (unit : 0 < scale)
    (agree : ∀ k : ℕ, 0 < k → k ≤ s.card →
      reading s vis z b k = t * reading s vis z p k) :
    -scale * (∑ j ∈ s, b j) < 0 := by
  have same := calibration s vis z p b t visible atten distinct agree
  rw [Finset.sum_congr rfl same, ← Finset.mul_sum, norm, mul_one]
  exact mul_neg_of_neg_of_pos (neg_lt_zero.mpr unit) positive

/-- For a fixed sender, lag and station, varying the background multiplies
each red minus blue response by a power of its attenuation. The transfer
coefficient f can have either sign but must be nonzero at each winding. -/
theorem active_work_negative (s : Finset ι) (f z p b : ι → ℝ) (t scale : ℝ)
    (signal : ∀ j ∈ s, f j ≠ 0) (distinct : Function.Injective z)
    (norm : ∑ j ∈ s, p j = 1) (positive : 0 < t) (unit : 0 < scale)
    (agree : ∀ k : ℕ, k < s.card →
      ∑ j ∈ s, b j * f j * z j ^ k = t * ∑ j ∈ s, p j * f j * z j ^ k) :
    -scale * (∑ j ∈ s, b j) < 0 := by
  have vanish := moments z distinct s (fun j => (b j - t * p j) * f j) (by
    intro k hk
    calc
      _ = (∑ j ∈ s, b j * f j * z j ^ k) - t * (∑ j ∈ s, p j * f j * z j ^ k) := by
        rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl
        intro j _
        ring
      _ = 0 := sub_eq_zero.mpr (agree k hk))
  have same : ∀ j ∈ s, b j = t * p j := by
    intro j hj
    exact sub_eq_zero.mp ((mul_eq_zero.mp (vanish j hj)).resolve_right (signal j hj))
  rw [Finset.sum_congr rfl same, ← Finset.mul_sum, norm, mul_one]
  exact mul_neg_of_neg_of_pos (neg_lt_zero.mpr unit) positive

/-- A two-winding control. Matching the slopes at zero variance leaves
a strictly positive discrepancy at every positive finite variance. -/
theorem weak_match_misses (x u v : ℝ) (atten : x < 1) (positive : 0 < v)
    (slope : u = 16 * v) :
    0 < u * (1 - x) - v * (1 - x ^ 16) := by
  rw [slope, show 16 * v * (1 - x) - v * (1 - x ^ 16) =
    v * ((1 - x ^ 8)^2 + 2 * (1 - x ^ 4)^2 + 4 * (1 - x ^ 2)^2 + 8 * (1 - x)^2)
      by ring]
  apply mul_pos positive
  linarith only [sq_nonneg (1 - x ^ 8), sq_nonneg (1 - x ^ 4), sq_nonneg (1 - x ^ 2),
    sq_pos_of_pos (sub_pos.mpr atten)]

assert_no_sorry moments
assert_no_sorry calibration
assert_no_sorry work_negative
assert_no_sorry active_work_negative
assert_no_sorry weak_match_misses
end ReciprocalSeam.Gateway.Transfer
