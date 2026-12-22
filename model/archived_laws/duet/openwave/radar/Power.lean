import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# A return test using joint wait moments through total degree two

The same finite arms and weights must serve all six readings. A weight
may include the chance of the return and depend arbitrarily on both
rates. It need not be normalized. The moment formula assumes the selected
wait words have the indicated powers without changing the underlying rates.
Its realization by an observer protocol is a separate premise.

Here a is the ready rate at the first arrival and u is the rate back
at home after reversal. The blank prediction is u = z a. In the
reciprocal alternative either multiplier may occur at each arm. This
test alone cannot choose between a multiplier and its inverse.
-/

namespace OPH.Duet.Power

noncomputable section

variable {ι : Type*} (I : Finset ι) (W a u : ι → ℝ) (z : ℝ)

def M (k l : ℕ) : ℝ :=
  ∑ i ∈ I, W i * (1 - a i)^k * (1 - u i)^l

def Q : ℝ := ∑ i ∈ I, W i * (u i - z * a i)^2

def N : ℝ := ∑ i ∈ I, W i * a i * u i

theorem read_N :
    N I W a u = M I W a u 0 0 - M I W a u 1 0 - M I W a u 0 1 + M I W a u 1 1 := by
  unfold N M
  simp only [← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl (fun i _ => by ring)

theorem read_Q :
    Q I W a u z =
      (1 - z)^2 * M I W a u 0 0 + 2*z*(1 - z) * M I W a u 1 0
      - 2*(1 - z) * M I W a u 0 1 + z^2 * M I W a u 2 0
      - 2*z * M I W a u 1 1 + M I W a u 0 2 := by
  unfold Q M
  simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl (fun i _ => by ring)

theorem Q_nonneg (positive : ∀ i ∈ I, 0 < W i) :
    0 ≤ Q I W a u z :=
  Finset.sum_nonneg (fun i hi => mul_nonneg (positive i hi).le (sq_nonneg _))

/-- A nonzero discrepancy cannot disappear by cancellation between arms.
Strict positivity is only needed on the support being tested. -/
theorem blank_iff (positive : ∀ i ∈ I, 0 < W i) :
    Q I W a u z = 0 ↔ ∀ i ∈ I, u i = z * a i := by
  unfold Q
  rw [Finset.sum_eq_zero_iff_of_nonneg
    (fun i hi => mul_nonneg (positive i hi).le (sq_nonneg _))]
  constructor
  · intro each i hi
    have h := (mul_eq_zero.mp (each i hi)).resolve_left (positive i hi).ne'
    exact sub_eq_zero.mp (sq_eq_zero_iff.mp h)
  · intro each i hi
    rw [each i hi, sub_self, zero_pow (by decide : 2 ≠ 0), mul_zero]

theorem N_pos (arms : I.Nonempty) (positive : ∀ i ∈ I, 0 < W i)
    (arrival : ∀ i ∈ I, 0 < a i) (back : ∀ i ∈ I, 0 < u i) :
    0 < N I W a u :=
  Finset.sum_pos (fun i hi =>
    mul_pos (mul_pos (positive i hi) (arrival i hi)) (back i hi)) arms

/-- The same multiplier survives either orientation on a single arm. -/
theorem arm {w r t x : ℝ} (hx : 0 < x)
    (law : t = z * r * x ∨ t = z * r / x) :
    w * (t - z * r)^2 = 2 * z * (w * r * t) * ((x + x⁻¹) / 2 - 1) := by
  rcases law with rfl | rfl <;> field_simp <;> ring

theorem factor {x : ℝ} (hx : 0 < x)
    (law : ∀ i ∈ I, u i = z * a i * x ∨ u i = z * a i / x) :
    Q I W a u z = 2 * z * N I W a u * ((x + x⁻¹) / 2 - 1) := by
  unfold Q N
  rw [Finset.mul_sum, Finset.sum_mul]
  exact Finset.sum_congr rfl (fun i hi => arm z hx (law i hi))

/-- No assumption on the relative mass of the two orientations is needed. -/
theorem recover {x : ℝ} (hx : 0 < x) (hz : 0 < z)
    (arms : I.Nonempty) (positive : ∀ i ∈ I, 0 < W i)
    (arrival : ∀ i ∈ I, 0 < a i) (back : ∀ i ∈ I, 0 < u i)
    (law : ∀ i ∈ I, u i = z * a i * x ∨ u i = z * a i / x) :
    Q I W a u z / (2 * z * N I W a u) = (x + x⁻¹) / 2 - 1 := by
  have hd := mul_pos (mul_pos (by norm_num : (0 : ℝ) < 2) hz)
    (N_pos I W a u arms positive arrival back)
  rw [factor I W a u z hx law, mul_comm (2 * z * N I W a u), mul_div_cancel_right₀ _ hd.ne']

theorem strict_signal {x : ℝ} (hx : 0 < x) (ne : x ≠ 1) :
    0 < (x + x⁻¹) / 2 - 1 := by
  have form : (x + x⁻¹) / 2 - 1 = (x - 1)^2 / (2 * x) := by
    field_simp
    ring
  rw [form]
  exact div_pos (sq_pos_of_ne_zero (sub_ne_zero.mpr ne))
    (mul_pos (by norm_num) hx)

assert_no_sorry read_N
assert_no_sorry read_Q
assert_no_sorry Q_nonneg
assert_no_sorry blank_iff
assert_no_sorry N_pos
assert_no_sorry arm
assert_no_sorry factor
assert_no_sorry recover
assert_no_sorry strict_signal

end
end OPH.Duet.Power
