import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite cancellation of two opposite contact samples on an angular
midpoint grid. The lag response and geometric calibration are inputs. -/

namespace ReciprocalSeam.ConeReturn

open Finset

/-- No smoothness, positivity or approximation assumption on the replies. -/
theorem telescope {V : Type*} [AddCommGroup V] (F : ℕ → V) (J d : ℕ) :
    ∑ i ∈ range J, (F i - F (i + d)) =
      ∑ i ∈ range d, (F i - F (J + i)) := by
  rw [sum_sub_distrib, sum_sub_distrib, sub_eq_sub_iff_add_eq_add,
    ← sum_range_add, Nat.add_comm J d, sum_range_add]
  simp only [Nat.add_comm d]

noncomputable section

/-- Extend the midpoint formula past the last bin for the right cluster. -/
def u (J : ℕ) (R : ℝ) (i : ℕ) : ℝ :=
  -R + (2*(i : ℝ) + 1)*R / (J : ℝ)

/-- At R = mh a shift by d bins moves the sample through both lags. -/
theorem mesh (m d : ℕ) (h : ℝ) :
    (d : ℝ) * (m*h) = ((m*d : ℕ) : ℝ) * h := by
  push_cast
  ring

theorem contacts {V : Type*} [AddCommGroup V] (f : ℝ → V)
    {J d : ℕ} {R h : ℝ} (hJ : 0 < J) (grid : (d : ℝ)*R = J*h) :
    ∑ i ∈ range J, (f (u J R i - h) - f (u J R i + h)) =
      ∑ i ∈ range d, (f (u J R i - h) - f (u J R (J+i) - h)) := by
  have nz : (J : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hJ.ne'
  have shift (i : ℕ) : u J R i + h = u J R (i+d) - h := by
    unfold u
    push_cast
    field_simp
    linear_combination -2 * grid
  simpa only [shift] using telescope (fun i => f (u J R i - h)) J d

private theorem cluster (J n k : ℕ) (R h : ℝ) :
    ∑ i ∈ range n, (u J R (k+i) - h) =
      n*(-R-h) + ((2*(k : ℝ)+n)*n)*R / J := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih]
    unfold u
    push_cast
    ring

/-- Both surviving clusters have exact mean positions for every refinement. -/
theorem centres {J d : ℕ} {R h : ℝ} (hJ : 0 < J) (hd : 0 < d)
    (grid : (d : ℝ)*R = J*h) :
    (∑ i ∈ range d, (u J R i - h)) / d = -R ∧
    (∑ i ∈ range d, (u J R (J+i) - h)) / d = R := by
  have nz : (J : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hJ.ne'
  have nd : (d : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hd.ne'
  have first := cluster J d 0 R h
  simp only [Nat.cast_zero, mul_zero, zero_add] at first
  rw [first, cluster]
  constructor <;> field_simp <;> linear_combination grid

/-- One surviving sample at each end gives the endpoint contrast itself. -/
theorem endpoints {V : Type*} [AddCommGroup V] (f : ℝ → V)
    {J : ℕ} (hJ : 0 < J) (h : ℝ) :
    ∑ i ∈ range J, (f (u J (J*h) i - h) - f (u J (J*h) i + h)) =
      f (-(J*h)) - f (J*h) := by
  have grid : ((1 : ℕ) : ℝ) * (J*h) = J*h := by simp
  have c := centres hJ Nat.one_pos grid
  simp only [sum_range_one, Nat.cast_one, div_one, Nat.add_zero] at c
  rw [contacts f hJ grid, sum_range_one, Nat.add_zero, c.1, c.2]

assert_no_sorry telescope
assert_no_sorry mesh
assert_no_sorry contacts
assert_no_sorry centres
assert_no_sorry endpoints

end
end ReciprocalSeam.ConeReturn
