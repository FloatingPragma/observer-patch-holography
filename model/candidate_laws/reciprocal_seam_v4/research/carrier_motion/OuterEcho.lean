import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.OuterEcho
open Finset
variable {I J : Type*} [Fintype I] [Fintype J]

/-- A transfer during the electric part is equivalent in the first
moments to the measured early and late impulses with these two weights. -/
theorem impulse (before after residence transfer : ℝ) :
    before * residence + after * (transfer-residence) =
    (before-after)*residence + after*transfer := by ring

/-- Bound a single projection, including both measurement and pilot errors. -/
theorem project (w e : I → ℝ) (δ : ℝ) (h : ∀ i, |e i| ≤ δ) :
    |∑ i, w i * e i| ≤ (∑ i, |w i|)*δ := by
  rw [sum_mul]
  refine (abs_sum_le_sum_abs ..).trans (sum_le_sum fun i _ => ?_)
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (h i) (abs_nonneg _)

/-- Each bounded current, of either sign, contributes at most the
absolute projection of its measured column. -/
theorem separate (a : I → J → ℝ) (w y : I → ℝ) (x : J → ℝ)
    (hx : ∀ j, |x j| ≤ 1) (δ : ℝ)
    (he : ∀ i, |y i - ∑ j, a i j * x j| ≤ δ) :
    |∑ i, w i * y i| ≤ (∑ j, |∑ i, w i * a i j|) + (∑ i, |w i|)*δ := by
  have decomp : ∑ i, w i * y i =
      (∑ j, (∑ i, w i * a i j)*x j) +
      ∑ i, w i * (y i - ∑ j, a i j * x j) := by
    simp only [mul_sub, sum_sub_distrib, mul_sum, sum_mul, mul_assoc]
    rw [sum_comm (s := (univ : Finset J)) (t := (univ : Finset I))]
    ring
  rw [decomp]
  refine (abs_add_le ..).trans (add_le_add ?_ (project w _ δ he))
  simpa using project (fun j => ∑ i, w i * a i j) x 1 hx

/-- A rounded left row gives an interval for any target coordinate or
linear combination. Its defect need never be rounded to zero. -/
theorem projection_error (b : J → ℝ) (x : J → ℝ) (w e : I → ℝ)
    (δ : ℝ) (hx : ∀ j, |x j| ≤ 1) (he : ∀ i, |e i| ≤ δ)
    (value estimate : ℝ)
    (h : value-estimate = (∑ j, b j*x j) - ∑ i, w i*e i) :
    |value-estimate| ≤ (∑ j, |b j|) + (∑ i, |w i|)*δ := by
  rw [h]
  have hb : |∑ j, b j*x j| ≤ ∑ j, |b j| := by simpa using project b x 1 hx
  exact (abs_sub ..).trans (add_le_add hb (project w e δ he))

theorem full_rank (d r : ℝ) (hp : 0 ≤ d) (hr : r < 1) (h : d ≤ r*d) :
    d = 0 := by
  by_contra h0
  have hd := lt_of_le_of_ne hp (Ne.symm h0)
  nlinarith [mul_pos (sub_pos.mpr hr) hd]

/-- A silent early visit can be recognized on a launch at its own tail.
The two factors are a spectral window probability and a lower bound
on the conditional flip probability. -/
theorem visible (inside per total : ℝ)
    (h : 24/25 ≤ inside) (k : 43/100 ≤ per) (p : inside*per ≤ total) :
    2/5 < total := by nlinarith

/-- In a common basis, a change of home cancels between two events.
The ratio is the second clock duration per first clock duration. -/
theorem velocity (a b c turn dt ds : ℝ) (hs : ds ≠ 0) (ht : dt ≠ 0) :
    ((b*turn+c)-(a*turn+c))/dt = ((b-a)/ds)*turn*(ds/dt) := by
  field_simp
  ring

/-- Every equipped material step has unit length. This is the error
bound for a weighted sum of components along any unit direction. -/
theorem step_error (d e r : I → ℝ) (hd : ∀ i, |d i| ≤ 1)
    (he : ∀ i, |e i| ≤ r i) :
    |∑ i, e i*d i| ≤ ∑ i, r i := by
  have aux : |∑ i, e i*d i| ≤ ∑ i, |e i| := by simpa using project e d 1 hd
  exact aux.trans (sum_le_sum fun i _ => he i)

assert_no_sorry impulse
assert_no_sorry project
assert_no_sorry separate
assert_no_sorry projection_error
assert_no_sorry full_rank
assert_no_sorry visible
assert_no_sorry velocity
assert_no_sorry step_error

end ReciprocalSeamV4.OuterEcho
