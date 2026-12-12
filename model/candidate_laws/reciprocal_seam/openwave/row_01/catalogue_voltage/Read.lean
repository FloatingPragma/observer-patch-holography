import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OpeningRead

noncomputable def bill (v w : ℝ) : ℝ := ((v+w)^2-v^2)/36
noncomputable def meanBill (v t : ℝ) : ℝ := (bill v (3*t) + bill v (3*(1-t)))/2
noncomputable def square (t : ℝ) : ℝ := ((-t/3)^2 + (-(1-t)/3)^2)/2

theorem common_mean (t : ℝ) : ((-t/3) + (-(1-t)/3))/2 = -(1/6) := by ring

theorem compensating (v t : ℝ) :
    meanBill v t = 0 ↔ 153*(1-2*t)^2 = -(153+204*v) := by
  unfold meanBill bill
  constructor <;> intro h <;> nlinarith

theorem centered (v t : ℝ) (parent : bill v 3 = 0) :
    meanBill v t = t*(t-1)/4 ∧ meanBill v t = 9*square t/4 - 1/8 := by
  unfold bill at parent
  have h : v = -(3/2) := by nlinarith
  rw [h]
  unfold meanBill bill square
  constructor <;> ring

theorem whole (v t : ℝ) (parent : bill v 3 = 0) :
    (meanBill v t = 0 ↔ square t = 1/18) ∧
    (meanBill v t = 0 ↔ t = 0 ∨ t = 1) := by
  have h := centered v t parent
  constructor
  · rw [h.2]
    constructor <;> intro h1 <;> linarith
  · rw [h.1]
    constructor
    · intro eq
      have z : t*(t-1) = 0 := by linarith
      exact (mul_eq_zero.mp z).imp_right sub_eq_zero.mp
    · rintro (rfl|rfl) <;> ring

assert_no_sorry common_mean
assert_no_sorry compensating
assert_no_sorry centered
assert_no_sorry whole

end ReciprocalSeam.OpeningRead
