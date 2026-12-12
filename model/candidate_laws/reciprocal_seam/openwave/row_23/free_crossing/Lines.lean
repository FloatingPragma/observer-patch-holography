import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-! Scalar identities on one retarded line, conditional on the measured
price recurrence and on a common sign for any additional line weights. -/
namespace ReciprocalSeam.OW23.FreeCrossing

theorem signed_bill (e d w : ℝ) :
    ((e+d+w)^2 - (e+d)^2 - ((e+w)^2-e^2))/18 = w*d/9 := by ring

theorem one_record (a L T : ℝ) (visible : a ≠ 0) (quiet : a*(L-T) = 0) :
    L = T := sub_eq_zero.mp ((mul_eq_zero.mp quiet).resolve_left visible)

theorem one_late (q : ℝ) (small : 0 ≤ q) (large : q ≤ 1) :
    1 - 2*(11/18)*q + q^2 ≤ 1 := by
  nlinarith [mul_nonneg small (sub_nonneg.mpr large)]

noncomputable def m9 (x : ℝ) : ℝ :=
  128*x^7 + 128*x^6 - 96*x^5 - 96*x^4 + 24*x^3 + 24*x^2 + 4*x + 4

theorem ninth (x : ℝ) :
    2*(1-x)*m9 x = 9 - (256*x^8 - 448*x^6 + 240*x^4 - 40*x^2 + 1) := by
  unfold m9
  ring

noncomputable def remainderLine (x : ℝ) : ℝ :=
  128*x^5 + 2560*x^4/9 + 5504*x^3/27 + 34208*x^2/729 +
  34264*x/6561 + 253096/19683

theorem tangent (x : ℝ) :
    m9 x - 4720723/531441 * (2*(1+x)) + 29603200/1594323 =
      (x-11/18)^2 * remainderLine x := by
  unfold m9 remainderLine
  ring

theorem all_lines (x : ℝ) (h : -1 ≤ x) : 3 ≤ remainderLine x := by
  by_cases h0 : 0 ≤ x
  · have : remainderLine x - 3 =
        128*x^5 + 2560*x^4/9 + 5504*x^3/27 + 34208*x^2/729 +
        34264*x/6561 + 194047/19683 := by unfold remainderLine; ring
    apply sub_nonneg.mp
    rw [this]
    positivity
  · have hx : 0 ≤ x+1 := by linarith
    have hy : 0 ≤ -x := by linarith
    have : remainderLine x - 3 =
        (194047*(x+1)^5 + 867443*(x+1)^4*(-x) + 2452918*(x+1)^3*(-x)^2 +
        82150*(x+1)^2*(-x)^3 + 903803*(x+1)*(-x)^4 + 81751*(-x)^5)/19683 :=
          by unfold remainderLine; ring
    apply sub_nonneg.mp
    rw [this]
    positivity

theorem free_lines (x : ℝ) (h : 1/2 ≤ x) : 74 ≤ remainderLine x := by
  have hx : 0 ≤ x-1/2 := sub_nonneg.mpr h
  have : remainderLine x - 74 =
      (2519424*(x-1/2)^5 + 11897280*(x-1/2)^4 + 21508416*(x-1/2)^3 +
        18489600*(x-1/2)^2 + 7622400*(x-1/2) + 9058)/19683 :=
          by unfold remainderLine; ring
  apply sub_nonneg.mp
  rw [this]
  positivity

end ReciprocalSeam.OW23.FreeCrossing
