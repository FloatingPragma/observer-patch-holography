import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Four calibrated echo comparisons at marker 2. The quadratic lapse jet,
chord means, common optical and physical slopes, and curvature and area
expansions are hypotheses. This file checks only the finite algebra. -/

namespace ReciprocalSeam.RadarClock

noncomputable def root : ℝ := Real.sqrt 5

/-- Diagonal and off-diagonal entries of the inverse Gram matrix. -/
theorem inverse_gram :
    let d := (5 + root)/2
    let o := (5 + 3*root)/4
    d - 2*o/root = 1 ∧ o - (d+o)/root = 0 := by
  have h : root^2 = 5 := Real.sq_sqrt (by norm_num)
  have hp : 0 < root := by unfold root; positivity
  dsimp only
  constructor <;> field_simp <;> linarith only [h]

noncomputable def quad (A B C D E F a b c : ℝ) : ℝ :=
  A*a^2 + B*a*b + C*a*c + D*b^2 + E*b*c + F*c^2

/-- Contraction of the Hessian with the inverse Gram. -/
noncomputable def laplace (A B C D E F : ℝ) : ℝ :=
  (5+root)*(A+D+F) + (5+3*root)/2*(B+C+E)

noncomputable def combine (q₁ q₅ q₆ qX : ℝ) : ℝ :=
  (20+8*root)*q₁ + (10+4*root)*q₅ - (25+11*root)/4*q₆ + (5-root)/4*qX

/-- In order 1,5,6,X, with 2 at the origin. -/
theorem four_chords (A B C D E F : ℝ) :
    let q := quad A B C D E F
    combine (q 0 (-1) 0) (q (-1) 1 (-1)) (q (-1) 2 (-1)) (q 1 0 (-1)) =
      laplace A B C D E F := by
  dsimp only [combine, quad, laplace]
  ring

/-- All six tip readings relative to 2 remove the unknown linear terms
when supplemented by the chord quadratics D on 12 and F on 23. -/
theorem two_chords (u v w A B C D E F : ℝ) :
    let n := fun (a b c : ℝ) => u*a + v*b + w*c + quad A B C D E F a b c;
    -(5+3*root)/2 * n 0 (-1) 0 - (15+5*root)/2 * n 0 0 (-1)
      + (25+11*root)/2 * n (-1) 1 (-1) - (15+7*root)/2 * n (-1) 2 (-1)
      + (5+root)/2 * n 1 0 (-1) - (5+3*root)/2 * n (-1) 0 0
      + (25+11*root)*D + (5+root)*F = laplace A B C D E F := by
  dsimp only [quad, laplace]
  ring

/-- A nonzero Laplacian escapes endpoint readings on both planes. -/
theorem hidden :
    (∀ a b c : ℝ, a+b+c = 0 ∨ a+b+c = -1 →
      (a+b+c) + quad 1 2 2 1 2 1 a b c = 0) ∧
      laplace 1 2 2 1 2 1 = 30 + 12*root ∧ 0 < 30 + 12*root := by
  refine ⟨?_, by unfold laplace; ring, by unfold root; positivity⟩
  intro a b c h
  have eq : quad 1 2 2 1 2 1 a b c = (a+b+c)^2 := by unfold quad; ring
  rw [eq]
  rcases h with h | h <;> rw [h] <;> norm_num

variable {L Q c m D H Eout Eback : ℝ}

/-- Endpoint and unit-interval mean of L t + Q t². -/
theorem chord (tip : c = L + Q) (mean : m = L/2 + Q/3) :
    Q = 3*c - 6*m := by
  rw [tip, mean]
  ring

/-- The average of the two echo slopes removes the linear lapse gradient. -/
theorem echo (tip : c = L + Q) (mean : m = L/2 + Q/3) (hd : 0 < D)
    (out : Eout = H + 2*D*(0-m)) (back : Eback = H + 2*D*(c-m)) :
    Q = 3*((Eout+Eback)/2-H)/D := by
  rw [chord tip mean, out, back]
  field_simp
  ring

/-- Translate optical trace and lapse to fixed-volume area under the
supplied scalar and small-ball conversions. -/
theorem area {r detG π T Sopt Sphys Δn δA : ℝ} (hr : 0 < r)
    (optical : detG*r^4*Sopt = -6*T)
    (physical : Sphys = Sopt - 4*Δn/r^2)
    (ball : 15*δA = -2*π*r^4*Sphys) :
    15*detG*δA = 12*π*T + 8*π*r^2*detG*Δn := by
  calc
    15*detG*δA = detG*(15*δA) := by ring
    _ = -2*π*(detG*r^4*Sopt) + 8*π*r^2*detG*Δn := by
      rw [ball, physical]
      field_simp
      ring
    _ = _ := by rw [optical]; ring

assert_no_sorry inverse_gram
assert_no_sorry four_chords
assert_no_sorry two_chords
assert_no_sorry hidden
assert_no_sorry chord
assert_no_sorry echo
assert_no_sorry area

end ReciprocalSeam.RadarClock
