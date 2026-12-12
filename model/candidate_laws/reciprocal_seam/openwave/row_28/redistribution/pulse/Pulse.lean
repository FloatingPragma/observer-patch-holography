import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Modal and detector implications of the centred flux comparison. -/
namespace CentreFlux

open Real

theorem midpoint (θ x : ℝ) :
    sin x + sin (x+θ) = 2 * sin (x+θ/2) * cos (θ/2) := by
  have h := sin_sub (x + θ/2) (θ/2)
  have g := sin_add (x + θ/2) (θ/2)
  rw [show x + θ/2 - θ/2 = x by ring] at h
  rw [show x + θ/2 + θ/2 = x+θ by ring] at g
  rw [h, g]
  ring

theorem modal {v w lam : ℝ} (t : ℝ)
    (gain : lam * v^2 = sin t ^ 2) (mix : w = 2 * v^2) :
    lam * w = 1 - cos (2*t) := by
  rw [mix, cos_two_mul]
  linarith [sin_sq_add_cos_sq t]

theorem recover {a b c W d x y z : ℝ} (pos : 0 < W)
    (diag : W*d = W*a-a^2) (ab : W*x = a*b)
    (ac : W*y = a*c) (bc : W*z = b*c) : (a-d)*z = x*y ∧ a*b=W*x := by
  refine ⟨?_,ab.symm⟩
  apply mul_left_cancel₀ (pow_ne_zero 2 pos.ne')
  calc
    W^2*((a-d)*z) = (W*a-W*d)*(W*z) := by ring
    _ = (a*b)*(a*c) := by rw [diag,bc]; ring
    _ = W^2*(x*y) := by rw [← ab,← ac]; ring

def score (a b c d e f g : ℝ) : ℝ :=
  -796*a - 999*b + 66*c - 128*d + 177*e - 76*f + 652*g

theorem shape (x y : ℝ) :
    score (x-y) (-y) (-5*y) (x-y) (-5*y) (5*x-25*y) (2*x-4*y) = 0 := by
  unfold score
  ring

theorem held {a b c d e f g x y : ℝ}
    (aa : a=x-y) (ab : b= -y) (ac : c= -5*y)
    (bb : d=x-y) (bc : e= -5*y) (cc : f=5*x-25*y)
    (gap : 37/100 < score a b c d e f g) :
    37/65200 < g-(2*x-4*y) := by
  unfold score at gap
  linarith

assert_no_sorry midpoint
assert_no_sorry modal
assert_no_sorry recover
assert_no_sorry shape
assert_no_sorry held
end CentreFlux
