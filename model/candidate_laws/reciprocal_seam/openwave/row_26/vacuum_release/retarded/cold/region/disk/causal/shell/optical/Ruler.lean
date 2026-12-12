import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Linear spherical comparison. Coefficients have a common 8π.
The measurement premises and differential identities are in NOTE.md. -/
namespace ReciprocalSeam.OpticalShell
set_option autoImplicit false

theorem ruler (R h lapse grad scale radiusChange radialChange M Y O : ℝ)
    (circ : radiusChange = scale - lapse - R*grad)
    (rad : radialChange = scale + h - lapse)
    (mass : M = R*h) (rest : Y = R^2*grad)
    (optic : 2*O = R*(radialChange-radiusChange)) :
    Y = 2*O-M := by
  linear_combination rest + mass - optic + R * (circ - rad)

/-- b is squared speed, d=M-O and u is the log derivative of M. -/
theorem unique (b d u : ℝ) (speed : 0 < b)
    (empty : u = 0) (radial : 0 ≤ u-2*b*d)
    (side : 0 ≤ (1-b)*u+b*d) : d = 0 := by
  subst u
  have h : b*d = 0 := by linarith
  exact (mul_eq_zero.mp h).resolve_left speed.ne'

theorem band (b d u t er et : ℝ) (upper : u ≤ t) (speed : b ≤ 1)
    (radial : -er ≤ u-2*b*d) (side : -et ≤ (1-b)*u+b*d) :
    2*b*d ≤ t+er ∧ -(1-b)*t-et ≤ b*d := by
  constructor
  · linarith
  · linarith [mul_le_mul_of_nonneg_left upper (sub_nonneg.mpr speed)]

theorem averaged (O Q Y o q eo eq err : ℝ) (shell : Y = 2*O-Q)
    (light : o-eo ≤ O) (space : Q ≤ q+eq) (resolution : 2*eo+eq ≤ err) :
    2*o-q-err ≤ Y := by linarith

theorem inner (J M L Q O Y B : ℝ) (positive : 0 < J)
    (lower : L ≤ M) (growth : M + J*(M-O) ≤ Q+B)
    (release : Y = 2*O-M) :
    J*L-2*(Q-L+B) ≤ J*Y := by
  nlinarith [mul_le_mul_of_nonneg_left lower positive.le]

theorem bracket (left right M O Y : ℝ) (h : left ≤ M) (k : M ≤ right)
    (release : Y = 2*O-M) : 2*O-right ≤ Y ∧ Y ≤ 2*O-left := by
  constructor <;> linarith

assert_no_sorry ruler
assert_no_sorry unique
assert_no_sorry band
assert_no_sorry averaged
assert_no_sorry inner
assert_no_sorry bracket
end ReciprocalSeam.OpticalShell
