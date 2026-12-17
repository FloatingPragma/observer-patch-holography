import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional finite implications for the recorded walk. Local signs,
occupancy data, the twelve pass calibrations and the angle test are
inputs. The clock applies to active contacts of the marked holder. -/
namespace ReciprocalSeamV4.ContactWalk

/-- A balanced visit of two endpoints forces equal launch rates
when the measured distribution is stationary. -/
theorem balanced (x y : ℝ) (hold : (x+y)/2=x) : x=y := by linarith

/-- One direction of the two projected sides, in a matched frame.
The first and second end use opposite axes. Conservation of the mark
gives the same displacement, including a stay. -/
theorem sameStep (a b c d n : ℝ) (before : a+b=1)
    (afterwards : c+d=1) : -(c-a)*n = -(d-b)*(-n) := by
  have eq : d-b = -(c-a) := by linarith
  rw [eq]
  ring

/-- At any logged crossing, reading one end fixes both the other end's
values. The left update delta and the right update delta are opposite. -/
theorem complement (a b c d : ℝ) (before : a+b=1)
    (afterwards : c+d=1) : b=1-a ∧ d=1-c ∧ d-b= -(c-a) := by
  constructor
  · linarith
  constructor <;> linarith

/-- The overlap test on the even sector fixes the zero-sign weight.
Here p is the odd probability and w the common background fraction. -/
theorem uniformEven (w p : ℝ) (rate : p=1/7)
    (comparison : (1-3*p)*(2*w-1)/15 = 0) : w=1/2 := by
  rw [rate] at comparison
  linarith

/-- Sector weights per independent outcome, then the phase of the
odd mode per contact in the sign convention for amplitudes. -/
theorem phase (p : ℝ) (measured : p=1/7) :
    let s := Real.log ((1-p)/6/(p/3))
    s = Real.log 3 ∧
    Complex.exp (-(((Real.pi/(2*s)*s : ℝ) : ℂ) * Complex.I)) = -Complex.I := by
  dsimp
  rw [measured, show (1-(1:ℝ)/7)/6/(1/7/3)=3 by norm_num]
  constructor
  · rfl
  have hn : Real.log 3 ≠ 0 := (Real.log_pos (by norm_num : (1:ℝ)<3)).ne'
  rw [show Real.pi/(2*Real.log 3)*Real.log 3 = Real.pi/2 by field_simp,
    Complex.ofReal_div,Complex.ofReal_ofNat,Complex.exp_neg,
    Complex.exp_pi_div_two_mul_I,Complex.inv_I]

/-- Independent crossing directions for the witnessed B C D D G path.
Use the three off-diagonal products c, -c, c. -/
theorem gram (c : ℝ) (positive : 0<c) (squared : 5*c^2=1) :
    0 < (1-c*c) - c*(c+c*c) - c*(c*c+c) := by
  have hi : c < 1/2 := by nlinarith
  rw [show (1-c*c) - c*(c+c*c) - c*(c*c+c) =
    (1+c)^2*(1-2*c) by ring]
  exact mul_pos (pow_pos (by linarith : 0<1+c) _) (by linarith)

/-- The stay is timed. Dropping the third exposure changes the inferred
mean velocity, even when the two displacement reports agree. -/
theorem stayTime (d u : ℝ) (moved : 0<d) (tick : 0<u) :
    d/(4*u) < d/(3*u) := by
  apply (div_lt_div_iff₀ (by linarith : 0<4*u) (by linarith : 0<3*u)).mpr
  nlinarith [mul_pos moved tick]

/-- Squared amplitudes of the two routes when B is read after the
second BC visit. Their real cross term changes the observed frequency. -/
theorem returnAtB (x y z w : ℝ) (first : x^2+y^2=1/16)
    (second : z^2+w^2=1/8) (crossTerm : x*z+y*w= -(1/16)) :
    (x+z)^2+(y+w)^2=1/16 ∧ x^2+y^2+(z^2+w^2)=3/16 := by
  constructor <;> nlinarith

assert_no_sorry balanced
assert_no_sorry sameStep
assert_no_sorry complement
assert_no_sorry uniformEven
assert_no_sorry phase
assert_no_sorry gram
assert_no_sorry stayTime
assert_no_sorry returnAtB
end ReciprocalSeamV4.ContactWalk
