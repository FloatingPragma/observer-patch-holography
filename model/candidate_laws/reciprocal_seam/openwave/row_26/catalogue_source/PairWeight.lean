import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Util.AssertNoSorry

/-! Persistent projected comparison and two work readings. -/
namespace OPH.ReciprocalSeam.PairWeight

noncomputable def quadratic (l x y : ℝ) := x^2 + l*y^2 - l*x*y/3

theorem conserved (l x y : ℝ) :
    quadratic l (x+l*(y-x/3)/3) (y-x/3) = quadratic l x y := by
  unfold quadratic
  ring

theorem coercive {l : ℝ} (h : 0 < l) (hl : l < 36) (x y : ℝ) :
    (1-l/36)*x^2 ≤ quadratic l x y ∧ 0 < 1-l/36 := by
  have identity : quadratic l x y = (1-l/36)*x^2 + l*(y-x/6)^2 := by
    unfold quadratic
    ring
  rw [identity]
  constructor
  · exact le_add_of_nonneg_right (by positivity)
  · linarith

theorem two_readings {l : ℝ} (hl : 0 < l) (x y : ℝ) :
    x/3 + 3*((x+l*(y-x/3)/3)-x)/l = y := by
  field_simp
  ring

/-- The symmetric electric work split measures x minus the shear. -/
theorem work (l x y a : ℝ) :
    quadratic l (x+a) y - quadratic l (x-a) y = 4*a*(x-l*y/6) := by
  unfold quadratic
  ring

/-- Sum of pair energies in a triple, with the required weights. -/
theorem triple {a b c : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (x y z : ℝ) :
    (a*b*(x-y)^2 + b*c*(y-z)^2 + a*c*(x-z)^2)/(a+b+c) =
    a*x^2 + b*y^2 + c*z^2 - (a*x+b*y+c*z)^2/(a+b+c) := by
  field_simp
  ring

/-- Two mixed-path outcomes, summed without filtering the final field. -/
theorem crossed (f t : ℝ) :
    (1-f*Real.cos t)/2 - (1-f)/2 = f*Real.sin (t/2)^2 := by
  rw [show Real.cos t = 1 - 2 * Real.sin (t/2)^2 by
    rw [← Real.cos_two_mul_eq_one_sub, show 2*(t/2) = t by ring]]
  ring

assert_no_sorry conserved
assert_no_sorry coercive
assert_no_sorry two_readings
assert_no_sorry work
assert_no_sorry triple
assert_no_sorry crossed

end OPH.ReciprocalSeam.PairWeight
