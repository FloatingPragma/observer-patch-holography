import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite comparisons of scalar gains and narrow beams. The optical
equation and the source of the second differences are explicit premises. -/
namespace ReciprocalSeamV4.CrossedBeams

def move (r b x : ℝ) := r*(x+b)-b

/-- Two orders of the same two modular moves have identical scale.
Compare them after a common preliminary dilation of factor s. -/
theorem translation (r q s b c x z : ℝ)
    (step : r*q*s*z = (r-1)*(q-1)*(b-c)) :
    move r b (move q c (move s b (x+z))) = move q c (move r b (move s b x)) := by
  unfold move
  linarith

theorem sameGain (gain : ℝ → ℝ → ℝ) (r q s b c t x z : ℝ)
    (step : r*q*s*z = (r-1)*(q-1)*(b-c)) (nz : r*q*s ≠ 0)
    (first : gain (r*q*s*t) (move r b (move q c (move s b (x+z)))) =
      r*q*s*gain t (x+z))
    (second : gain (r*q*s*t) (move q c (move r b (move s b x))) =
      r*q*s*gain t x) : gain t (x+z) = gain t x := by
  rw [translation r q s b c x z step, second] at first
  exact mul_left_cancel₀ nz first.symm

def diff (a b c : ℝ) := a-2*b+c

theorem common_scale (t h x y a b c : ℝ) :
    diff ((t-h)*x+y+a) (t*x+y+b) ((t+h)*x+y+c) = diff a b c := by
  unfold diff
  ring

/-- Each direction can have a different launch calibration. Once the
affine terms drop out, a scalar area change is common to both. -/
theorem cancellation (a b c d e f g h i : ℝ) :
    diff (diff a b c) (diff d e f) (diff g h i) -
    diff (diff a d g) (diff b e h) (diff c f i) = 0 := by
  unfold diff
  ring

/-- Reparameterize the determinant equation using the delay t.
Here d and e are the first and second delay derivatives of log area. -/
theorem affine (t d e source : ℝ) (pos : t ≠ 0)
    (optics : t^4*e+2*t^3*d = -(t^4*source)) :
    t*e+2*d = -t*source := by
  apply mul_left_cancel₀ (pow_ne_zero 3 pos)
  linarith

noncomputable def opposite (t h j : ℝ) := -4*j*(h^2*t^3+h^4*t/2)

theorem integrated (t h j a b : ℝ) :
    let f := fun x : ℝ => a+b*x-j*x^5/5
    diff (f (t-h)) (f t) (f (t+h)) = opposite t h j := by
  dsimp [diff, opposite]
  ring

theorem response (t h j : ℝ) :
    diff 0 0 0 - diff (opposite (t-h) h j) (opposite t h j)
        (opposite (t+h) h j) = 24*j*t*h^4 := by
  unfold diff opposite
  ring

theorem volume (t j B C : ℝ) (nz : t ≠ 0)
    (light : t*B=24*j*t*(t/8)^4) (volume : C=j*t^4/8) :
    B=3/64*C := by
  apply mul_left_cancel₀ nz
  rw [light,volume]
  ring

/-- Two independent offsets per ray force the three weights up to scale. -/
theorem line (u v w a b c : ℝ) (nz : c-b ≠ 0)
    (offset : u+v+w=0) (slope : a*u+b*v+c*w=0) (miss : u=0) :
    v=0 ∧ w=0 := by
  have hw : (c-b)*w=0 := by
    rw [miss] at offset slope
    have hv : v = -w := by linarith
    rw [hv] at slope
    linarith
  have z := (mul_eq_zero.mp hw).resolve_left nz
  exact ⟨by linarith,z⟩

assert_no_sorry translation
assert_no_sorry sameGain
assert_no_sorry common_scale
assert_no_sorry cancellation
assert_no_sorry affine
assert_no_sorry integrated
assert_no_sorry response
assert_no_sorry volume
assert_no_sorry line
end ReciprocalSeamV4.CrossedBeams
