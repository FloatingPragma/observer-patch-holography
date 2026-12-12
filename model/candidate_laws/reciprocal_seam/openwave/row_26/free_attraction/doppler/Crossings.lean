import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! A moving interference maximum on a fixed transverse winding and
    the signed area product measured with three separate phase clocks. -/

namespace OPH.ReciprocalSeam.Doppler

/-- The moving clock and the rest clock share their transverse winding q.
    v is the slope of the envelope, l the measured moving phase per rest
    phase. No lapse enters the three premises. -/
theorem fixed_transverse {p q ω v l : ℝ} (qpos : 0 < q) (wpos : 0 < ω)
    (null : ω^2 = p^2+q^2) (group : ω*v = p)
    (clock : q*l = ω-p*v) :
    ω*l = q ∧ l^2+v^2 = 1 := by
  have one : ω*l = q := by
    apply mul_left_cancel₀ qpos.ne'
    calc
      q*(ω*l) = ω*(q*l) := by ring
      _ = ω^2 - p*(ω*v) := by rw [clock]; ring
      _ = q*q := by rw [group, null]; ring
  refine ⟨one, ?_⟩
  apply mul_left_cancel₀ (pow_ne_zero 2 wpos.ne')
  calc
    ω^2 * (l^2+v^2) = (ω*l)^2 + (ω*v)^2 := by ring
    _ = ω^2 * 1 := by rw [one, group, null]; ring

/-- A finite beat secant has a quadratic residual with a null dispersion
    relation. A negative residual detects other error, such as dispersion
    on the discrete lattice. -/
theorem secant {p q ω v l : ℝ} (null : ω^2 = p^2+q^2)
    (clock : q*l = ω-p*v) :
    q^2*(l^2+v^2-1) = (p-ω*v)^2 := by
  calc
    q^2*(l^2+v^2-1) = (q*l)^2+q^2*(v^2-1) := by ring
    _ = (p-ω*v)^2+(1-v^2)*(ω^2-(p^2+q^2)) := by rw [clock]; ring
    _ = (p-ω*v)^2 := by rw [null]; ring

/-- Linear response in one receiving row. -/
theorem rate_minor (a b c d x y : ℝ) :
    (a*x)*(d*y)-(b*y)*(c*x) = (a*d-b*c)*(x*y) := by ring

/-- A neutral electric triple determines all three minors from any one
    pair. This uses the actual local Gauss constraint. -/
theorem equal_minors {a b c x y z : ℝ} (first : a+b+c=0) (second : x+y+z=0) :
    a*y-b*x = b*z-c*y ∧ a*y-b*x = c*x-a*z := by
  have hc : c = -a-b := by linarith
  have hz : z = -x-y := by linarith
  rw [hc, hz]
  constructor <;> ring

/-- The first column (0,-x,x) carries no radial electric reading. The
    second has signed radial entry z. Even the overlapping waveform
    determines the product if its two polarizations are distinguished. -/
theorem overlap (x z : ℝ) :
    0*(-z)-(-x)*z = x*z ∧ 0*0-(-x)*z = x*z := by
  constructor <;> ring

/-- A receiver dividing each signed passage rate by a co-travelling pilot
    recovers the original two-column reading. -/
theorem co_moving (a b c d x y : ℝ) (hx : x ≠ 0) (hy : y ≠ 0) :
    (a*x/x)*(d*y/y) - (b*y/y)*(c*x/x) = a*d-b*c := by
  field_simp

/-- The three directions have zero vector sum. Their velocity projections
    are a,b,c. Compare both drift senses, with either partner of a. -/
theorem reciprocal (a b c g : ℝ) (closed : a+b+c = 0) :
    ((g*(1-a))*(g*(1-b)) + (g*(1-a))*(g*(1-c)) +
     (g*(1+a))*(g*(1+b)) + (g*(1+a))*(g*(1+c)))/4 =
    g^2*(1-a^2/2) := by
  have hc : c = -a-b := by linarith
  rw [hc]
  ring

/-- Reversing just the second column's direction flips the quadratic
    contribution. Both columns still carry unchanged launch reports. -/
theorem reverse_second (a b c g : ℝ) (closed : a+b+c=0) :
    ((g*(1-a))*(g*(1+b)) + (g*(1-a))*(g*(1+c)) +
     (g*(1+a))*(g*(1-b)) + (g*(1+a))*(g*(1-c)))/4 =
    g^2*(1+a^2/2) := by
  have hc : c = -a-b := by linarith
  rw [hc]
  ring

/-- Deviations in the measured gain and in the independent clock are
    propagated separately into the stress comparison. -/
theorem residual (gain l r v : ℝ) :
    l^2*((1-v^2)*gain-1+r^2/2) =
      (1-v^2)*(l^2*gain-(1-r^2/2)) -
      (l^2+v^2-1)*(1-r^2/2) := by ring

theorem pressure {gain l r v : ℝ} (hv : v ≠ 0)
    (clock : l^2+v^2 = 1) (reading : l^2*gain = 1-r^2/2) :
    ((1-v^2)*gain-1)/v^2 = -(r/v)^2/2 := by
  have hx : 1-v^2 = l^2 := by linarith
  rw [hx, reading]
  field_simp
  ring

/-- Zero electric response parallel to the owner edge. Equal phases on
    both adjacent faces mean equal readings for every free step. -/
theorem parallel {z : ℂ} (a b : ℂ) (equal : a = b) :
    z*a-z*b=0 := by rw [equal, sub_self]

assert_no_sorry fixed_transverse
assert_no_sorry secant
assert_no_sorry rate_minor
assert_no_sorry equal_minors
assert_no_sorry overlap
assert_no_sorry co_moving
assert_no_sorry reciprocal
assert_no_sorry reverse_second
assert_no_sorry residual
assert_no_sorry pressure
assert_no_sorry parallel

end OPH.ReciprocalSeam.Doppler
