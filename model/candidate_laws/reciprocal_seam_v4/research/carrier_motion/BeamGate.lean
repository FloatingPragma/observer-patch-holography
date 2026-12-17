import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.BeamGate

/-- The corrected electric sample on the second and third writes.
    The P readout is distinct from the moving port. -/
theorem orthogonal (coupling square endpoint integrated : ℝ) (h : coupling = 0) :
    -coupling * integrated = 0 ∧
    -coupling * endpoint - (2*coupling-square)*integrated = square*integrated := by
  rw [h]
  constructor <;> ring

/-- An answer via IK has no first step. Its second step uses the
    independently registered face pair 1 minus 6 and the PW difference. -/
theorem second (a : ℝ) :
    a*72*(2*0-((-1)-(-7/8))/9)=a := by ring

/-- Use one home clock for the trip and the two received marks. -/
theorem affine (u scale origin phase : ℝ) (h : scale ≠ 0) :
    ((origin+scale*u)-origin)/(2*((phase+scale*2)-(phase+scale)))=u/2 := by
  have a : origin+scale*u-origin=scale*u := by ring
  have b : phase+scale*2-(phase+scale)=scale := by ring
  rw [a, b]
  field_simp

/-- A longer first wait gives the same ratio as an extra flight step.
    A separate intermediate mark distinguishes the two. -/
theorem drift (s : ℝ) (h : s ≠ 0) :
    (2*s+s)/(2*s)=(s+s+s)/(2*s) ∧ 2*s≠s := by
  constructor
  · ring
  · intro eq
    apply h
    linarith

/-- With a distinct aperture or feed delay, equal endpoints alone
    cannot disaggregate the observed total. -/
theorem ambiguity (x y delta : ℝ) : x+y=(x+delta)+(y-delta) := by ring

/-- The sum of the probes' failure bounds suffices without independence. -/
theorem errors (a b c d e : ℝ)
    (ha : a ≤ 953/1000000) (hb : b ≤ 4/10^13) (hc : c ≤ 2/10^31)
    (hd : d ≤ 142/10^7) (he : e ≤ 4/10^8) :
    99903/100000 < 1-(a+b+c+d+e) := by linarith

assert_no_sorry orthogonal
assert_no_sorry second
assert_no_sorry affine
assert_no_sorry drift
assert_no_sorry ambiguity
assert_no_sorry errors

end ReciprocalSeamV4.BeamGate
