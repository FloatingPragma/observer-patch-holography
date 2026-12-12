import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! First-mark tests after the transfer and timing hypotheses are supplied. -/
namespace OPH.ReciprocalSeam.FirstMarks
noncomputable section

def cycle (a b c d e : ℝ) :=
  (b-a)^2 + (c-b)^2 + (d-c)^2 + (e-d)^2 + (a-e)^2

/-- Sum over Cartesian coordinates to bound squared diagonal lengths
by squared sides in every Euclidean dimension. -/
theorem five (a b c d e : ℝ) :
    8 * cycle a c e b d ≤ 21 * cycle a b c d e := by
  have h : 21*cycle a b c d e - 8*cycle a c e b d =
      (2*((a-e)+(c-b))-(b-a))^2 + (2*((b-a)+(d-c))-(c-b))^2 +
      (2*((c-b)+(e-d))-(d-c))^2 + (2*((d-c)+(a-e))-(e-d))^2 +
      (2*((e-d)+(b-a))-(a-e))^2 := by
    unfold cycle
    ring
  linarith only [h, sq_nonneg (2*((a-e)+(c-b))-(b-a)),
    sq_nonneg (2*((b-a)+(d-c))-(c-b)), sq_nonneg (2*((c-b)+(e-d))-(d-c)),
    sq_nonneg (2*((d-c)+(a-e))-(e-d)), sq_nonneg (2*((e-d)+(b-a))-(a-e))]

/-- Raw two- and four-comparison first marks, even allowing ten percent. -/
theorem ten_percent (sides diagonals : ℝ)
    (flat : 8*diagonals ≤ 21*sides)
    (near : sides ≤ 5*(2*11/10)^2) (far : 5*(4*9/10)^2 ≤ diagonals) : False := by
  linarith

/-- A weaker argument uses just one exit and a bound on the opposite one.
Both durations at most M suffice when the chord is at most a diameter. -/
theorem weight_bound (p m r M : ℝ)
    (hp : 0 ≤ p) (hm : 0 ≤ m) (hr : 0 < r)
    (pc : p ≤ M) (mc : m ≤ M) (diameter : p+m ≤ 2*r) :
    p*m/r ≤ M := by
  rw [div_le_iff₀ hr]
  have hM := hp.trans pc
  linarith only [mul_le_mul_of_nonneg_left diameter hM,
    mul_le_mul_of_nonneg_left pc hm, mul_le_mul_of_nonneg_left mc hp]

/-- The two contrasts registered as clock signals on the isolated
exchange cannot fit these parked parity changes at either first mark. -/
theorem parity_change (p : ℝ)
    (lo : 76219/6940885 ≤ p) : (1/100 : ℝ) < p := by linarith

assert_no_sorry five
assert_no_sorry ten_percent
assert_no_sorry weight_bound
assert_no_sorry parity_change
#print axioms five
end
end OPH.ReciprocalSeam.FirstMarks
