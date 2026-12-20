import Mathlib.Data.Real.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
The two orthogonal remote branches make the first traveller an
equal mixture of T and D. In either branch a fixed joint observable
reduces on the other traveller to a two by two Hermitian form.
These lemmas take that decomposition as a hypothesis. The calibration
of the impulse and the path checks belong to the accompanying reader.
-/
namespace UnisonKnot.Payment

/-- a,d are diagonal entries and b+i c the upper off-diagonal.
The measured vector is (1, x+i y)/sqrt 2. -/
noncomputable def reading (a b c d x y : ℝ) : ℝ :=
  (a + d * (x^2 + y^2))/2 + b*x - c*y

theorem phase_average (a b c d x y : ℝ) (unit : x^2+y^2 = 1) :
    (reading a b c d x y + reading a b c d (-x) (-y))/2 = (a+d)/2 := by
  unfold reading
  rw [neg_sq, neg_sq, unit]
  ring

/-- Two branches with different diagonal entries and unrestricted
off-diagonal elements. No product assumption on the observable. -/
noncomputable def pair (a b c d e f g h x y : ℝ) : ℝ :=
  (reading a b c d x y + reading e f g h x y)/2

theorem joint_mean (a b c d e f g h x y : ℝ) (unit : x^2+y^2 = 1) :
    (pair a b c d e f g h x y + pair a b c d e f g h (-x) (-y))/2 =
      (a+d+e+h)/4 := by
  unfold pair
  linarith [phase_average a b c d x y unit, phase_average e f g h x y unit]

/-- A fixed output measurement A compressed to the occupied four modes.
V is the adjoint of U for a unitary gate. The trace identity only needs
a right inverse. Divide by four for the uniform input mixture. -/
theorem same_span {R : Type} [CommRing R] (A U V : Matrix (Fin 4) (Fin 4) R)
    (undo : U * V = 1) :
    Matrix.trace (V * (A * U)) = Matrix.trace A := by
  rw [Matrix.trace_mul_comm, Matrix.mul_assoc, undo, Matrix.mul_one]

/-- Source-first kinetic work for a unit impulse, with a common
background offset m and initial gains of opposite signs. -/
noncomputable def work (m : ℝ) : ℝ := ((m+1)^2 - m^2)/12

theorem odd_work (m : ℝ) : (work (m+1) - work (m-1))/2 = 1/6 := by
  unfold work
  ring

/-- Any proposed before/after price with equal phase averages on
the two sources leaves at least the half gap on some branch. -/
theorem unpaid (before after : Bool → Bool → ℝ) (low high gap : ℝ)
    (sameIn : before true true + before true false =
        before false true + before false false)
    (sameOut : after true true + after true false =
        after false true + after false false)
    (contrast : 2*gap ≤ high-low) :
    ∃ q s : Bool, gap ≤ |(if q then high else low) - (before q s - after q s)| := by
  by_contra! h
  have a := (abs_lt.mp (h true true)).2
  have b := (abs_lt.mp (h true false)).2
  have c := (abs_lt.mp (h false true)).1
  have d := (abs_lt.mp (h false false)).1
  simp only [if_true, Bool.false_eq_true, if_false] at a b c d
  linarith

assert_no_sorry phase_average
assert_no_sorry joint_mean
assert_no_sorry same_span
assert_no_sorry odd_work
assert_no_sorry unpaid

end UnisonKnot.Payment
