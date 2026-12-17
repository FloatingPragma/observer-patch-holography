import Mathlib.Data.Real.Basic
import Mathlib.Logic.Function.Iterate
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Consequences of a signed, calibrated, delayed field comparison. -/
namespace ReciprocalSeamV4.WaveMotion

/-- The same blank may be removed at either age. -/
theorem removeBlank (launch terminal booked start ref₁ ref₂ : ℝ) :
    (terminal-ref₁)-(launch-ref₁)+((booked-ref₂)-(start-ref₂)) =
    (terminal-launch)+(booked-start) := by ring

/-- If a previous pair and the delayed booking are separately
translated through a linear face step, the two responses superpose.
The second source is inserted after the first field step. -/
theorem delayed {V : Type*} [AddCommMonoid V] (step : V → V)
    (sum : ∀ a b, step (a+b)=step a+step b) (x y : V) (n : ℕ) :
    step^[n] (step x + y) = step^[n+1] x + step^[n] y := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih, sum]
    simp only [Function.iterate_succ_apply']

/-- Excludes even an alternative with the most adverse allowed bin errors. -/
theorem separated {I : Type*} (level : I → ℝ) (r y : ℝ)
    (sep : ∀ i j, i ≠ j → 2*r < |level i - level j|) (a b : I)
    (ha : |level a-y| ≤ r) (hb : |level b-y| ≤ r) : a=b := by
  by_contra h
  have u := sep a b h
  rcases lt_abs.mp u with u | u <;>
    linarith [(abs_le.mp ha).1, (abs_le.mp ha).2, (abs_le.mp hb).1, (abs_le.mp hb).2]

/-- A fixed terminal never reports the age of its own stay. -/
theorem silent {I : Type*} (p : I → I) (a : I) (h : p a=a) (f g : I → ℝ) :
    f a - f a + (g (p a)-g a)=0 := by rw [h]; ring

/-- If two forward pulse responses cancel, their opposite senses
cannot tell the two corresponding stays apart. -/
theorem opposing (w y x t : ℝ) (cancel : (y-w)+(t-x)=0) :
    y-w=x-t ∧ w-y=t-x := by constructor <;> linarith

/-- The unresolved colour contributes only its real mean rotation.
Here s is the real cross term in the two-path probability. -/
theorem fringe (x s f y p : ℝ)
    (pilot : y=x*((1-x)+(1-x)+2*s))
    (trial : p=x*((1-x)+(1-x)+2*s*f))
    (gain : y-2*x*(1-x) ≠ 0) :
    (p-2*x*(1-x))/(y-2*x*(1-x))=f := by
  apply (div_eq_iff gain).2
  rw [pilot,trial]
  ring

/-- A mean can lose all the information distinguishing a central
launch from an equiprobable lottery on its three neighbours. -/
theorem mean (x a b c : ℝ) (h : 3*x=a+b+c) :
    (a^2+b^2+c^2)/3 - x^2 = ((a-x)^2+(b-x)^2+(c-x)^2)/3 := by
  have := congrArg (fun y : ℝ => x*y) h
  dsimp at this
  linarith

assert_no_sorry removeBlank
assert_no_sorry delayed
assert_no_sorry separated
assert_no_sorry silent
assert_no_sorry opposing
assert_no_sorry fringe
assert_no_sorry mean
end ReciprocalSeamV4.WaveMotion
