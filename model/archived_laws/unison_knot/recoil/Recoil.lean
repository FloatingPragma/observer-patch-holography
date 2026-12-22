import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
Conditional implications for the Knot second write. The transfer
words, detector calibration, reciprocal rotations and phase response
are separate hypotheses, tested on the delivered records.
-/

namespace UnisonKnot.Recoil

/-- Real and imaginary components of the two returned amplitudes
in the original two columns. x = cos β and y = sin β. -/
theorem joint_response (u v x y : ℝ) :
    u*y*(1-v+v*x)+(1-u+u*x)*v*y =
      (u+v-2*u*v)*y+u*v*(2*x*y) := by
  ring

/-- Balanced triplet and doublet weights with axial probability a.
The common energy zero drops out of differences. -/
noncomputable def energy (scale ratio a : ℝ) : ℝ :=
  scale * (1/2-a+ratio/2)

/-- The two outputs interchange axial probabilities on drive reversal. -/
theorem reversal (scale ratio x a b : ℝ) :
    2*energy scale ratio x - (energy scale ratio a + energy scale ratio b) =
    2*energy scale ratio x - (energy scale ratio b + energy scale ratio a) := by
  rw [add_comm (energy scale ratio a)]

/-- A change of the hand accounts at reset is the opposite of
their previous loss when reset restores their initial mean. -/
theorem reset (scale ratio x a : ℝ) :
    energy scale ratio x - energy scale ratio a = scale*(a-x) ∧
    energy scale ratio a - energy scale ratio x = -scale*(a-x) := by
  unfold energy
  constructor <;> ring

noncomputable def work (f m : ℝ) := (2*m*f+f^2)/12

/-- Only three second-write transfers see a change of incident level.
In order their gains are −1, −1, +1. All unchanged contributions cancel. -/
theorem signed_work (x y z : ℝ) :
    work 1 (z+1/5) - work 1 (z-1/5) = 1/15 ∧
    (work (-1) (x+1/5) + work (-1) (y+1/5) + work 1 (z+1/5)) -
    (work (-1) (x-1/5) + work (-1) (y-1/5) + work 1 (z-1/5)) = -1/15 := by
  unfold work
  constructor <;> ring

/-- Even a nonlinear price of a full discrete history has to agree
on identical inputs. Works are in the same units on both arms. -/
theorem same_record {Record : Type} (price : Record → ℝ)
    (a b : Record) (same : a = b) (x y gap : ℝ) (diff : 2*gap ≤ y-x) :
    gap ≤ |price a - x| ∨ gap ≤ |price b - y| := by
  subst b
  by_contra! h
  linarith [(abs_lt.mp h.1).2,(abs_lt.mp h.2).1]

assert_no_sorry joint_response
assert_no_sorry reversal
assert_no_sorry reset
assert_no_sorry signed_work
assert_no_sorry same_record
end UnisonKnot.Recoil
