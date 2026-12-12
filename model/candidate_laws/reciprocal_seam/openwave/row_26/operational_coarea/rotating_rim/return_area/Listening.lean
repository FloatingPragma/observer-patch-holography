import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Condition on both X and Y hearing the signed loop pilot on an accepted trial.
The inputs are the four surviving masks and their weights. Whether this pilot
selects exactly these masks is an experimental premise. No time, physical
volume or gravitational interpretation is assigned to the records here.
-/

namespace ReciprocalSeam.ReturnArea.Listening
noncomputable section
set_option autoImplicit false

/-- q is refusal probability and r is the vacancy probability at B.
The readings are ordered as all open, B missing, C missing, Y missing. -/
def weighted (q r a b c y : ℝ) :=
  (1-q)^3*a + q*(1-q)^2*b + q*(1-q)^2*c + r*q*(1-q)^2*y

def mean (q r a b c y : ℝ) := weighted q r a b c y / weighted q r 1 1 1 1
def p (q r : ℝ) := r*q/(1+q+r*q)
def baseline (q a b c : ℝ) := ((1-q)*a+q*(b+c))/(1+q)

theorem mass (q r : ℝ) :
    weighted q r 1 1 1 1 = (1-q)^2*(1+q+r*q) := by
  unfold weighted
  ring

/-- A finite conditional expression for any fixed mask readings. -/
theorem mixture (q r a b c y : ℝ) (hq : 0 ≤ q) (hu : q < 1) (hr : 0 ≤ r) :
    mean q r a b c y = baseline q a b c + p q r*(y-baseline q a b c) := by
  have h : 0 < 1-q := by linarith
  have d : 0 < 1+q := by linarith
  have e : 0 < 1+q+r*q := by linarith [mul_nonneg hr hq]
  unfold mean baseline p
  rw [mass]
  unfold weighted
  field_simp
  ring

def work (q r : ℝ) := mean q r (27/16) (27/16) (27/16) 17
def count (q r : ℝ) := mean q r 0 1 1 1

theorem readings (q r : ℝ) (hq : 0 ≤ q) (hu : q < 1) (hr : 0 ≤ r) :
    mean q r 0 0 0 1 = p q r ∧
    work q r = 27/16 + (245/16)*p q r ∧
    count q r = 2*q/(1+q) + p q r*((1-q)/(1+q)) := by
  have d : 0 < 1+q := by linarith
  unfold work count
  rw [mixture _ _ _ _ _ _ hq hu hr, mixture _ _ _ _ _ _ hq hu hr,
      mixture _ _ _ _ _ _ hq hu hr]
  unfold baseline
  refine ⟨?_, ?_, ?_⟩
  · simp
  · field_simp
    ring
  · field_simp
    ring

/-- Only the spare vacancy rate changes. The observer keeps the same pilot,
refusal rate and conditional readings on each surviving mask. -/
theorem contrast (q r s : ℝ) (hq : 0 ≤ q) (hu : q < 1) (hr : 0 ≤ r) (hs : 0 ≤ s) :
    245*(1+q)*(count q r - count q s) = 16*(1-q)*(work q r - work q s) := by
  have d : 0 < 1+q := by linarith
  obtain ⟨_, wr, kr⟩ := readings q r hq hu hr
  obtain ⟨_, ws, ks⟩ := readings q s hq hu hs
  rw [wr, ws, kr, ks]
  field_simp
  ring

theorem native (r s : ℝ) (hr : 0 ≤ r) (hs : 0 ≤ s) :
    let q : ℝ := 31/256
    count q r - count q s = (225/287)*(p q r - p q s) ∧
    work q r - work q s = (245/16)*(p q r - p q s) := by
  intro q
  have hq : 0 ≤ q := by unfold q; norm_num
  have hu : q < 1 := by unfold q; norm_num
  obtain ⟨_, wr, kr⟩ := readings q r hq hu hr
  obtain ⟨_, ws, ks⟩ := readings q s hq hu hs
  rw [wr, ws, kr, ks]
  unfold q
  constructor <;> ring

assert_no_sorry mass
assert_no_sorry mixture
assert_no_sorry readings
assert_no_sorry contrast
assert_no_sorry native
end
end ReciprocalSeam.ReturnArea.Listening
