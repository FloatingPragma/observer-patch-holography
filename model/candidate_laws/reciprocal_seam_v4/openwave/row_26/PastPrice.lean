import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Past adjacent odd rates for the centre at 290. Reflect site j to 5-j
and edge e to 4-e for 481. The arguments of p are edge (left site), age.
Age zero is the target stop, *before* its indicated visit. The inputs are
the waiting end rule, the forward transfer of q minus the active price
across an inactive link, and preservation of active prices. No stationarity
or inverse operations. Check from the research repository's Lean directory
with lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/PastPrice.lean -/

namespace ReciprocalSeam.PastPrice

abbrev Rates := ℕ → ℕ → ℝ

def scoreA (p : Rates) : ℝ :=
  p 2 0 - p 0 0 + p 1 2 + 2 * p 0 2

def scoreB (p : Rates) : ℝ :=
  p 1 1 - p 3 1 + p 2 1 - p 4 1 + p 3 3 + 2 * p 4 3

def bendA (p : Rates) : ℝ :=
  -p 0 0 + p 1 2 + 2 * p 0 2 - p 1 0

def bendB (p : Rates) : ℝ :=
  -p 3 1 + p 2 1 - p 4 1 + p 3 3 + 2 * p 4 3 - p 2 0

/-- Follow the quantity leaving the left waiting end through A then B. -/
theorem pastA {p q : Rates}
    (wall : q 0 2 = 2 * p 0 2)
    (stepA : q 1 1 - p 1 2 = q 0 2)
    (stepB : q 2 0 - p 2 1 = q 1 1 - p 0 1)
    (keep01 : p 0 1 = p 0 0) (keep23 : p 2 1 = p 2 0) :
    q 2 0 = scoreA p ∧ q 2 0 - p 2 1 - p 1 0 = bendA p := by
  unfold scoreA bendA
  constructor <;> linarith

/-- From the opposite waiting end through A, B, A. The score uses
only ages one and three. The bend also uses the present rate on 23. -/
theorem pastB {p q : Rates}
    (wall : q 5 3 = 2 * p 4 3)
    (firstA : q 4 2 - p 3 3 = q 5 3)
    (stepB : q 3 1 - p 2 2 = q 4 2 - p 4 2)
    (lastA : q 2 0 - p 1 1 = q 3 1 - p 3 1)
    (keep23 : p 2 2 = p 2 1) (keep45 : p 4 2 = p 4 1) :
    q 2 0 = scoreB p ∧ q 2 0 - p 1 1 - p 2 0 = bendB p := by
  unfold scoreB bendB
  constructor <;> linarith

/-- The error budget is per adjacent odd rate, after calibration.
The same budget works for the bend by cancelling one term first. -/
theorem errorA {p r : Rates} {ε : ℝ}
    (err : ∀ e k, |r e k - p e k| ≤ ε) :
    |scoreA r - scoreA p| ≤ 5 * ε ∧ |bendA r - bendA p| ≤ 5 * ε := by
  have h := abs_le.mp (err 0 0)
  have i := abs_le.mp (err 1 2)
  have j := abs_le.mp (err 0 2)
  have k := abs_le.mp (err 2 0)
  have l := abs_le.mp (err 1 0)
  unfold scoreA bendA
  constructor <;> apply abs_le.mpr <;> constructor <;> linarith

theorem errorB {p r : Rates} {ε : ℝ}
    (err : ∀ e k, |r e k - p e k| ≤ ε) :
    |scoreB r - scoreB p| ≤ 7 * ε ∧ |bendB r - bendB p| ≤ 7 * ε := by
  have h := abs_le.mp (err 3 1)
  have i := abs_le.mp (err 2 1)
  have j := abs_le.mp (err 4 1)
  have k := abs_le.mp (err 3 3)
  have l := abs_le.mp (err 4 3)
  have m := abs_le.mp (err 1 1)
  have n := abs_le.mp (err 2 0)
  unfold scoreB bendB
  constructor <;> apply abs_le.mpr <;> constructor <;> linarith

assert_no_sorry pastA
assert_no_sorry pastB
assert_no_sorry errorA
assert_no_sorry errorB

end ReciprocalSeam.PastPrice
