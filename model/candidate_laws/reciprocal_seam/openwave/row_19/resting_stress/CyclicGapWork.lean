import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.CyclicGapWork

inductive Load | vacant | single | double

def units : Load → ℝ
  | .vacant => 0 | .single => 1 | .double => 2

def doubles : Load → ℝ
  | .vacant => 0 | .single => 0 | .double => 1

noncomputable def site : Load → ℝ := fun q => (units q - 1)^2 / 2

def tally (f : Load → ℝ) : List Load → ℝ
  | [] => 0
  | q :: qs => f q + tally f qs

/-- Exact site energy in gaps for any number of stored load readings. -/
theorem site_decomposition (qs : List Load) :
    tally site qs = (qs.length - tally units qs)/2 + tally doubles qs := by
  induction qs with
  | nil => simp [tally]
  | cons q qs ih =>
    cases q <;> simp [site, units, doubles, tally, ih] <;> ring

theorem doubles_nonneg (qs : List Load) : 0 ≤ tally doubles qs := by
  induction qs with
  | nil => simp [tally]
  | cons q qs ih =>
    cases q <;> simp [tally, doubles] <;> linarith

/-- For any finite preparation with no doubles and zero initial bond cost,
retaining the number of sites and total sharp load bounds the work a cyclic
weight can gain. Both coefficients belong to the same frozen energy model. -/
theorem work_nonpositive (before after : List Load) (a b finalBond : ℝ)
    (hsites : after.length = before.length)
    (hload : tally units after = tally units before)
    (hstart : tally doubles before = 0)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hB : 0 ≤ finalBond) :
    a * tally site before - (a * tally site after + b * finalBond) ≤ 0 := by
  have h : tally site after - tally site before = tally doubles after := by
    rw [site_decomposition after, site_decomposition before, hsites, hload, hstart]
    ring
  have hn : 0 ≤ tally site after - tally site before := h ▸ doubles_nonneg after
  linarith only [mul_nonneg ha hn, mul_nonneg hb hB]

/-- If an excited weight can discharge and a grounded weight never charges,
the only stationary excited fraction is zero. -/
theorem empty_stationary (excited down : ℝ) (coupled : 0 < down)
    (stationary : excited = (1-down)*excited) : excited = 0 := by
  have zero : down * excited = 0 := by linarith
  exact (mul_eq_zero.mp zero).resolve_left (ne_of_gt coupled)

end ReciprocalSeam.CyclicGapWork
