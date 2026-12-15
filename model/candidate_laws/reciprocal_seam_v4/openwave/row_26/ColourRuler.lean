import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Arithmetic of the three-outcome comparison and the centre/edge variation.
The exchange channel and the port second moment are separate finite calculations. -/

namespace ReciprocalSeam.ColourRuler
open Real

/-- Mean over the positive port and the real third ray, using only the original
positive launches. a,b are the frequencies of the first two terminal outcomes. -/
theorem reuse (a b zero : ℝ) (h : zero = 2*(a+b)-1) :
    (3*((a+zero)/2)-1)/2 = (9*a+6*b-5)/4 := by
  rw [h]
  ring

/-- The two paths and both calibration paths have unknown, factored contrasts. -/
theorem recover (s d g h i a b : ℝ) (nz : d*g*h*i ≠ 0)
    (ha : a = (d*h*(3*s/4)) * (g*i*(1/8)))
    (hb : b = (d*i*((2-3*s)/8)) * (g*h*(1/4))) :
    2*a / (3*(a+b)) = s := by
  have sum : a+b = d*g*h*i/16 := by rw [ha,hb]; ring
  rw [sum, div_eq_iff (mul_ne_zero (by norm_num) (div_ne_zero nz (by norm_num))), ha]
  ring

/-- The same gain divides out of both means. -/
theorem fixed_length (g x y : ℝ) (nz : g ≠ 0)
    (response : y = g*((9-4*x)/15)) : (9-15*y/g)/4 = x := by
  rw [response]
  field_simp
  ring

noncomputable def bulk (s : ℝ) : ℝ := -(s*log s + (1-s)*log (1-s))
noncomputable def edge (s : ℝ) : ℝ := (1-s)*log 6 + s*log 3

/-- With s the measured odd fraction at the active contact, the blank is s=1/3. -/
theorem bulk_slope : HasDerivAt bulk (log 2) (1/3 : ℝ) := by
  have idd : HasDerivAt (fun t : ℝ => t) 1 (1/3 : ℝ) := hasDerivAt_id' _
  have other := idd.const_sub 1
  have H := ((idd.mul (idd.log (by norm_num))).add
    (other.mul (other.log (by norm_num)))).neg
  have q : 1 - (1:ℝ)/3 = 2*(1/3) := by norm_num
  convert H using 1
  dsimp
  rw [q, log_mul (by norm_num : (2:ℝ) ≠ 0) (by norm_num : (1:ℝ)/3 ≠ 0)]
  ring

theorem edge_slope : HasDerivAt edge (-(log 2)) (1/3 : ℝ) := by
  have idd : HasDerivAt (fun t : ℝ => t) 1 (1/3 : ℝ) := hasDerivAt_id' _
  convert (((idd.const_sub 1).mul_const (log 6)).add (idd.mul_const (log 3))) using 1
  rw [show (6:ℝ) = 2 * 3 by norm_num, log_mul (by norm_num) (by norm_num)]
  ring

theorem stationary :
    HasDerivAt (fun s => bulk s + edge s) 0 (1/3 : ℝ) := by
  simpa only [add_neg_cancel] using bulk_slope.add edge_slope

/-- An invariant area cannot carry this particular measured bulk derivative. -/
theorem required_area (η da : ℝ) (h : log 2 + η*da = 0) : da ≠ 0 := by
  intro zero
  rw [zero, mul_zero, add_zero] at h
  exact (log_pos (by norm_num : 1 < (2:ℝ))).ne' h

/-- Two independent half-exchanges relay a fraction 1/4. Only at
d=3 is the resulting pure-input fidelity exactly the one-copy bound. -/
theorem three (d : ℝ) (large : 1 < d)
    (hit : 1/4 + (3/4)/d = 2/(d+1)) : d = 3 := by
  have dn : d ≠ 0 := by linarith
  have more : d+1 ≠ 0 := by linarith
  field_simp at hit
  have q : (d-1)*(d-3) = 0 := by nlinarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp q).resolve_left (sub_ne_zero.mpr large.ne'))

/-- On the two-contact transmission the relay test fixes the entropy reference. -/
theorem relay_blank (s f : ℝ) (signal : f = 1/3 + s/2) :
    f = 1/2 ↔ s = 1/3 := by constructor <;> intro h <;> linarith

/-- Change of the conditional entropy for the three transmitted names
with equal probabilities for the two mistakes. -/
noncomputable def uncertainty (f : ℝ) : ℝ := bulk f + (1-f)*log 2

theorem uncertainty_slope :
    HasDerivAt uncertainty (-log 2) (1/2 : ℝ) := by
  have idd : HasDerivAt (fun t : ℝ => t) 1 (1/2 : ℝ) := hasDerivAt_id' _
  have other := idd.const_sub 1
  have H := ((idd.mul (idd.log (by norm_num))).add
    (other.mul (other.log (by norm_num)))).neg
  convert (H.add (other.mul_const (log 2))) using 1
  dsimp
  rw [show 1 - (1:ℝ)/2 = 1/2 by norm_num]
  ring

theorem two_uses :
    HasDerivAt (fun s => bulk s + 2*uncertainty (1/3+s/2)) 0 (1/3 : ℝ) := by
  have idd : HasDerivAt (fun t : ℝ => t) 1 (1/3 : ℝ) := hasDerivAt_id' _
  have h : HasDerivAt uncertainty (-log 2) (1/3+(1/3 : ℝ)/2) := by
    rw [show 1/3+(1/3 : ℝ)/2 = 1/2 by norm_num]
    exact uncertainty_slope
  have f := h.comp (1/3 : ℝ) ((idd.div_const 2).const_add (1/3))
  convert (bulk_slope.add (f.const_mul 2)) using 1
  ring

assert_no_sorry three
assert_no_sorry relay_blank
assert_no_sorry uncertainty_slope
assert_no_sorry two_uses

assert_no_sorry reuse
assert_no_sorry recover
assert_no_sorry fixed_length
assert_no_sorry bulk_slope
assert_no_sorry edge_slope
assert_no_sorry stationary
assert_no_sorry required_area

end ReciprocalSeam.ColourRuler
