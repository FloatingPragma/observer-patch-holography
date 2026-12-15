import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! H records whether two names agree. The relay law and independently
calibrated positive gain are inputs. The score uses fixed blank likelihoods.
No assumption about spatial area enters this calculation.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TemporalEdge.lean -/

namespace ReciprocalSeam.TemporalEdge
open Real

noncomputable def repeatRate (a s : ℝ) : ℝ := 1/3 + a*((1-s)/2-1/3)
noncomputable def surprise (m : ℝ) : ℝ := -m*log (1/3) - (1-m)*log (2/3)
noncomputable def edge (s : ℝ) : ℝ := (1-s)*log 6 + s*log 3
noncomputable def binary (s : ℝ) : ℝ := -(s*log s + (1-s)*log (1-s))

theorem recover {a s m : ℝ} (gain : 0 < a) (reading : m = repeatRate a s) :
    s = 1/3 - 2*(m-1/3)/a := by
  rw [reading, repeatRate]
  field_simp
  ring

/-- Calibrating the expected fixed-blank score gives the entire edge
contrast, for every input in the domain of the relay identity. -/
theorem transfer {a s m : ℝ} (gain : 0 < a) (reading : m = repeatRate a s) :
    (2/a)*(surprise m - surprise (1/3)) = edge s - edge (1/3) := by
  rw [reading, repeatRate]
  unfold surprise edge
  rw [show (2:ℝ)/3 = 2*(1/3) by norm_num,
    log_mul (by norm_num : (2:ℝ) ≠ 0) (by norm_num : (1:ℝ)/3 ≠ 0),
    show (6:ℝ) = 2*3 by norm_num, log_mul (by norm_num) (by norm_num)]
  field_simp
  ring

theorem native {s m : ℝ} (reading : m = repeatRate (1/8) s) :
    s = 17/3 - 16*m ∧ 16*(surprise m - surprise (1/3)) = edge s - edge (1/3) := by
  constructor
  · rw [reading, repeatRate]
    ring
  · rw [← transfer (by norm_num) reading]
    norm_num

/-- The derivative of the proposed sum, using the observed contrast. -/
theorem stationary {a : ℝ} (gain : 0 < a) :
    HasDerivAt (fun s => binary s +
      (2/a)*(surprise (repeatRate a s) - surprise (1/3))) 0 (1/3 : ℝ) := by
  have h : (fun s => binary s + (2/a)*(surprise (repeatRate a s) - surprise (1/3))) =
      (fun s => binary s + (edge s - edge (1/3))) := by
    funext s
    rw [transfer gain (rfl : repeatRate a s = repeatRate a s)]
  rw [h]
  have x := hasDerivAt_id' (1/3 : ℝ)
  have y := x.const_sub 1
  have bulk := ((x.mul (x.log (by norm_num))).add (y.mul (y.log (by norm_num)))).neg
  have gap := ((y.mul_const (log 6)).add (x.mul_const (log 3))).sub_const (edge (1/3))
  convert bulk.add gap using 1
  dsimp
  rw [show 1 - (1:ℝ)/3 = 2*(1/3) by norm_num,
    log_mul (by norm_num : (2:ℝ) ≠ 0) (by norm_num : (1:ℝ)/3 ≠ 0),
    show (6:ℝ) = 2*3 by norm_num, log_mul (by norm_num) (by norm_num)]
  ring

assert_no_sorry recover
assert_no_sorry transfer
assert_no_sorry native
assert_no_sorry stationary

end ReciprocalSeam.TemporalEdge
