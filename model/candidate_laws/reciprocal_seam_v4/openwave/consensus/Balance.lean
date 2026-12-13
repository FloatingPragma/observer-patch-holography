import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
One-direction transfer on the odd/even register. All slopes refer to the
same two-sided fixed-proper-volume family. The hypotheses include the
reference, the differential readings and the calibrations on that family.
In particular, no relation to proper area or stress follows from encoding.
-/

namespace ReciprocalSeam.Consensus

/-- Transfer mass at rate v from even to odd. The supplied Shannon
derivative reduces to the log completion ratio at the reference. -/
theorem reference_slope (odd even m v s : ℝ)
    (ho : 0 < odd) (hm : 0 < m) (href : even = m * odd)
    (hs : s = v * (Real.log even - Real.log odd)) :
    s = v * Real.log m := by
  rw [hs, href, Real.log_mul hm.ne' ho.ne', add_sub_cancel_right]

/-- gap is proper area on the even word minus that on the odd word.
The area conversion must be calibrated independently of the count. -/
theorem area_balance (m v s a η gap ec : ℝ)
    (hs : s = v * Real.log m) (ha : a = -v * gap)
    (hc : |Real.log m - η * gap| ≤ ec) :
    |s + η * a| ≤ |v| * ec := by
  rw [hs, ha, show v * Real.log m + η * (-v * gap) =
      v * (Real.log m - η * gap) by ring, abs_mul]
  exact mul_le_mul_of_nonneg_left hc (abs_nonneg v)

/-- The electric contribution ed is included once in the clock reading.
For an independently subtracted contribution apply this to d-ed with
zero remainder. The conversion k from the clock to T is an input. -/
theorem clock_bulk (m v s g d ed k C T eg eT : ℝ)
    (hC : 0 < C) (hs : s = v * Real.log m)
    (hd : d = 2*g*v + ed)
    (hg : |Real.log m - 2*Real.pi*C*k*(2*g)| ≤ eg)
    (ht : |T - k*d| ≤ eT) :
    |s - 2*Real.pi*C*T| ≤ |v| * eg + |2*Real.pi*C*k*ed| + 2*Real.pi*C*eT := by
  have hp : 0 < 2*Real.pi*C := mul_pos (mul_pos zero_lt_two Real.pi_pos) hC
  have he : s - 2*Real.pi*C*T =
      v*(Real.log m - 2*Real.pi*C*k*(2*g)) - 2*Real.pi*C*k*ed -
        2*Real.pi*C*(T - k*d) := by
    rw [hs, hd]
    ring
  rw [he]
  refine (abs_sub _ _).trans (add_le_add ((abs_sub _ _).trans (add_le_add ?_ (le_refl _))) ?_)
  · rw [abs_mul]
    exact mul_le_mul_of_nonneg_left hg (abs_nonneg _)
  · rw [abs_mul, abs_of_pos hp]
    exact mul_le_mul_of_nonneg_left ht hp.le

/-- Scalar version of QuantitativeSmallBall.residual_bound, with the
positive coefficient C supplied explicitly (4πℓ⁴/15 in that theorem).
G and T are the contractions in the same unit timelike direction. -/
theorem direction (s a G T Λ η C eb ea es : ℝ)
    (hη : 0 < η) (hC : 0 < C)
    (hb : |s - 2*Real.pi*C*T| ≤ eb)
    (ha : |a + C*(G-Λ)| ≤ ea)
    (hs : |s + η*a| ≤ es) :
    |G-Λ-(2*Real.pi/η)*T| ≤ (eb + η*ea + es)/(η*C) := by
  have hp := mul_pos hη hC
  have hid : η*C*(G-Λ-(2*Real.pi/η)*T) =
      (s-2*Real.pi*C*T) + η*(a+C*(G-Λ)) - (s+η*a) := by
    field_simp
    ring
  apply (le_div_iff₀ hp).mpr
  rw [mul_comm, ← abs_of_pos hp, ← abs_mul, hid]
  refine (abs_sub _ _).trans (add_le_add ((abs_add_le _ _).trans (add_le_add hb ?_)) hs)
  rw [abs_mul, abs_of_pos hη]
  exact mul_le_mul_of_nonneg_left ha hη.le

/-- End to end, with separate errors for completion calibration, phase
gain, stress calibration and the fixed-volume geometric expansion. -/
theorem record_to_direction
    (odd even m v s a g d ed k gap G T Λ η C ec eg eT ea : ℝ)
    (ho : 0 < odd) (hm : 0 < m) (hη : 0 < η) (hC : 0 < C)
    (href : even = m * odd)
    (hs : s = v * (Real.log even - Real.log odd))
    (hgap : a = -v * gap)
    (hc : |Real.log m - η * gap| ≤ ec)
    (hd : d = 2*g*v + ed)
    (hg : |Real.log m - 2*Real.pi*C*k*(2*g)| ≤ eg)
    (ht : |T - k*d| ≤ eT)
    (ha : |a + C*(G-Λ)| ≤ ea) :
    |G-Λ-(2*Real.pi/η)*T| ≤
      (|v| * eg + |2*Real.pi*C*k*ed| + 2*Real.pi*C*eT + η*ea + |v| * ec)/(η*C) := by
  have hr := reference_slope odd even m v s ho hm href hs
  exact direction s a G T Λ η C _ ea _ hη hC
    (clock_bulk m v s g d ed k C T eg eT hC hr hd hg ht) ha
    (area_balance m v s a η gap ec hr hgap hc)

assert_no_sorry record_to_direction

end ReciprocalSeam.Consensus
