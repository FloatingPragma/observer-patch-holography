import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import ObserverPatchHolography.EinsteinBranch.StationarityReadout

/-!
# When the survey at 16 misses a comparison

Shift probability from word 40 to word 30, holding word 28 fixed.
The hypotheses concern the admitted mixture and the survey on that same
mixture. Identifying its volume with physical volume is a separate question.
-/

namespace UnisonReply.Survey

noncomputable section

def entropy (p40 p30 p28 t : ℝ) : ℝ :=
  Real.negMulLog (p40 - t) + Real.negMulLog (p30 + t) + Real.negMulLog p28

variable {p40 p30 : ℝ} (p28 : ℝ)

theorem word_slope (h40 : 0 < p40) (h30 : 0 < p30) :
    HasDerivAt (entropy p40 p30 p28) (Real.log (p40 / p30)) 0 := by
  have down : HasDerivAt (fun t : ℝ => p40 - t) (-1) 0 := by
    simpa using (hasDerivAt_const (0 : ℝ) p40).sub (hasDerivAt_id' (0 : ℝ))
  have up : HasDerivAt (fun t : ℝ => p30 + t) 1 0 := by
    simpa using (hasDerivAt_const (0 : ℝ) p30).add (hasDerivAt_id' (0 : ℝ))
  have a := (Real.hasDerivAt_negMulLog (by simpa using h40.ne' : p40 - 0 ≠ 0)).comp 0 down
  have b := (Real.hasDerivAt_negMulLog (by simpa using h30.ne' : p30 + 0 ≠ 0)).comp 0 up
  rw [Real.log_div h40.ne' h30.ne']
  convert (a.add b).add (hasDerivAt_const (0 : ℝ) (Real.negMulLog p28)) using 1
  simp
  ring

theorem blind_slope (h30 : 0 < p30) (more : p30 < p40)
    (area : ℝ → ℝ) (blind : HasDerivAt area 0 0) (η : ℝ) :
    HasDerivAt (fun t => entropy p40 p30 p28 t + η * area t)
      (Real.log (p40 / p30)) 0 ∧ 0 < Real.log (p40 / p30) := by
  refine ⟨?_, Real.log_pos ((one_lt_div h30).mpr more)⟩
  simpa using (word_slope p28 (h30.trans more) h30).add (blind.const_mul η)

open scoped Topology in
/-- The fixed-volume ceiling theorem contradicts saturation for this survey. -/
theorem no_saturation (h30 : 0 < p30) (more : p30 < p40)
    (volume area ceiling : ℝ → ℝ) (η : ℝ)
    (fixed : ∀ᶠ t in 𝓝 (0 : ℝ), volume t = volume 0)
    (blind : HasDerivAt area 0 0)
    (bound : ∀ᶠ t in 𝓝 (0 : ℝ), entropy p40 p30 p28 t + η * area t ≤ ceiling (volume t)) :
    entropy p40 p30 p28 0 + η * area 0 ≠ ceiling (volume 0) := by
  intro sat
  have zero := OPH.EinsteinBranch.StationarityReadout.saturated_ceiling_on_fixed_volume_path
    volume (entropy p40 p30 p28) area ceiling η _ _ fixed bound sat
    (word_slope p28 (h30.trans more) h30) blind
  exact (blind_slope p28 h30 more area blind η).2.ne' (by simpa using zero)

/-- With minus probability r and two independent fair splits, word 40 has
weight 1-r/2 and each of 30 and 28 has weight r/4. The derivative is per
unit of mass shifted from 40 to 30, with r indexing the reference only. -/
theorem fair_reference_bound {r : ℝ} (hr : 0 < r) (hi : r ≤ 1) :
    Real.log 2 ≤ Real.log ((1 - r/2) / (r/4)) := by
  apply Real.log_le_log (by norm_num)
  exact (le_div_iff₀ (by linarith : 0 < r/4)).mpr (by linarith)

assert_no_sorry word_slope
assert_no_sorry blind_slope
assert_no_sorry no_saturation
assert_no_sorry fair_reference_bound

end

end UnisonReply.Survey
