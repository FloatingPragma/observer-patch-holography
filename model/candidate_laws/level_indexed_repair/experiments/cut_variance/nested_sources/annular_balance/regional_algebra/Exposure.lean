import ObserverPatchHolography.EinsteinBranch.Entropy
import Mathlib.Analysis.SpecialFunctions.BinaryEntropy
import Mathlib.Util.AssertNoSorry

/-! An exposure changes only the probability of which of two distinguishable
donors was prepared. Conditional states, apparatus, and gains are fixed. -/
namespace OPH.RegionalExposure

open OPH.EinsteinBranch

/-- Entropy in nats for a donor mixture with fixed within-sector entropies. -/
noncomputable def entropy (A B p : ℝ) : ℝ := Real.binEntropy p + (1-p)*A + p*B

/-- The paper's central direct-sum entropy specialized to two retained sectors. -/
theorem retained_bulk (D : CentralSectorData Bool) (p : ℝ)
    (zero : D.probability false = 1-p) (three : D.probability true = p) :
    bulkEntropy D = entropy (D.blockEntropy false) (D.blockEntropy true) p := by
  simp [bulkEntropy, shannonTerm, zero, three, entropy, Real.binEntropy]
  ring

private theorem quarter : Real.binEntropy (1/4) = 2*Real.log 2 - (3/4)*Real.log 3 := by
  have four : Real.log 4 = 2*Real.log 2 := by
    rw [show (4:ℝ) = 2^2 by norm_num, Real.log_pow]
    norm_num
  unfold Real.binEntropy
  rw [show (1-1/4:ℝ) = 3/4 by norm_num, Real.log_inv, Real.log_inv, Real.log_div (by norm_num) (by norm_num),
      Real.log_div (by norm_num) (by norm_num), Real.log_one, four]
  ring

/-- Independent of both conditional entropies, including fixed edge-sector contributions. -/
theorem midpoint (A B : ℝ) :
    entropy A B (1/2) - (entropy A B (1/4) + entropy A B (3/4))/2 =
      (3/4)*Real.log 3 - Real.log 2 := by
  unfold entropy
  rw [show (1/2:ℝ) = 2⁻¹ by norm_num, Real.binEntropy_two_inv,
      show (3/4:ℝ) = 1-1/4 by norm_num, Real.binEntropy_one_sub, quarter]
  ring

theorem gap_pos : 0 < (3/4)*Real.log 3 - Real.log 2 := by
  have bound : Real.binEntropy (1/4) < Real.log 2 :=
    Real.binEntropy_lt_log_two.mpr (by norm_num)
  rw [quarter] at bound
  linarith

/-- A fixed affine reader, including a donor-blind constant output, incurs
this uniform error on the three exposures. -/
theorem affine_error (A B offset gain ε : ℝ)
    (test : ∀ p ∈ ([1/4,1/2,3/4] : List ℝ), |entropy A B p - (offset+gain*p)| ≤ ε) :
    ((3/4)*Real.log 3 - Real.log 2)/2 ≤ ε := by
  have q := (abs_le.mp (test (1/4) (by simp))).1
  have m := (abs_le.mp (test (1/2) (by simp))).2
  have t := (abs_le.mp (test (3/4) (by simp))).1
  linarith only [q,m,t,midpoint A B]

private theorem entropy_deriv (A B p : ℝ) (h₀ : p ≠ 0) (h₁ : p ≠ 1) :
    deriv (entropy A B) p = Real.log (1-p)-Real.log p-A+B := by
  have d := (((Real.hasDerivAt_binEntropy h₀ h₁).add
    (((hasDerivAt_const p (1:ℝ)).sub (hasDerivAt_id p)).mul_const A)).add
    ((hasDerivAt_id p).mul_const B)).deriv
  change deriv (entropy A B) p = _ at d
  rw [d]
  ring

/-- A comparison of slopes at two controlled exposures. -/
theorem slope_gap (A B : ℝ) :
    deriv (entropy A B) (1/4) - deriv (entropy A B) (3/4) = 2*Real.log 3 := by
  rw [entropy_deriv A B _ (by norm_num) (by norm_num),
      entropy_deriv A B _ (by norm_num) (by norm_num),
      show (1-1/4:ℝ) = 3/4 by norm_num, show (1-3/4:ℝ) = 1/4 by norm_num,
      Real.log_div (by norm_num) (by norm_num), Real.log_div (by norm_num) (by norm_num),
      Real.log_one]
  ring

/-- Any fixed-gain mean of a fixed per-arm quantity has the same slope k on
both exposures. At least one mismatch then has magnitude at least log 3. -/
theorem slope_error (A B k ε : ℝ)
    (q : |deriv (entropy A B) (1/4)-k| ≤ ε)
    (t : |deriv (entropy A B) (3/4)-k| ≤ ε) : Real.log 3 ≤ ε := by
  linarith only [(abs_le.mp q).2, (abs_le.mp t).1, slope_gap A B]

assert_no_sorry retained_bulk
assert_no_sorry midpoint
assert_no_sorry gap_pos
assert_no_sorry affine_error
assert_no_sorry slope_gap
assert_no_sorry slope_error
end OPH.RegionalExposure
