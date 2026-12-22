import ObserverPatchHolography.EinsteinBranch.DarkSector
import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import ObserverPatchHolography.EinsteinBranch.StationarityReadout
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Util.AssertNoSorry
import Mathlib.Analysis.Calculus.Deriv.Mul

namespace MamenasVisserGravity.RecordTests

/-- A detector with a real symmetric restriction to the x,v plane. -/
noncomputable def mirrorReading (cross e₁₁ e₂₂ e₁₂ : ℝ) : ℝ :=
  (3/4)*e₁₁ + (1/4)*e₂₂ + 2*cross*e₁₂

noncomputable def purity (cross : ℝ) : ℝ := (3/4)^2 + (1/4)^2 + 2*cross^2

theorem midpoint_self_swap :
    (1-purity (1/4))/2 = 1/8 ∧ (1-purity (-1/4))/2 = 1/8 := by
  norm_num [purity]

theorem one_quadrature_predicts (a b d : ℝ) :
    mirrorReading (1/4) a b d - mirrorReading (-1/4) a b d =
      2*d*(mirrorReading (1/4) (1/2) (1/2) (1/2) -
           mirrorReading (-1/4) (1/2) (1/2) (1/2)) := by
  unfold mirrorReading
  ring

/-- A fixed conditional future readout for each possible first active contact. -/
noncomputable def firstHit (m : ℝ) : List ℝ → ℝ
  | [] => 0
  | y::ys => (m/2)*y + (1-m/2)*firstHit m ys

noncomputable def responsePerSource (m : ℝ) : List ℝ → ℝ
  | [] => 0
  | y::ys => y/2 + (1-m/2)*responsePerSource m ys

theorem first_hit_factorization (m : ℝ) (ys : List ℝ) :
    firstHit m ys = m * responsePerSource m ys := by
  induction ys with
  | nil => simp [firstHit,responsePerSource]
  | cons y ys ih => simp only [firstHit,responsePerSource,ih]; ring

theorem zero_source_response (ys : List ℝ) :
    responsePerSource 0 ys = ys.sum / 2 := by
  induction ys with
  | nil => simp [responsePerSource]
  | cons y ys ih => simp [responsePerSource,ih,add_div]

/-- The conditional finite-history continuation can itself depend on source
    strength. Its derivative drops out at zero. -/
theorem weak_source_derivative {C : ℝ → ℝ} {c : ℝ} (hc : HasDerivAt C c 0) :
    HasDerivAt (fun m => m*C m) (C 0) 0 := by
  simpa using (hasDerivAt_id (0:ℝ)).mul hc

/-- Carry the analyzer through exactly the same ordered frame changes as the material. -/
theorem transported_analyzer {X : Type*} (w : Equiv.Perm X) (read : X → ℝ) (x : X) :
    (fun y => read (w.symm y)) (w x) = read x := by simp

/-- A common dimensionless lapse incurs at least half the two-clock split. -/
theorem common_lapse_error (estimate m : ℝ) :
    |m| ≤ 2*max |estimate-1| |estimate-(1+m)| := by
  have h := abs_sub (estimate-1) (estimate-(1+m))
  have diff : (estimate-1)-(estimate-(1+m)) = m := by ring
  rw [diff] at h
  linarith [le_max_left |estimate-1| |estimate-(1+m)|,
            le_max_right |estimate-1| |estimate-(1+m)|]

/-- A spanning set of reachable rotations cannot all have zero amplitude
    for a functional that is nonzero on a matrix unit. -/
theorem full_span_separates {K V : Type*} [Field K] [AddCommGroup V] [Module K V]
    (f : V →ₗ[K] K) (words : Set V) (spans : Submodule.span K words = ⊤)
    (unit : V) (witness : f unit ≠ 0) : ∃ r ∈ words, f r ≠ 0 := by
  by_contra! all_zero
  have sub : Submodule.span K words ≤ LinearMap.ker f :=
    Submodule.span_le.mpr (fun v hv => all_zero v hv)
  rw [spans] at sub
  exact witness (sub (Submodule.mem_top : unit ∈ (⊤ : Submodule K V)))

/-- The two allowed completion counts are d and 2d. The two independently
    counted frequencies are 1/3 and 2/3 on the enrolled equilibrium. -/
theorem agreement_completion_balance (d slope : ℝ) (hd : 0 < d) :
    slope * (Real.log (2/3) - Real.log (1/3)) +
    slope * (Real.log d - Real.log (2*d)) = 0 := by
  rw [Real.log_mul (by norm_num : (2:ℝ) ≠ 0) hd.ne']
  have h : Real.log (2/3) = Real.log (2:ℝ) + Real.log (1/3) := by
    rw [←Real.log_mul (by norm_num : (2:ℝ) ≠ 0) (by norm_num : (1/3:ℝ) ≠ 0)]
    congr 1
    ring
  rw [h]
  ring

/-- The native unlike-pair herald gives multiplicities (d,d,d,3d). On
    the fixed-marginal orientation transfer their logarithmic slope is fixed. -/
theorem heralded_completion_slope (d : ℝ) (hd : 0 < d) :
    (-Real.log d + Real.log d + Real.log d - Real.log (3*d))/3 = -(Real.log 3/3) := by
  rw [Real.log_mul (by norm_num : (3:ℝ) ≠ 0) hd.ne']
  ring

theorem heralded_entropy_slope :
    (Real.log (1/2) - Real.log (1/6))/3 = Real.log 3/3 := by
  have h : Real.log (1/2) = Real.log (3:ℝ) + Real.log (1/6) := by
    rw [←Real.log_mul (by norm_num : (3:ℝ) ≠ 0) (by norm_num : (1/6:ℝ) ≠ 0)]
    congr 1
    ring
  rw [h]
  ring

/-- Marginal terms disappear in the alternating sum for the measured four cells. -/
theorem fixed_marginal_score (a b c d k₀ k₁ k₂ k₃ : ℝ) :
    -(a+c+k₀)+(a+d+k₁)+(b+c+k₂)-(b+d+k₃) = -k₀+k₁+k₂-k₃ := by ring

assert_no_sorry heralded_completion_slope
assert_no_sorry heralded_entropy_slope
assert_no_sorry fixed_marginal_score
assert_no_sorry agreement_completion_balance
assert_no_sorry OPH.EinsteinBranch.StationarityReadout.unique_clock_score
assert_no_sorry OPH.EinsteinBranch.StationarityReadout.saturated_ceiling_on_fixed_volume_path
assert_no_sorry OPH.EinsteinBranch.Quantitative.two_stock_area_interval
assert_no_sorry OPH.EinsteinBranch.Quantitative.shared_area_error_floor
assert_no_sorry midpoint_self_swap
assert_no_sorry one_quadrature_predicts
assert_no_sorry first_hit_factorization
assert_no_sorry zero_source_response
assert_no_sorry weak_source_derivative
assert_no_sorry transported_analyzer
assert_no_sorry common_lapse_error
assert_no_sorry full_span_separates
assert_no_sorry OPH.EinsteinBranch.inward_acceleration_of_extra_mass

end MamenasVisserGravity.RecordTests
