import ObserverPatchHolography.EinsteinBranch.SmallBall
import Records
import capacity.Sandwich

/-! An ordinary binary area standard and a structural boundary dictionary.
The response to the source is a conclusion. No measured area difference,
gravitational acceleration or fitted coupling is an input. -/
namespace OPH.RimTransfer
open Real EinsteinBranch
noncomputable section

def cost (a b p : ℝ) : ℝ := (1-p)*b + p*a

theorem cost_rate {a b v : ℝ} {p : ℝ → ℝ} (h : HasDerivAt p v 0) :
    HasDerivAt (fun t => cost a b (p t)) ((a-b)*v) 0 := by
  have j := ((h.const_sub 1).mul_const b).fun_add (h.mul_const a)
  convert j using 1
  ring

/-- Five settings, one fresh copy each. The record slopes are obtained
from the two kick responses by ReciprocalSeam.RimRecords.slope. The hypotheses lo, hi
concern coding on proper patches, independently of this source. -/
theorem stationarity (a b : ℝ) (ha : 0 < a)
    (lo : ∀ m n : ℕ, 2^m ≤ (3:ℕ)^n → (m:ℝ)*a ≤ n*b)
    (hi : ∀ m n : ℕ, 3^n ≤ (2:ℕ)^m → (n:ℝ)*b ≤ m*a)
    (v : Fin 5 → ℝ) (x y : ℝ) (current : ∑ e, v e = -(x+y)/2) :
    (∑ e, log (3/2) * v e) + ((a-b)*(-(x+y)/2))/(4*(a/(4*log 2))) = 0 := by
  have h2 : 0 < log 2 := log_pos (by norm_num)
  have h := (div_eq_div_iff ha.ne' h2.ne').mp (RimCapacity.ratio ha lo hi)
  have coeff : (a-b)/(4*(a/(4*log 2))) = -log (3/2) := by
    rw [log_div (by norm_num) (by norm_num)]
    field_simp
    nlinarith
  rw [ReciprocalSeam.RimRecords.slope v x y current,
    mul_div_right_comm (a-b) (-(x+y)/2), coeff]
  ring

/-- The identification in 'shape' concerns the common small-ball geometry:
a unit change of odd probability replaces ternary by binary surplus area.
One must establish that dictionary on the ball, and the material normalization
in 'stress'. Neither equality follows from an uncalibrated entropy count. -/
theorem rest (a b ℓ T curvature : ℝ) (ha : 0 < a) (hℓ : 0 < ℓ)
    (lo : ∀ m n : ℕ, 2^m ≤ (3:ℕ)^n → (m:ℝ)*a ≤ n*b)
    (hi : ∀ m n : ℕ, 3^n ≤ (2:ℕ)^m → (n:ℝ)*b ≤ m*a)
    (v : Fin 5 → ℝ) (x y : ℝ) (current : ∑ e, v e = -(x+y)/2)
    (stress : log (3/2)*(-(x+y)/2) = (8*Real.pi^2*ℓ^4/15)*T)
    (shape : (a-b)*(∑ e, v e) = -(4*Real.pi*ℓ^4/15)*curvature) :
    curvature = 8*Real.pi*(a/(4*log 2))*T := by
  have h2 : 0 < log 2 := log_pos (by norm_num)
  let P : SmallBallPremises := {
    G := a/(4*log 2)
    ell := ℓ
    stressContraction := T
    geometryContraction := curvature
    deltaBulkEntropy := ∑ e, log (3/2)*v e
    deltaArea := (a-b)*(-(x+y)/2)
    G_pos := by positivity
    ell_pos := hℓ
    stationarity := stationarity a b ha lo hi v x y current
    continuumKernel := (ReciprocalSeam.RimRecords.slope v x y current).trans stress
    fixedVolumeArea := by rwa [current] at shape
  }
  exact restFrameEinsteinRelation P

assert_no_sorry cost_rate
assert_no_sorry stationarity
assert_no_sorry rest
#print axioms rest
end
end OPH.RimTransfer
