import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import Tangent

/-! Feed the fixed 19-bin experiment into OPH's finite error theorem.
    s and a are slopes of two different measured functions. The same
    q,x,y,z and the same independent source and survey errors apply to
    all observations in a given frame. No echo tuning or work input. -/
namespace V5Common.Sky.Tangent

open OPH.EinsteinBranch OPH.EinsteinBranch.Quantitative

noncomputable section

theorem fixedReaderTensor {K T : Mat 3} {L η Λ ℓ eb ea : ℝ}
    {q x y z : Fin 10 → ℝ → ℝ} {s a : Fin 10 → ℝ}
    (hK : ∀ i j, K i j = K j i) (hT : ∀ i j, T i j = T j i)
    (hη : 0 < η) (hℓ : 0 < ℓ) (heb : 0 ≤ eb) (hea : 0 ≤ ea)
    (cal : η*(4*Real.pi*L^2) = Real.log 2)
    (hq : ∀ i, DifferentiableAt ℝ (q i) 0) (hx : ∀ i, DifferentiableAt ℝ (x i) 0)
    (hy : ∀ i, DifferentiableAt ℝ (y i) 0) (hz : ∀ i, DifferentiableAt ℝ (z i) 0)
    (q₀ : ∀ i, q i 0 = 1/2) (x₀ : ∀ i, x i 0 = 0)
    (y₀ : ∀ i, y i 0 = 0) (z₀ : ∀ i, z i 0 = 3/4)
    (reports : ∀ i, HasDerivAt (fun t =>
      bulkEntropy (data dim (prob (q i t) (z i t)))) (s i) 0)
    (angular : ∀ i, HasDerivAt (fun t =>
      4*Real.pi*L^2*(q i t*((x i t)^2+(y i t)^2+(z i t)^2))) (a i) 0)
    (source : ∀ i, |s i - 2*Real.pi*coefficient ℓ*quadOf T (probes i)| ≤ eb)
    (survey : ∀ i, |a i + coefficient ℓ*(quadOf K (probes i)-Λ)| ≤ ea)
    (i j : Fin 4) :
    |OPH.EinsteinBranch.Quantitative.residual K T Λ η i j| ≤
      17/8*((eb+η*ea)/(η*coefficient ℓ)) := by
  have stationaryRates : ∀ k, |s k + η*a k| ≤ 0 := by
    intro k
    have rate := area_rate (hq k) (hx k) (hy k) (hz k)
      (q₀ k) (x₀ k) (y₀ k) (z₀ k)
    have hs := (reports k).add ((angular k).const_mul η)
    have eq : s k + η*a k = 0 := by
      apply hs.unique
      convert rate using 1
      funext t
      simp only [Pi.add_apply, ← cal]
      ring
    rw [eq, abs_zero]
  simpa only [add_zero] using small_ball_tensor_bound K T hK hT s a Λ η ℓ eb ea 0
      hη hℓ heb hea le_rfl source survey stationaryRates i j

assert_no_sorry fixedReaderTensor
#print axioms fixedReaderTensor

end
end V5Common.Sky.Tangent
