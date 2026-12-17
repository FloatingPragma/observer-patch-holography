import Window

/-! Specialization to the calibrated static survey. Separate measured
    exposure, proper units, homogeneous allocation and geometry inputs. -/
namespace V5Common.Window

open OPH.EinsteinBranch OPH.EinsteinBranch.Quantitative
open V5Common.Sky.Tangent

noncomputable section

/-- h is the probability of the BD flip per primary. q is the AC
    incidence. At fixed surveyed volume E = N (χ - sin χ cos χ).
    The equality of incidence slopes comes from the two arm records. -/
theorem exposureSlope {q r h : ℝ → ℝ} {α b E : ℝ}
    (guard : ∀ t, q t = 1-2*h t)
    (hit : HasDerivAt h (α/2) 0)
    (q₀ : q 0 = 1/2) (r₀ : r 0 = 3/4)
    (dr : HasDerivAt r b 0)
    (fixed : 4*q 0*r 0^2*b = 3*E*α) :
    HasDerivAt q (-α) 0 ∧
    HasDerivAt (fun t => q t * (r t)^2) (-α*(9/16-2*E)) 0 := by
  have dq : HasDerivAt q (-α) 0 := by
    convert (hit.const_mul 2).const_sub 1 using 1
    · exact funext guard
    · ring
  refine ⟨dq, ?_⟩
  convert dq.mul (dr.pow 2) using 1
  norm_num [Pi.pow_apply, q₀, r₀] at fixed ⊢
  linarith

/-- Under the clock and uniform-density hypotheses, transform
    the occupation derivative to the weighted normal source rate. -/
theorem workRate {α I Φ a τ k ρ : ℝ} (ht : 0 < τ)
    (clock : τ * Real.log 2 = 2*Real.pi*a*k)
    (allocation : ρ*(4*Real.pi*a^3/3)*τ = k*α)
    (volume : I = 4*Real.pi*a^4/3*Φ) :
    (α*Φ)*Real.log 2 = 2*Real.pi*I*ρ := by
  rw [volume]
  apply mul_right_cancel₀ ht.ne'
  calc
    _ = α*Φ*(τ*Real.log 2) := by ring
    _ = (2*Real.pi*a*Φ)*(k*α) := by rw [clock]; ring
    _ = _ := by rw [← allocation]; ring

/-- This is the Einstein residual for the calibrated family only.
    The two normal readings are specified independently in their own
    units. The fixed-volume constraint is first order. -/
theorem fromExposure {K T : Mat 3} {L η a τ k E ℓ : ℝ}
    {q r h : Fin 10 → ℝ → ℝ} {α b : Fin 10 → ℝ}
    (hK : ∀ i j, K i j = K j i) (hT : ∀ i j, T i j = T j i)
    (hη : 0 < η) (hℓ : 0 < ℓ) (_ha : 0 < a) (ht : 0 < τ) (hk : 0 < k)
    (cal : η*(4*Real.pi*L^2) = Real.log 2)
    (ruler : L^2 = 2*a^2)
    (clock : τ*Real.log 2 = 2*Real.pi*a*k)
    (weight : coefficient ℓ = 4*Real.pi*a^4/3*(9/16-2*E))
    (guard : ∀ i t, q i t = 1-2*h i t)
    (hit : ∀ i, HasDerivAt (h i) (α i/2) 0)
    (q₀ : ∀ i, q i 0 = 1/2) (r₀ : ∀ i, r i 0 = 3/4)
    (dr : ∀ i, HasDerivAt (r i) (b i) 0)
    (fixed : ∀ i, 4*q i 0*r i 0^2*b i = 3*E*α i)
    (allocated : ∀ i, quadOf T (directions i)*(4*Real.pi*a^3/3)*τ = k*α i)
    (static : ∀ i, quadOf K (directions i)*a^2 = 6*α i)
    (i j : Fin 4) :
    OPH.EinsteinBranch.Quantitative.residual K T 0 η i j = 0 := by
  let Φ := 9/16-2*E
  have slopes := fun u => exposureSlope (guard u) (hit u) (q₀ u) (r₀ u) (dr u) (fixed u)
  let z : Fin 10 → ℝ → ℝ := fun _ _ => 0
  have dz : ∀ u, DifferentiableAt ℝ (z u) 0 := fun _ => differentiableAt_const _
  have z₀ : ∀ u, z u 0 = 0 := fun _ => rfl
  have dq := fun u => (slopes u).1.differentiableAt
  have dR := fun u => (dr u).differentiableAt
  have reports : ∀ u, HasDerivAt (fun t =>
      bulkEntropy (data dim (prob (q u t) (r u t)))) (α u*Φ*Real.log 2) 0 := by
    intro u
    have m := area_rate (dq u) (dz u) (dz u) (dR u) (q₀ u) (z₀ u) (z₀ u) (r₀ u)
    convert m.sub ((slopes u).2.mul_const (Real.log 2)) using 1
    · funext t
      simp [z]
    · unfold Φ
      ring
  let W := fun (u : Fin 10) t => -k*(q u t*(r u t)^2)
  have action : ∀ u, HasDerivAt (W u) (k*(α u*Φ)) 0 := by
    intro u
    convert (slopes u).2.const_mul (-k) using 1
    unfold Φ
    ring
  have angular : ∀ u, HasDerivAt (fun t => 4*Real.pi*L^2*
      (q u t*((z u t)^2+(z u t)^2+(r u t)^2))) (4*Real.pi*L^2*(-α u*Φ)) 0 := by
    intro u
    simpa [z, Φ] using (slopes u).2.const_mul (4*Real.pi*L^2)
  have source : ∀ u, |Real.log 2/k*(k*(α u*Φ)) -
      2*Real.pi*coefficient ℓ*quadOf T (directions u)| ≤ 0 := by
    intro u
    rw [← workRate ht clock (allocated u) weight]
    unfold Φ
    apply le_of_eq
    rw [abs_eq_zero]
    field_simp
    ring
  have survey : ∀ u, |4*Real.pi*L^2*(-α u*Φ) +
      coefficient ℓ*(quadOf K (directions u)-0)| ≤ 0 := by
    intro u
    rw [ruler, weight, sub_zero]
    apply le_of_eq
    rw [abs_eq_zero]
    unfold Φ
    linear_combination (4*Real.pi*a^2/3*(9/16-2*E)) * (static u)
  have res := withinWindow hK hT hη hℓ (le_refl _) (le_refl _) cal dq dz dz dR
    q₀ z₀ z₀ r₀ reports angular hk.ne' (fun u t => by simp [z, W])
    action source survey i j
  simpa using res

assert_no_sorry fromExposure
#print axioms fromExposure

end
end V5Common.Window
