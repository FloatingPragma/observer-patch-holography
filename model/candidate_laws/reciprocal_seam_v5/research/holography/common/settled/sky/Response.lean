import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import Sky
import Ward

/-! Compare derivatives in corresponding orthonormal frames. The curvature
  of the static family, source calibration, work and local symmetries are
  explicit hypotheses. No Einstein equation or pressure value is an input. -/
namespace V5Common.Sky

open OPH.EinsteinBranch OPH.EinsteinBranch.Quantitative

noncomputable section

/-- The coefficients of variation of a symmetric stress tensor. -/
def reading (ρ x y z p xy xz b yz c : ℝ) : Mat 3 :=
  matrix ![ρ, x, y, z, p, xy, xz, b, yz, c]

/-- One work comparison plus two local symmetries. The volume of the
transported cell must be the volume of that very stress reading. -/
theorem isotropicWork {ρ x y z p xy xz b yz c n dn v dv : ℝ}
    (h₁ : x = -z) (h₂ : y = x) (h₃ : x = -y)
    (h₄ : p = c) (h₅ : b = p)
    (h₆ : xy = -xz) (h₇ : xz = yz) (h₈ : xz = xy)
    (hv : v ≠ 0) (hd : dn ≠ 0)
    (cell : n * dv + v * dn = 0)
    (energy : ρ * v * dn - n * p * dv = 0) :
    reading ρ x y z p xy xz b yz c = fun i j => -ρ * eta 3 i j := by
  obtain ⟨hx, hy, hz, hb, hc, hxy, hxz, hyz⟩ :=
    SkyStress.turns h₁ h₂ h₃ h₄ h₅ h₆ h₇ h₈
  have hp := SkyStress.work hv hd cell energy
  rw [hx, hy, hz, hb, hc, hxy, hxz, hyz, hp]
  funext i j
  fin_cases i <;> fin_cases j <;> norm_num [reading, matrix, eta] <;> rfl

/-- For a homogeneous variation, the ten curvature readings follow from
the static metric. A nonzero error on them is allowed. The pressure input
to the normal test is obtained from the signed work test, not a fit. -/
theorem response {a τ k G g q w ρ x y z p xy xz b yz c n dn v dv ε : ℝ}
    {K : Mat 3}
    (ha : 0 < a) (hτ : 0 < τ) (hq : 0 < q)
    (radius : a^2 = g*q)
    (time : τ*Real.log 2 = 2*Real.pi*a*k)
    (source : ρ*(4*Real.pi*a^3/3)*τ = k)
    (gain : G*Real.log 2 = Real.pi*g)
    (h₁ : x = -z) (h₂ : y = x) (h₃ : x = -y)
    (h₄ : p = c) (h₅ : b = p)
    (h₆ : xy = -xz) (h₇ : xz = yz) (h₈ : xz = xy)
    (hv : v ≠ 0) (hd : dn ≠ 0)
    (cell : n * dv + v * dn = 0)
    (energy : ρ * v * dn - n * p * dv = 0)
    (symm : ∀ i j, K i j = K j i) (he : 0 ≤ ε)
    (geometry : ∀ r, |quadOf K (probes r) - 3/(a^2*q)| ≤ ε) :
    (2*Real.pi)*(4*Real.pi*a^4/3*w)*ρ = Real.log 2*w ∧
    ∀ i j, |K i j - 8*Real.pi*G * reading ρ x y z p xy xz b yz c i j|
       ≤ 17/8*ε := by
  obtain ⟨hs, hρ⟩ := normal (w := w) ha hτ hq radius time source gain
  refine ⟨hs, ?_⟩
  rw [isotropicWork h₁ h₂ h₃ h₄ h₅ h₆ h₇ h₈ hv hd cell energy]
  refine tensor_bound (fun i j => K i j - 8*Real.pi*G * (-ρ * eta 3 i j)) ?_ ε he ?_
  · intro i j
    simp only [symm i j, eta_symm i j]
  · intro r
    have hf : (fun i j => K i j - 8*Real.pi*G * (-ρ * eta 3 i j)) =
        (fun i j => K i j - (-(8*Real.pi*G*ρ)) * eta 3 i j) := by
      funext i j
      ring
    rw [hf, quadOf_sub_smul, (probes_unit_future r).1, hρ, neg_mul_neg, mul_one]
    exact geometry r

/-- Direct finite implication from the observer comparison to the OPH
tensor residual. No pressure symmetry or de Sitter metric in this route.
For every probe the independently calibrated bulk derivative and the
geometry derivative must refer to that same centered receiver. The
integrals I may differ and need only be nonzero. -/
theorem fromRecords {g η Λ : ℝ} {K T : Mat 3}
    {q r A t : Fin 10 → ℝ → ℝ} {I dt : Fin 10 → ℝ}
    (hK : ∀ i j, K i j = K j i) (hT : ∀ i j, T i j = T j i)
    (hη : η ≠ 0) (hI : ∀ i, I i ≠ 0)
    (calibration : η*(4*Real.pi*g) = Real.log 2)
    (fisher : ∀ i z, A i z = 4*Real.pi*g*q i z*(r i z)^2)
    (echo : ∀ i z, t i z = q i z*(r i z)^2)
    (dv : ∀ i, HasDerivAt (t i) (dt i) 0)
    (source : ∀ i, HasDerivAt
      (fun z => bulkEntropy (arm (side (t i z) (t i 0))))
      (2*Real.pi*I i*quadOf T (probes i)) 0)
    (survey : ∀ i, HasDerivAt (A i)
      (-(I i)*(quadOf K (probes i)-Λ)) 0) :
    ∀ i j, residual K T Λ η i j = 0 := by
  have probesZero : ∀ i, |quadOf (residual K T Λ η) (probes i)| ≤ 0 := by
    intro i
    have fixed := stationarity (fisher i) (echo i) calibration (dv i)
    have h := ((source i).add ((survey i).const_mul η)).unique fixed
    rw [residual_charge]
    have hz : quadOf K (probes i) - Λ - 2*Real.pi/η * quadOf T (probes i) = 0 := by
      apply mul_left_cancel₀ (mul_ne_zero (hI i) hη)
      calc
        _ = I i * η * (quadOf K (probes i) - Λ) -
            I i * ((2*Real.pi/η)*η) * quadOf T (probes i) := by ring
        _ = _ := by rw [div_mul_cancel₀ _ hη]; linarith
    rw [hz, abs_zero]
  have sym : ∀ i j, residual K T Λ η i j = residual K T Λ η j i := by
    intro i j
    simp only [OPH.EinsteinBranch.Quantitative.residual, hK i j, hT i j, eta_symm i j]
  intro i j
  have h := tensor_bound _ sym 0 le_rfl probesZero i j
  rw [mul_zero] at h
  exact abs_nonpos_iff.mp h

assert_no_sorry fromRecords
#print axioms fromRecords

assert_no_sorry response
#print axioms response

end
end V5Common.Sky
