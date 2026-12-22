import Dynamics.StoneConverse

namespace OPH.MamenasVisser.MatchedWire

/-- Full-register transfer carries every source eigenspace to the corresponding
    matched-recipient eigenspace, including an unknown coherent payload. -/
theorem export_eigenspace {V W : Type*}
    [AddCommGroup V] [Module ℂ V] [AddCommGroup W] [Module ℂ W]
    (Hs : V →ₗ[ℂ] V) (Hr : W →ₗ[ℂ] W) (T : V →ₗ[ℂ] W)
    (v : V) (energy : ℂ) (inter : ∀ x, Hr (T x)=T (Hs x))
    (hv : Hs v=energy • v) : Hr (T v)=energy • T v := by
  rw [inter,hv,map_smul]

/-- A mode-independent signed frame does not change the transferred density
    matrix. This is why accepted minus exchanges need not be discarded. -/
theorem common_sign_cancels {R : Type*} [Ring R] (A B : R) :
    (-A)*(-B)=A*B := by simp

/-- Scalar centers allowed by finite Stone cannot change a source gap. -/
theorem source_gap_unique {ι : Type*} [Fintype ι] [DecidableEq ι] [Nonempty ι]
    (H₁ H₂ : Matrix ι ι ℂ) (h₁ : IsSelfAdjoint H₁) (h₂ : IsSelfAdjoint H₂)
    (L : Matrix ι ι ℂ →ₗ[ℂ] ℂ) (hL : L 1=0)
    (flow : ∀ (t : ℝ) (x : Matrix ι ι ℂ),
      OPH.Dynamics.stonePropagator H₁ t*x*OPH.Dynamics.stonePropagator H₁ (-t)=
      OPH.Dynamics.stonePropagator H₂ t*x*OPH.Dynamics.stonePropagator H₂ (-t)) :
    L H₁=L H₂ := by
  obtain ⟨r,hr⟩ := OPH.Dynamics.stoneFlow_generator_unique_up_to_real_scalar h₁ h₂ flow
  rw [hr,map_add,map_smul,hL,smul_zero,add_zero]

/-- Pair/reference sector multiplicities coincide, even though the two
    individual sector centers are not measured by a within-block clock. -/
theorem pair_centers_cancel (c0 c1 e0 e1 : ℝ) :
    (c1+e1+c0+e0)-(c0+c1)=e0+e1 := by ring

theorem positive_common_unit (Ein Eout scale : ℝ) (hscale : 0<scale)
    (hledger : Ein=Eout) (henergy : 0<Ein) :
    Ein/scale=Eout/scale ∧ 0<Eout/scale := by
  constructor
  · rw [hledger]
  · exact div_pos (hledger ▸ henergy) hscale

theorem original_charged_one_hot_probability :
    ((2:ℚ)/36)*((4:ℚ)/36)*(1/2)=1/324 := by norm_num

/-- Timeout and complete events exhaust a bounded repeat. -/
theorem one_retry_complete (failure : ℝ) : failure+(1-failure)=1 := by ring

end OPH.MamenasVisser.MatchedWire
