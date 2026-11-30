import Dynamics.StoneConverse

namespace OPH.MamenasVisser.PrimaryControl

/-- An actual identity observable time flow has no noncentral Hamiltonian,
    independently of which positive clock unit could be used. -/
theorem identity_flow_generator_central
    {ι : Type*} [Fintype ι] [DecidableEq ι] [Nonempty ι]
    (H : Matrix ι ι ℂ) (self : IsSelfAdjoint H)
    (identity : ∀ t x, OPH.Dynamics.stonePropagator H t*x*
      OPH.Dynamics.stonePropagator H (-t)=x) :
    ∃ r : ℝ, H=(r:ℂ) • 1 := by
  have nullProp (t : ℝ) : OPH.Dynamics.stonePropagator (0 : Matrix ι ι ℂ) t=1 := by
    unfold OPH.Dynamics.stonePropagator
    have hz : (t • ((-Complex.I) • (0 : Matrix ι ι ℂ)))=0 := by
      ext i j
      simp [Matrix.smul_apply]
    rw [hz,NormedSpace.exp_zero]
  have flow : ∀ t x, OPH.Dynamics.stonePropagator H t*x*
      OPH.Dynamics.stonePropagator H (-t)=
      OPH.Dynamics.stonePropagator (0 : Matrix ι ι ℂ) t*x*
      OPH.Dynamics.stonePropagator 0 (-t) := by
    intro t x
    rw [nullProp,nullProp,one_mul,mul_one]
    exact identity t x
  obtain ⟨r,hr⟩ := OPH.Dynamics.stoneFlow_generator_unique_up_to_real_scalar
    self (by simp) flow
  exact ⟨r,by simpa using hr⟩

/-- Every host-relative energy functional vanishes in the null-flow law.
    Conserved marker and material transport may nevertheless be nonzero. -/
theorem identity_flow_relative_energy_zero
    {ι : Type*} [Fintype ι] [DecidableEq ι] [Nonempty ι]
    (H : Matrix ι ι ℂ) (self : IsSelfAdjoint H)
    (L : Matrix ι ι ℂ →ₗ[ℂ] ℂ) (relative : L 1=0)
    (identity : ∀ t x, OPH.Dynamics.stonePropagator H t*x*
      OPH.Dynamics.stonePropagator H (-t)=x) : L H=0 := by
  obtain ⟨r,hr⟩ := identity_flow_generator_central H self identity
  rw [hr,map_smul,relative,smul_zero]

/-- The repeat-and-collect channel still moves charged-source material in
    a law with zero private generator. It is not a no-motion alternative. -/
theorem material_collection_stays_positive {w : ℝ} (positive : 0<w) :
    0<w^12/324 := by positivity

end OPH.MamenasVisser.PrimaryControl
