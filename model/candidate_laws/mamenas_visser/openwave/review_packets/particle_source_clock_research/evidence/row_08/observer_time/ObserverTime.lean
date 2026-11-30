import Dynamics.StoneConverse
import Time.ClockReadout

namespace OPH.MamenasVisser.ObserverTime

/-- Once the native exposure family is attached to the stated observer
    clock, the finite Stone consumer needs no independent calorimeter. -/
theorem generator_of_recorded_group
    (α : ℝ → (Matrix (Fin 3) (Fin 3) ℂ ≃⋆ₐ[ℂ] Matrix (Fin 3) (Fin 3) ℂ))
    (zero : ∀ x, α 0 x=x)
    (group : ∀ s t : ℝ, ∀ x, α (s+t) x=α s (α t x))
    (continuous : ∀ x, Continuous fun t : ℝ => α t x) :
    ∃ h : Matrix (Fin 3) (Fin 3) ℂ, IsSelfAdjoint h ∧
      ∀ t x, α t x=OPH.Dynamics.stonePropagator h t*x*
        OPH.Dynamics.stonePropagator h (-t) :=
  OPH.Dynamics.finiteStoneConverse_of_continuous α zero group continuous

/-- The same full-M3 flow fixes the generator up to a scalar, rather than
    merely selecting one of its many conserved meters. -/
theorem generator_unique_for_recorded_flow
    {h₁ h₂ : Matrix (Fin 3) (Fin 3) ℂ}
    (self₁ : IsSelfAdjoint h₁) (self₂ : IsSelfAdjoint h₂)
    (same : ∀ t x, OPH.Dynamics.stonePropagator h₁ t*x*
      OPH.Dynamics.stonePropagator h₁ (-t)=
      OPH.Dynamics.stonePropagator h₂ t*x*
      OPH.Dynamics.stonePropagator h₂ (-t)) :
    ∃ r : ℝ, h₁=h₂+(r:ℂ) • 1 :=
  OPH.Dynamics.stoneFlow_generator_unique_up_to_real_scalar self₁ self₂ same

/-- The center has no effect on a host-relative excitation gap. -/
theorem relative_gap_ignores_center (center excited host : ℝ) :
    (center+excited)-(center+host)=excited-host := by ring

/-- A particle/hole formation reference and its source contain the same
    pair of sectors, so their independently arbitrary centers cancel. -/
theorem pair_reference_centers_cancel (c₀ c₁ a b g₀ g₁ : ℝ) :
    ((c₀+a)+(c₁+b))-((c₀+g₀)+(c₁+g₁))=(a-g₀)+(b-g₁) := by ring

/-- Changing to a positive, shared-event clock unit preserves the sign of
    an independently positive gap. -/
theorem positive_gap_in_clock_units {gap duration : ℝ}
    (hg : 0<gap) (ht : 0<duration) : 0<gap/duration := div_pos hg ht

end OPH.MamenasVisser.ObserverTime
