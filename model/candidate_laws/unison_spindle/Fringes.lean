import ObserverPatchHolography.EinsteinBranch.TwoFrequencyClock

/-! Convert a full-rank panel of exact binary probabilities into the two
zero-deficit premises. Rank and the common conditional time law are inputs.
A single realization of each binary variable supplies neither equality. -/
namespace Spindle
open MeasureTheory OPH.EinsteinBranch.TwoFrequencyClock
noncomputable section

def harmonics (μ : Measure ℝ) (l h t : ℝ) : Fin 3 × Bool → ℝ :=
  fun i =>
    let g : ℝ := ![l, h, h-l] i.1
    if i.2 then ∫ x, Real.sin (g * (x-t)) ∂μ
    else ∫ x, 1 - Real.cos (g * (x-t)) ∂μ

/-- Rephase any measured cosine and sine pair about the proposed appointment. -/
theorem rephase (a b x t : ℝ) :
    (a * Real.cos x + b * Real.sin x) - (a * Real.cos t + b * Real.sin t) =
    -(a * Real.cos t + b * Real.sin t) * (1 - Real.cos (x-t)) +
      (b * Real.cos t - a * Real.sin t) * Real.sin (x-t) := by
  rw [Real.cos_sub, Real.sin_sub]
  linear_combination -(a * Real.cos x + b * Real.sin x) * (Real.sin_sq_add_cos_sq t)

/-- Six independent columns suffice for one common random elapsed time.
The detector map sends the rephased moments to probability differences. -/
theorem of_probabilities {ι : Type} (μ : Measure ℝ) (l h t : ℝ)
    (hl : l ≠ 0) (hr : Irrational (h / l))
    (il : Integrable (fun x : ℝ => 1 - Real.cos (l*(x-t))) μ)
    (ih : Integrable (fun x : ℝ => 1 - Real.cos (h*(x-t))) μ)
    (D : (Fin 3 × Bool → ℝ) →ₗ[ℝ] (ι → ℝ)) (full : Function.Injective D)
    (measured nominal : ι → ℝ)
    (response : measured - nominal = D (harmonics μ l h t))
    (agreement : measured = nominal) :
    ∀ᵐ x ∂μ, x = t := by
  have zero : harmonics μ l h t = 0 := by
    apply full
    rw [← response, agreement, sub_self, map_zero]
  apply common_random_time μ l h t hl hr il ih
  · simpa [harmonics] using congrFun zero (0, false)
  · simpa [harmonics] using congrFun zero (1, false)

assert_no_sorry rephase
assert_no_sorry of_probabilities
end
end Spindle

namespace Spindle.Radar

/-- Two physically missed packets, one in either direction. The cutoffs and the
emissions can differ at each event. Only the self import bounds them here. -/
theorem missed {e a b f c t₂ t₃ d : ℝ}
    (m : b < e + d) (n : c < f + d)
    (self : e ≤ a) (other : f ≤ b) (early : a ≤ t₂) (late : t₃ ≤ c) :
    t₃ - t₂ < 2*d := by
  linarith

/-- Divide optical lengths by the optical interval from event 2 to event 3.
If the late relay budget is no larger than that interval, both reported
misses cannot be physical. -/
theorem obstruction {d early budget : ℝ} (hm : early < 2*d)
    (hl : 2*d ≤ budget) (hs : budget ≤ early) : False := by
  linarith

/-- Exponential optical chart about a comoving receiver. The remaining
optical interval at 2 is the distance unit. The late packet chain bounds
the duration of an immediate return at 2, in receiver periods. -/
theorem early_echo {α u r b : ℝ} (positive : 0 < α)
    (echo : 1 - Real.exp (-(α*u)) = 2*r) (chain : 2*r ≤ b) (left : b < 1) :
    u ≤ -Real.log (1-b) / α := by
  have h : 1-b ≤ Real.exp (-(α*u)) := by linarith
  have g := Real.log_le_log (by linarith : 0 < 1-b) h
  rw [Real.log_exp] at g
  apply (le_div_iff₀ positive).2
  nlinarith

assert_no_sorry missed
assert_no_sorry obstruction
assert_no_sorry early_echo
end Spindle.Radar
