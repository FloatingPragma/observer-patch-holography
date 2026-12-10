import Mathlib

/-! A second stock writes a uniform flux; the negative tag sees its work at the next two gates.
The signs below orient the ring in the sense of the writer's trip. -/
namespace ReciprocalSeam.FluxPeriod

noncomputable def linkEnergy (f : ℝ) : ℝ := f ^ 2 / 18

noncomputable def contrast (f : ℝ) : ℝ :=
  (linkEnergy (f + 3) - linkEnergy f) - (linkEnergy (f - 3) - linkEnergy f)

theorem contrast_measures_flux (f : ℝ) : contrast f = 2 * f / 3 := by
  unfold contrast linkEnergy
  ring

/-- A returning stock of charge q writes -q on every oriented seam. -/
theorem writer_to_negative_reference (q : ℝ) :
    contrast (-q) / contrast 3 = q / (-3) := by
  simp only [contrast_measures_flux]
  ring

/-- Equal raw electric words at every seam after shifting the tag's winding
and adding three more colour turns. The hopping terms coincide under that shift. -/
theorem equivalent_electric_words (wind : Fin 10 → ℤ) (turns : ℤ) (e : Fin 10) :
    3 * (wind e + 1) - (turns + 3) = 3 * wind e - turns := by ring

/-- Flipping orientation pairs the one- and two-turn sectors after one tag winding.
The reflected seams can be reindexed in the sum of their local energies. -/
theorem reflected_electric_words (crossings turns : ℤ) :
    3 * (1 - crossings) - (3 - turns) = -(3 * crossings - turns) := by ring

theorem reflected_link_energy (f : ℝ) : linkEnergy (-f) = linkEnergy f := by
  unfold linkEnergy
  ring

/-- Local survival after a two-line filter. The common energy zero cancels. -/
theorem third_return (offset amplitude x : ℝ) :
    (offset + amplitude) - (offset + amplitude * (4*x^3-3*x)) =
      ((offset + amplitude) - (offset + amplitude*x)) * (1+2*x)^2 := by ring

end ReciprocalSeam.FluxPeriod
