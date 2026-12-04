import Mathlib

/-!
# Two source channels on one charged repair

An observed strict pair gives two charge readings, with unchanged material at
each endpoint across the alternatives. The donor loses one load unit and either
retains its charge or gains three charge thirds. The results concern work on
matched observer records with explicit locality and model hypotheses. They do
not introduce a native energy meter or a physical stress tensor.
-/

set_option autoImplicit false

namespace OPH.NativeSourceCalibration

/-- Same donor, same initial reading, independently calibrated local energy
changes `stay` and `move`. These two readings determine the two coefficients
in the supplied source model with no unspecified extra energy. -/
theorem donor_coefficients (load charge stay move : ℝ)
    (hs : stay = -load) (hm : move = -load + 3 * charge) :
    load = -stay ∧ charge = (move - stay) / 3 := by
  constructor <;> linarith

/-- An unknown common cost of forming the same pair confounds the load
coefficient. This ambiguity does not affect the charge difference provided the
cost is the same across both sharp outcomes and no current term is present. -/
theorem donor_common_cost_ambiguity (load charge collar offset : ℝ) :
    (-(load + offset) + (collar + offset) = -load + collar) ∧
    (-(load + offset) + 3 * charge + (collar + offset) = -load + 3 * charge + collar) := by
  constructor <;> ring

/-- On this donor the only nonzero charge change is accounted for by the
observed signed flux of the birth seam. A term linear in either one gives the
same comparison unless some new readout separates the two at matched load. -/
theorem donor_flux_ambiguity (charge current shifted q f : ℝ) (hq : f = q) :
    (charge + shifted) * q + (current - shifted) * f = charge * q + current * f := by
  rw [hq]
  ring

/-- On the declared six-seam face the selected edge falls from `3` to `8/3`
in charge thirds without changing any stock charge. The extra row determines
the individual signed-seam coefficient for the model that includes it. The
sum of outward seam changes still equals the donor charge change. -/
theorem donor_and_seam_coefficients (load charge seam stay move circulated : ℝ)
    (hs : stay = -load) (hm : move = -load + 3 * charge + 3 * seam)
    (hc : circulated = -load + 3 * charge + (8 / 3) * seam) :
    load = -stay ∧ seam = 3 * (move - circulated) ∧
      charge = (move - stay) / 3 - seam := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

/-- A whole-enclosure work comparison cannot fix offsets proportional to
conserved total load and total charge, even after granting arbitrary bare
energies before and after. -/
theorem closed_work_invariant (load charge before after nb na qb qa : ℝ)
    (hn : nb = na) (hq : qb = qa) :
    (before + load * nb + charge * qb) - (after + load * na + charge * qa) = before - after := by
  rw [hn, hq]
  ring

/-- Three native repair footprints have the same two-site reduction with
one, two and three complementary enrolled bonds removed, respectively.
The first two work readings in the additive site-and-bond class determine
the third. These work readings are premises, not supplied by the archive. -/
theorem closed_work_heldout (site bond first second third : ℝ)
    (h₁ : first = 2 * site + bond) (h₂ : second = 2 * site + 2 * bond)
    (h₃ : third = 2 * site + 3 * bond) : third = 2 * second - first := by
  linarith

#print axioms donor_coefficients
#print axioms donor_common_cost_ambiguity
#print axioms donor_flux_ambiguity
#print axioms donor_and_seam_coefficients
#print axioms closed_work_invariant
#print axioms closed_work_heldout

end OPH.NativeSourceCalibration
