import Thermodynamics.EinsteinPremiseLink

/-!
# From counted turn sectors to the first law on a finite record algebra

The measured hypothesis is equality of the word probabilities in each
sector. The geometric meaning of the sectors and the conversion to a
stress measurement remain separate physical questions.
-/

open OPH.Thermodynamics OPH.EinsteinBranch

namespace Janus.Turns

variable {Ω : Type} [Fintype Ω] {I : Type}
variable (angle : Ω → I) (p : I → ℝ) (d : I → ℕ) (τ : Ω → ℝ)

noncomputable def bulk (w : Ω) := -Real.log (p (angle w)) / (2 * Real.pi)
noncomputable def edge (w : Ω) := Real.log (d (angle w) : ℝ)

omit [Fintype Ω] in
/-- Count d distinct records in each angle class of total probability p. -/
theorem counted_split (hp : ∀ i, 0 < p i) (hd : ∀ i, 0 < (d i : ℝ))
    (h : ∀ w, τ w = p (angle w) / (d (angle w) : ℝ)) (w : Ω) :
    -Real.log (τ w) = 2 * Real.pi * bulk angle p w + edge angle d w := by
  have hn : (2 * Real.pi : ℝ) ≠ 0 := by positivity
  rw [h w, Real.log_div (hp _).ne' (hd _).ne', bulk, edge, mul_div_cancel₀ _ hn]
  ring

/-- All three equalities on the full mass-zero tangent space. -/
theorem counted_premises (hp : ∀ i, 0 < p i) (hd : ∀ i, 0 < (d i : ℝ))
    (h : ∀ w, τ w = p (angle w) / (d (angle w) : ℝ)) :
    FiniteFirstLawPremises (thermoFirstLawData Ω τ (bulk angle p) (edge angle d)) :=
  thermoFirstLawData_passes τ (bulk angle p) (edge angle d)
    (counted_split angle p d τ hp hd h)

/-- Feed the resulting premise package into the existing Einstein branch. -/
theorem counted_first_law (hp : ∀ i, 0 < p i) (hd : ∀ i, 0 < (d i : ℝ))
    (h : ∀ w, τ w = p (angle w) / (d (angle w) : ℝ)) (v : MassZero Ω) :
    let D := thermoFirstLawData Ω τ (bulk angle p) (edge angle d)
    D.entropyDifferential v = 2 * Real.pi * D.bulkPairing v + D.edgeDifferential v :=
  finite_bulk_edge_central_first_law _ (counted_premises angle p d τ hp hd h) v

/-- The final return comparison loses the distinction between the two prefix
entropies unless the observer also knows which slot is being scored. -/
theorem return_response (a b tilt singleEntropy edgeUnit : ℝ)
    (ab : a * b = 1 / 5) :
    let mismatch := (a*b + b*a)*tilt
    singleEntropy * tilt = 5/2 * singleEntropy * mismatch ∧
    (2*singleEntropy-edgeUnit)*tilt =
      5/2 * (2*singleEntropy-edgeUnit)*mismatch := by
  dsimp
  rw [mul_comm b a, ab]
  constructor <;> ring

#print axioms counted_split
#print axioms counted_premises
#print axioms counted_first_law
#print axioms return_response

end Janus.Turns
