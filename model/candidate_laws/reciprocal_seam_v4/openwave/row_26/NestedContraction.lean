import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Fixed-radius contraction from matched proper-volume shells.
The comparison of the same regions, budgets, chart and independent lower
area bound on the final radial interval are hypotheses of the experiment. -/

namespace ReciprocalSeam.NestedContraction

/-- Invert the radius bound at the reference radius. The area floor is
used only once the order of the two matched-volume radii has been proved. -/
theorem volume_lower (V₀ V₁ : ℝ → ℝ) (r₀ r₁ gap Amin : ℝ)
    (matched : V₀ r₀ = V₁ r₁) (area : 0 < Amin)
    (floor : r₀ ≤ r₁ → Amin * (r₁ - r₀) ≤ V₁ r₁ - V₁ r₀)
    (surplus : 0 < gap) (radius : gap ≤ r₁ - r₀) :
    0 < Amin * gap ∧ Amin * gap ≤ V₀ r₀ - V₁ r₀ := by
  refine ⟨mul_pos area surplus, ?_⟩
  rw [matched]
  exact (mul_le_mul_of_nonneg_left radius area.le).trans
    (floor (sub_nonneg.mp (surplus.le.trans radius)))

/-- Standalone continuation of OPH.EinsteinBranch.NestedVolumes.radius_lower
(Lean/ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean).
Here w is the common proper-volume increment and ε bounds the combined
chart and clock shortfall. Recheck the finite shell algebra locally. -/
theorem shell_contraction {ι : Type*} [Fintype ι]
    (w a b s e budget : ι → ℝ) (η r₀ r₁ c ε : ℝ) (hη : 0 < η)
    (ha : ∀ i, 0 < a i) (hb : ∀ i, 0 < b i) (hw : ∀ i, 0 < w i)
    (he : ∀ i, e i ≤ budget i) (hc : -ε ≤ c)
    (hbalance : ∀ i, s i + η * (b i - a i) = e i)
    (hchart : r₁ - r₀ = c + ∑ i, (w i / b i - w i / a i))
    (V₀ V₁ : ℝ → ℝ) (Amin : ℝ) (matched : V₀ r₀ = V₁ r₁) (area : 0 < Amin)
    (floor : r₀ ≤ r₁ → Amin * (r₁ - r₀) ≤ V₁ r₁ - V₁ r₀)
    (clear : ε < ∑ i, w i * (s i - budget i) / (η * a i * b i)) :
    let gap := -ε + ∑ i, w i * (s i - budget i) / (η * a i * b i)
    0 < Amin * gap ∧ Amin * gap ≤ V₀ r₀ - V₁ r₀ := by
  apply volume_lower V₀ V₁ r₀ r₁ _ Amin matched area floor
  · linarith only [clear]
  rw [hchart]
  apply add_le_add hc
  refine Finset.sum_le_sum fun i _ => ?_
  calc
    _ ≤ w i * (s i - e i) / (η * a i * b i) :=
      div_le_div_of_nonneg_right
        (mul_le_mul_of_nonneg_left (sub_le_sub_left (he i) _) (hw i).le)
        (mul_pos (mul_pos hη (ha i)) (hb i)).le
    _ = _ := by
      rw [← hbalance i]
      field_simp [ne_of_gt hη, ne_of_gt (ha i), ne_of_gt (hb i)]
      ring

assert_no_sorry volume_lower
assert_no_sorry shell_contraction
#print axioms shell_contraction

end ReciprocalSeam.NestedContraction
