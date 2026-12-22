import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic

namespace OPH.MamenasVisser.CollectiveLink

open scoped BigOperators

/-- After the sharp transfer, take the partial trace over any travelling
spectators and over the independently prepared link's purification. Each joint
receiver/link entry is the product of its two marginal entries. The travelling
spectators can include an entangled partner. -/
theorem independent_link {X Y R S : Type*} [Fintype R] [Fintype S]
    (a : X → R → ℂ) (b : Y → S → ℂ) (i j : X) (k l : Y) :
    (∑ r, ∑ s, (a i r * b k s) * star (a j r * b l s)) =
      (∑ r, a i r * star (a j r)) * (∑ s, b k s * star (b l s)) := by
  simp only [star_mul]
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro r _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro s _
  ring

/-- For a normalized marked marginal and a tracial three-label vacancy,
the normalized diagonal Bell comparison of the product reads exactly 1/9. -/
theorem tracial_vacancy (ρ : Fin 3 → Fin 3 → ℂ)
    (normalized : ∑ i, ρ i i = 1) :
    (∑ i, ∑ j, ρ i j * (if i = j then 1 / 3 else 0)) / 3 = 1 / 9 := by
  simp only [mul_ite, mul_zero]
  have diag (i : Fin 3) :
      (∑ j, if i = j then ρ i j * (1 / 3 : ℂ) else 0) = ρ i i * (1 / 3) := by
    rw [Finset.sum_eq_single i]
    · simp
    · intro j _ h
      simp [Ne.symm h]
    · simp
  simp_rw [diag]
  rw [← Finset.sum_mul, normalized]
  norm_num

end OPH.MamenasVisser.CollectiveLink
