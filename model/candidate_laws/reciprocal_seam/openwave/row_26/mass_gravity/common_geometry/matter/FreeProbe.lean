import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Readings on a two-owner guide. A vanishing mixed load makes the two
independently occupied sectors additive. -/
namespace OPH.ReciprocalSeam.FreeProbe

/-- Four diagonal readings admit separate source and probe offsets precisely
when their mixed difference vanishes. -/
theorem additive_iff (a b c d : ℝ) :
    a-b-c+d = 0 ↔ ∃ s₀ s₁ p₀ p₁ : ℝ,
      a = s₀+p₀ ∧ b = s₀+p₁ ∧ c = s₁+p₀ ∧ d = s₁+p₁ := by
  constructor
  · intro h
    exact ⟨a,c,0,b-a,by ring,by ring,by ring,by linarith⟩
  · rintro ⟨s₀,s₁,p₀,p₁,ha,hb,hc,hd⟩
    linarith

/-- On an additive joint source/guide Hamiltonian, each product eigenmode
has the sum of the component energies. Thus any source phase drops out of
the guide's transition probabilities after the source is traced out. -/
theorem product_energy {S P : Type*} [Fintype S] [Fintype P]
    (hs : S → S → ℝ) (hp : P → P → ℝ) (u : S → ℝ) (v : P → ℝ)
    (es ep : ℝ) (su : ∀ i, ∑ j, hs i j*u j = es*u i)
    (pv : ∀ k, ∑ l, hp k l*v l = ep*v k) (i : S) (k : P) :
    (∑ j, hs i j*u j*v k) + (∑ l, u i*(hp k l*v l)) =
      (es+ep)*(u i*v k) := by
  rw [← Finset.sum_mul, ← Finset.mul_sum, su, pv]
  ring

end OPH.ReciprocalSeam.FreeProbe
