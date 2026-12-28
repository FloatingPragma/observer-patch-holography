import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators

/-!
Finite pair-response identity for a three-source preparation with one particle
per mutually orthogonal source subspace. The retained pair effect may include
unresolved detector bins, loss and the bosonic or fermionic exchange term.
Representing a factorial coincidence by a sum of spectator-independent pair
effects is the physical hypothesis. The algebra allows arbitrary mixed,
correlated source states and arbitrary finite internal source spaces.
-/

namespace LevelIndexedRepair.PairResponse

open scoped BigOperators

/-- Trace pairing of a density matrix and an effect. Normalization is optional. -/
noncomputable def response {X : Type*} [Fintype X] (ρ E : X → X → ℂ) : ℂ :=
  ∑ i, ∑ j, ρ i j * E j i

/-- The pair density obtained by tracing its spectator in the source basis. -/
noncomputable def marginal {P S : Type*} [Fintype S]
    (ρ : P × S → P × S → ℂ) (i j : P) : ℂ :=
  ∑ s, ρ (i, s) (j, s)

/-- Apply the pair detector and the identity on its spectator. All four
indices are present; orthogonal spectator values suppress off-diagonal terms. -/
noncomputable def withSpectator {P S : Type*} [Fintype P] [Fintype S] [DecidableEq S]
    (ρ : P × S → P × S → ℂ) (E : P → P → ℂ) : ℂ :=
  ∑ i, ∑ j, ∑ s, ∑ t, if t = s then ρ (i, s) (j, t) * E j i else 0

theorem trace_spectator {P S : Type*} [Fintype P] [Fintype S] [DecidableEq S]
    (ρ : P × S → P × S → ℂ) (E : P → P → ℂ) :
    withSpectator ρ E = response (marginal ρ) E := by
  simp [withSpectator, response, marginal, Finset.sum_mul]

/-- The three summands are the source pairs 12, 13 and 23. Each basis regroups
the same three-source density into a pair and its remaining spectator. The
two-source controls need only agree with the corresponding reduced densities.
The result applies separately to each common stationary apparatus setting. -/
theorem coincidence_three_sources
    {X : Type*} (P S : Fin 3 → Type*) [∀ k, Fintype (P k)] [∀ k, Fintype (S k)]
    [∀ k, DecidableEq (S k)] (basis : ∀ k, P k × S k ≃ X) (ρ : X → X → ℂ)
    (E control : ∀ k, P k → P k → ℂ)
    (consistent : ∀ k, marginal (fun x y => ρ (basis k x) (basis k y)) = control k) :
    (∑ k, withSpectator (fun x y => ρ (basis k x) (basis k y)) (E k)) =
      ∑ k, response (control k) (E k) := by
  apply Finset.sum_congr rfl
  intro k _
  rw [trace_spectator, consistent]

end LevelIndexedRepair.PairResponse
