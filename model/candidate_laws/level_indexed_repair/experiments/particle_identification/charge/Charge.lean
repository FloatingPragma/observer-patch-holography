import Mathlib.Data.Finset.Max
import Mathlib.Data.Real.Basic
import Mathlib.Logic.Relation
import Mathlib.Tactic.Linarith

namespace RepairCharge

/- Three physical doors can have coincident targets at a collector. Its
   contribution to the harmonic equation is counted with this multiplicity. -/
def Edge {V : Type*} (sink : V) (dst : V → Fin 3 → V) (u v : V) : Prop :=
  u ≠ sink ∧ ∃ k, dst u k = v

private theorem boundary_max {V : Type*} [Fintype V] (sink : V)
    (dst : V → Fin 3 → V)
    (reaches : ∀ v, Relation.ReflTransGen (Edge sink dst) v sink)
    (q : V → ℝ)
    (harm : ∀ u, u ≠ sink → 3 * q u = q (dst u 0) + q (dst u 1) + q (dst u 2)) :
    ∀ u, q u ≤ q sink := by
  classical
  obtain ⟨m, _, hm⟩ := Finset.univ.exists_max_image q ⟨sink, Finset.mem_univ _⟩
  have bound (v : V) : q v ≤ q m := hm v (Finset.mem_univ _)
  have propagate {u v : V} (e : Edge sink dst u v) (atMax : q u = q m) :
      q v = q m := by
    obtain ⟨notSink, k, rfl⟩ := e
    have h := harm u notSink
    have h₀ := bound (dst u 0)
    have h₁ := bound (dst u 1)
    have h₂ := bound (dst u 2)
    have hk : k = 0 ∨ k = 1 ∨ k = 2 :=
      (by decide : ∀ j : Fin 3, j = 0 ∨ j = 1 ∨ j = 2) k
    rcases hk with hk | hk | hk <;> rw [hk] <;> linarith
  have carry {v : V} (path : Relation.ReflTransGen (Edge sink dst) m v) :
      q v = q m := by
    induction path with
    | refl => rfl
    | tail _ e ih => exact propagate e ih
  intro u
  rw [carry (reaches m)]
  exact bound u

/-- On a finite trivalent chart where every working vertex can reach the
    common collector, the only real harmonic weights are constant. -/
theorem real_charge_uniform {V : Type*} [Fintype V] (sink : V)
    (dst : V → Fin 3 → V)
    (reaches : ∀ v, Relation.ReflTransGen (Edge sink dst) v sink)
    (q : V → ℝ)
    (harm : ∀ u, u ≠ sink → 3 * q u = q (dst u 0) + q (dst u 1) + q (dst u 2)) :
    ∀ u, q u = q sink := by
  have lower := boundary_max sink dst reaches (fun u => -q u) (by
    intro u hu
    dsimp
    linarith [harm u hu])
  intro u
  exact le_antisymm (boundary_max sink dst reaches q harm u) (neg_le_neg_iff.mp (lower u))

end RepairCharge
