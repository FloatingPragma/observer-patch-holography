import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Logic.Relation

/-! A sufficient observer interface for a fractional winding. Vertices are
observer patches. An oriented edge carries a signed shared seam reading.
An additive group accommodates exact lifted electric flux, phase modulo a
turn, and redistributions by rational face steps. The calibrated matter
reading at each patch supplies the local balance hypothesis. -/

open scoped BigOperators
namespace ReciprocalSeam.StringEndpoint

variable {V E A : Type*} [DecidableEq V] [Fintype E] [AddCommGroup A]

/-- The signed turn on the perimeter. Interior seam copies cancel. -/
def rim (start finish : E → V) (turn : E → A) (region : Finset V) : A :=
  ∑ e, ((if start e ∈ region then turn e else 0) -
        (if finish e ∈ region then turn e else 0))

/-- The turn around one patch in the same seam convention. -/
def localTurn (start finish : E → V) (turn : E → A) (v : V) : A :=
  ∑ e, ((if start e = v then turn e else 0) -
        (if finish e = v then turn e else 0))

theorem enclosing_turn (start finish : E → V) (turn : E → A)
    (charge : V → A) (balance : ∀ v, localTurn start finish turn v = charge v)
    (region : Finset V) :
    rim start finish turn region = ∑ v ∈ region, charge v := by
  symm
  simp_rw [← balance, localTurn]
  rw [Finset.sum_comm]
  unfold rim
  apply Finset.sum_congr rfl
  intro e _
  simp [Finset.sum_sub_distrib, Finset.sum_ite_eq]

/-- Expressing a seam in calibrated turns, or reducing turns modulo one,
commutes with taking the enclosing reading. -/
theorem map_rim {B : Type*} [AddCommGroup B] (decode : A →+ B)
    (start finish : E → V) (turn : E → A) (region : Finset V) :
    decode (rim start finish turn region) =
      rim start finish (fun e => decode (turn e)) region := by
  unfold rim
  rw [map_sum]
  apply Finset.sum_congr rfl
  intro e _
  rw [map_sub]
  split_ifs <;> simp

/-- Deformations of an enclosure preserve its reading whenever the source
stays inside and all its other patches have zero charge. -/
theorem isolated_endpoint (start finish : E → V) (turn : E → A)
    (charge : V → A) (balance : ∀ v, localTurn start finish turn v = charge v)
    (region : Finset V) (source : V) (inside : source ∈ region)
    (neutral : ∀ v ∈ region, v ≠ source → charge v = 0) :
    rim start finish turn region = charge source := by
  rw [enclosing_turn start finish turn charge balance]
  exact Finset.sum_eq_single source (fun v hv hne => neutral v hv hne)
    (fun absent => (absent inside).elim)

/-- A nonzero seam can be traversed in either orientation. -/
def linked (start finish : E → V) (turn : E → A) (u v : V) : Prop :=
  ∃ e, turn e ≠ 0 ∧ ((start e = u ∧ finish e = v) ∨ (start e = v ∧ finish e = u))

/-- On a closed finite set of patches with two possible endpoints, nonzero
charge at the source forces a connected route of nonzero comparisons
to the partner. Face circulation can change the support of the connecting route. -/
theorem endpoints_connected [Fintype V] (start finish : E → V) (turn : E → A)
    (charge : V → A) (balance : ∀ v, localTurn start finish turn v = charge v)
    (source partner : V) (charged : charge source ≠ 0)
    (no_others : ∀ v, v ≠ source → v ≠ partner → charge v = 0) :
    Relation.ReflTransGen (linked start finish turn) source partner := by
  classical
  let reachable := Relation.ReflTransGen (linked start finish turn) source
  let component : Finset V := Finset.univ.filter reachable
  have mem (v : V) : v ∈ component ↔ reachable v := by simp [component]
  by_contra disconnected
  have source_mem : source ∈ component := (mem _).mpr Relation.ReflTransGen.refl
  have enclosed := isolated_endpoint start finish turn charge balance component source
    source_mem (fun v hv hne => no_others v hne (fun eq => disconnected (eq ▸ (mem v).mp hv)))
  have closed_rim : rim start finish turn component = 0 := by
    unfold rim
    apply Finset.sum_eq_zero
    intro e _
    by_cases zero : turn e = 0
    · simp [zero]
    have same : start e ∈ component ↔ finish e ∈ component := by
      rw [mem, mem]
      exact ⟨fun h => h.tail ⟨e, zero, Or.inl ⟨rfl, rfl⟩⟩,
             fun h => h.tail ⟨e, zero, Or.inr ⟨rfl, rfl⟩⟩⟩
    rw [if_congr same rfl rfl, sub_self]
  exact charged (enclosed.symm.trans closed_rim)

end ReciprocalSeam.StringEndpoint
