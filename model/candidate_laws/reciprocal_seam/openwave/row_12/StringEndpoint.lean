import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.Group.Pi.Basic
import Mathlib.Logic.Relation
import Mathlib.Tactic.Abel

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

/-- A calibrated starting matter record and a measured change on a closed
perimeter determine the final matter record when the other enclosed owners
retain their total charge. They can exchange material with each other.
The seam meter can report changes from its own reference. -/
theorem charge_from_reference (start finish : E → V) (change : E → A)
    (before after : V → A)
    (balance : ∀ v, localTurn start finish change v = after v - before v)
    (region : Finset V) (home : V) (inside : home ∈ region)
    (spectators : ∑ v ∈ region.erase home, (after v - before v) = 0) :
    after home = before home + rim start finish change region := by
  rw [enclosing_turn start finish change (fun v => after v - before v) balance,
    ← Finset.sum_erase_add region (fun v => after v - before v) inside,
    spectators, zero_add]
  abel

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

/-- The orientation convention makes an owner's sum additive in seam readings. -/
def ownerMeter (start finish : E → V) (v : V) : (E → A) →+ A where
  toFun turn := localTurn start finish turn v
  map_zero' := by simp [localTurn]
  map_add' x y := by
    simp only [localTurn, Pi.add_apply, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro e _
    by_cases a : start e = v <;> by_cases b : finish e = v <;> simp [a, b]
    abel

/-- Changing units or taking the fractional phase commutes with the owner readout. -/
theorem map_localTurn {B : Type*} [AddCommGroup B] (decode : A →+ B)
    (start finish : E → V) (turn : E → A) (v : V) :
    decode (localTurn start finish turn v) =
      localTurn start finish (fun e => decode (turn e)) v := by
  unfold localTurn
  rw [map_sum]
  apply Finset.sum_congr rfl
  intro e _
  rw [map_sub]
  split_ifs <;> simp

/-- A face has integer oriented incidence on its seams. At each owner its
incidences sum to zero. Every simultaneous collection of face kicks preserves
the owner's charge record, for any measured kick magnitudes at any step. -/
theorem owner_records_persist {F : Type*} [Fintype F]
    (start finish : E → V) (face : F → E → ℤ)
    (closed : ∀ f v, localTurn start finish (face f) v = 0)
    (turn : ℕ → E → A) (kick : ℕ → F → ℤ →+ A)
    (step : ∀ n, turn (n + 1) = turn n + ∑ f, fun e => kick n f (face f e))
    (charge : V → A) (initial : ∀ v, localTurn start finish (turn 0) v = charge v) :
    ∀ n v, localTurn start finish (turn n) v = charge v := by
  intro n
  induction n with
  | zero => exact initial
  | succ n previous =>
    intro v
    change ownerMeter start finish v (turn (n + 1)) = charge v
    rw [step, map_add, map_sum]
    change localTurn start finish (turn n) v +
      ∑ f, localTurn start finish (fun e => kick n f (face f e)) v = charge v
    simp_rw [← map_localTurn, closed, map_zero]
    simpa using previous v

/-- An observer can certify the same endpoint pair and fractional turn at
every time. Each time can have its own route of nonzero seam phases. The
fractional readings of all other owners vanish; their lifted charges may be
whole units. The same statement applies to a calibrated difference between
two preparations if its initial balance and update hypotheses hold. -/
theorem endpoint_records_persist {B F : Type*} [AddCommGroup B] [Fintype F] [Fintype V]
    (decode : A →+ B) (start finish : E → V) (face : F → E → ℤ)
    (closed : ∀ f v, localTurn start finish (face f) v = 0)
    (turn : ℕ → E → A) (kick : ℕ → F → ℤ →+ A)
    (step : ∀ n, turn (n + 1) = turn n + ∑ f, fun e => kick n f (face f e))
    (charge : V → A) (initial : ∀ v, localTurn start finish (turn 0) v = charge v)
    (source partner : V) (different : source ≠ partner) (charged : decode (charge source) ≠ 0)
    (no_others : ∀ v, v ≠ source → v ≠ partner → decode (charge v) = 0) :
    ∀ n,
      (∀ region : Finset V, source ∈ region → partner ∉ region →
        decode (rim start finish (turn n) region) = decode (charge source)) ∧
      Relation.TransGen (linked start finish (fun e => decode (turn n e))) source partner := by
  intro n
  have balance := owner_records_persist start finish face closed turn kick step charge initial n
  have decoded (v : V) : localTurn start finish (fun e => decode (turn n e)) v =
      decode (charge v) := by rw [← map_localTurn, balance]
  have reachable := endpoints_connected start finish _ _ decoded source partner charged no_others
  refine ⟨?_, (Relation.reflTransGen_iff_eq_or_transGen.mp reachable).resolve_left different.symm⟩
  intro region inside outside
  rw [map_rim]
  apply isolated_endpoint start finish _ _ decoded region source inside
  intro v present other
  exact no_others v other (fun eq => outside (eq ▸ present))

end ReciprocalSeam.StringEndpoint
