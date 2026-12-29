import Std

/-! A single undriven mobile unit cannot repeat a closed directed payment word
twice on an ordinary three-door chart whose working sites all reach a collector. -/

namespace ReturnClock

/-- A finite directed route from a working site to an absorbing door. -/
inductive ReachesCollector {V : Type} (door : V → Nat → Option V) : V → Prop
  | exit {u k} : k < 3 → door u k = none → ReachesCollector door u
  | step {u v k} : k < 3 → door u k = some v →
      ReachesCollector door v → ReachesCollector door u

private theorem cannotClose {V : Type} {door : V → Nat → Option V} {visited : V → Prop}
    (closed : ∀ u, visited u → ∀ k, k < 3 → ∃ v, door u k = some v ∧ visited v)
    {u : V} (route : ReachesCollector door u) : ¬ visited u := by
  induction route with
  | exit hk h =>
    intro hu
    obtain ⟨_, hv, _⟩ := closed _ hu _ hk
    simp [h] at hv
  | step hk h _ ih =>
    intro hu
    obtain ⟨_, hv, hvisit⟩ := closed _ hu _ hk
    rw [h] at hv
    exact ih ((Option.some.inj hv).symm ▸ hvisit)

/-- `seen` and `count` specify the donors and issue multiplicities on lap one.
Every one of their issues lands in the lap. An exact second directed lap must
use the same first door again at every one of these donors. -/
theorem noRepeatedClosedLap {V : Type} {door : V → Nat → Option V}
    (seen : V → Prop) (first count : V → Nat) {start : V}
    (starts : seen start) (drain : ReachesCollector door start)
    (positive : ∀ u, seen u → 0 < count u)
    (within : ∀ u, seen u → ∀ i, i < count u →
      ∃ v, door u ((first u + i) % 3) = some v ∧ seen v) :
    ¬ ∀ u, seen u → (first u + count u) % 3 = first u % 3 := by
  intro again
  apply cannotClose (visited := seen) _ drain starts
  intro u hu k hk
  have hp := positive u hu
  have ha := again u hu
  have three : 3 ≤ count u := by omega
  let i := (k + 3 - first u % 3) % 3
  have idx : i < count u := Nat.lt_of_lt_of_le (Nat.mod_lt _ (by decide)) three
  have addr : (first u + i) % 3 = k := by dsimp [i]; omega
  simpa only [addr] using within u hu i idx

end ReturnClock
