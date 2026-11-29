import Mathlib.Tactic

/-! Signed delivery as an observer-record function in the native ternary head.
    The two arguments are the actually written coin and old-load contrast. -/
namespace IntervalEcho.PortPhases

def delivery (coin : Fin 2) (contrast : ℤ) : ℤ :=
  (contrast + (1 - 2 * (coin.val : ℤ)) * (contrast % 2)) / 2

def leftAfter (a b : Fin 3) (coin : Fin 2) : ℤ :=
  ((a.val + b.val) / 2 + coin.val * ((a.val + b.val) % 2) : ℕ)

def rightAfter (a b : Fin 3) (coin : Fin 2) : ℤ :=
  ((a.val + b.val) / 2 + (1 - coin.val) * ((a.val + b.val) % 2) : ℕ)

theorem measuredDelivery (a b : Fin 3) (c : Fin 2) :
    let j := delivery c ((a.val : ℤ) - b.val)
    leftAfter a b c + j = a.val ∧ rightAfter a b c - j = b.val := by
  decide +revert

theorem reversal (c : Fin 2) (k : Fin 5) :
    let d := (k.val : ℤ) - 2
    delivery c d - delivery c (-d) = d := by
  decide +revert

end IntervalEcho.PortPhases

namespace IntervalEcho.ApertureCharge

/-- Every port read in a zero-inventory region agrees with its empty reference. -/
theorem zero_inventory_iff_empty {ι : Type*} [Fintype ι] (load : ι → ℕ) :
    ∑ i, load i = 0 ↔ ∀ i, load i = 0 := by
  constructor
  · intro h i
    have hi : load i ≤ ∑ j, load j :=
      Finset.single_le_sum (fun j _ => Nat.zero_le (load j)) (Finset.mem_univ i)
    omega
  · intro h
    simp [h]

/-- A local detector on nonnegative loads and fixed memory has the vacuum law
when the region has zero inventory. Its output can be a complete outcome law. -/
theorem zero_inventory_same_local_read {ι M O : Type*} [Fintype ι]
    (read : (ι → ℕ) → M → O) (load : ι → ℕ) (memory : M)
    (charge_zero : ∑ i, load i = 0) :
    read load memory = read (fun _ => 0) memory := by
  have same : load = fun _ => 0 := funext ((zero_inventory_iff_empty load).mp charge_zero)
  rw [same]

/-- Parent, remainder and apparatus charge reads give an exact daughter
balance on a conserving run. All three comparisons use the same event. -/
theorem daughter_neutral_of_balance
    {parent remainder apparatus parent' remainder' apparatus' daughter : ℤ}
    (conserved : parent + remainder + apparatus = parent' + remainder' + apparatus' + daughter)
    (parent_same : parent' = parent) (remainder_same : remainder' = remainder)
    (apparatus_same : apparatus' = apparatus) : daughter = 0 := by
  omega

/-- On one joined clock and pointer record, the balanced probe leaves the
aperture charge entirely in its other dimer. The independently read
upstream dimer must carry the opposite amount. -/
theorem open_receiver_charge_balance
    {initial parent other meter upstream receiver probe : ℤ}
    (total : initial = parent + other + meter + upstream + receiver + probe)
    (baseline : initial = parent + other + meter)
    (probe_balanced : probe = 0) :
    receiver = -upstream ∧ (receiver + probe = 0 ↔ upstream = 0) := by
  constructor <;> omega

end IntervalEcho.ApertureCharge

namespace IntervalEcho.NativeRegionalProbe

/-- Twice the diagonal contact energy extracted by the native refocusing word. -/
def twiceCost (a r : Fin 3) : ℤ :=
  16 * ((a.val : ℤ) - r.val)^2 + (if a = r then 0 else 1)

/-- Both probe alternatives on every ternary load.  Their relative cost reads
the signed material load. Their common host-subtracted cost is quadratic. -/
theorem contact_costs (a : Fin 3) :
    twiceCost a 2 - twiceCost a 0 = -65 * ((a.val : ℤ) - 1) ∧
    twiceCost a 2 + twiceCost a 0 - (twiceCost 1 2 + twiceCost 1 0) =
      31 * ((a.val : ℤ) - 1)^2 := by
  decide +revert

/-- The two probe arms see the integrated current.  The difference of their
regional cost differences before and after the opening is fixed by the
actual loads transported on that occurrence. -/
theorem regional_response {ι : Type*} [Fintype ι] (before after : ι → Fin 3) :
    (∑ i, (twiceCost (after i) 2 - twiceCost (after i) 0)) -
      (∑ i, (twiceCost (before i) 2 - twiceCost (before i) 0)) =
      -65 * ∑ i, ((after i).val - (before i).val : ℤ) := by
  simp_rw [(contact_costs _).1]
  rw [← Finset.sum_sub_distrib, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ring

end IntervalEcho.NativeRegionalProbe

namespace IntervalEcho.SourceParity

/-- A parity-preserving flight and parent read, followed by an odd absorber
and an even vacuum record, give zero amplitude on an even preparation.
The equalities are hypotheses on the actual instrument and its admitted stock. -/
theorem cold_vacuum_amplitude {E : Type*} [AddCommGroup E] [Module ℂ E]
    (parity flight absorb : E →ₗ[ℂ] E) (vacuum : E →ₗ[ℂ] ℂ) (cold : E)
    (cold_even : parity cold = cold)
    (preserved : ∀ x, parity (flight x) = flight (parity x))
    (odd : ∀ x, parity (absorb x) = -(absorb (parity x)))
    (even_read : ∀ x, vacuum (parity x) = vacuum x) :
    vacuum (absorb (flight cold)) = 0 := by
  have h := even_read (absorb (flight cold))
  rw [odd, preserved, cold_even, map_neg] at h
  linear_combination -(1/2 : ℂ) * h

end IntervalEcho.SourceParity

namespace IntervalEcho.NativeGuard

/-- For the two unequal binary rail words, two identical native rotations
with a charge phase between them have zero transfer. The two return phases
after the second charge phase coincide. -/
theorem guarded_link_echo {a b c r : ℂ}
    (calibrated : a = r * c) (det_one : a * c - b * b = 1) :
    a * a - r * b * b = r ∧
    b * (a - r * c) = 0 ∧
    r * r * c * c - r * b * b = r := by
  constructor
  · linear_combination a * calibrated + r * det_one
  constructor
  · rw [calibrated, sub_self, mul_zero]
  · linear_combination r * det_one - r * c * calibrated

/-- Complementing the two spins of each prepared dimer preserves the signed
neighbour comparison. A field applied before and after the complement yields
a spin-independent total phase. -/
theorem complement_echo (x y : Bool) (s : ℝ) :
    ((!x) != (!y)) = (x != y) ∧
    (if x then s else 0) + (if !x then s else 0) = s := by
  cases x <;> cases y <;> simp

end IntervalEcho.NativeGuard
