import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailHistory

/-- In a calibrated family where two distinct events agree on at most
three directions, a spurious event cannot agree on every direction with
some member of a list of fewer than a third as many alternatives. -/
theorem recover {D E S : Type} (directions : Finset D) (events : Finset E)
    (read : D → E → S) (x : E)
    (many : events.card * 3 < directions.card)
    (sparse : ∀ y ∈ events, x ≠ y →
      ∀ a : Finset D, (∀ d ∈ a, d ∈ directions ∧ read d x = read d y) → a.card ≤ 3)
    (seen : ∀ d ∈ directions, ∃ y ∈ events, read d x = read d y) :
    x ∈ events := by
  classical
  by_contra hx
  let f := fun y => directions.filter (fun d => read d x = read d y)
  have small : ∀ y ∈ events, (f y).card ≤ 3 := by
    intro y hy
    apply sparse y hy (fun h => hx (h.symm ▸ hy))
    exact fun _ h => Finset.mem_filter.mp h
  have cover : directions ⊆ events.biUnion f := by
    intro d hd
    obtain ⟨y, hy, h⟩ := seen d hd
    exact Finset.mem_biUnion.mpr ⟨y, hy, Finset.mem_filter.mpr ⟨hd, h⟩⟩
  exact (not_le_of_gt many) ((Finset.card_le_card cover).trans
    (Finset.card_biUnion_le_card_mul events f 3 small))

/-- Even and odd combinations of a pair of opposite longitudinal phases. -/
theorem sides {K : Type} [CommRing K] (u v f g q : K)
    (even : f + f = u + v) (odd : q*g + q*g = v-u) :
    (f - q*g) + (f - q*g) = u + u ∧
    (f + q*g) + (f + q*g) = v + v := by
  constructor
  · calc
      _ = (f + f) - (q*g + q*g) := by ring
      _ = _ := by rw [even, odd]; ring
  · calc
      _ = (f + f) + (q*g + q*g) := by ring
      _ = _ := by rw [even, odd]; ring

/-- Reflection at radius r. The two exponentials of the observer's
own dates recover both the exponential at the event and its radius. -/
theorem radar (early late t r k c : ℝ) (ht : 0 < t) (hk : 0 < k) (hc : 0 < c)
    (send : early = t * (1 + k*r/c)) (recv : late = t * (1 - k*r/c)) :
    (early+late)/2 = t ∧ c/k * ((early-late)/(early+late)) = r := by
  have sum : early + late = 2*t := by rw [send, recv]; ring
  rw [sum]
  constructor
  · ring
  · rw [send, recv]
    field_simp
    ring

/-- The exponential of a finite return date must be positive. -/
theorem horizon (t r k c : ℝ) (ht : 0 < t) (hc : 0 < c) :
    0 < t * (1 - k*r/c) ↔ k*r < c := by
  rw [mul_pos_iff_of_pos_left ht, sub_pos, div_lt_iff₀ hc, one_mul]

assert_no_sorry recover
assert_no_sorry sides
assert_no_sorry radar
assert_no_sorry horizon

end ReciprocalSeamV4.RailHistory
