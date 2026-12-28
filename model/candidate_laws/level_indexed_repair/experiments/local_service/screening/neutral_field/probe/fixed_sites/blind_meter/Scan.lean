import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Ring.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Ring

/-! Charge readout on two cleared cuts. Receipts are counted at working
endpoints. A payment to a collector contributes zero destination weight.
The local identities below are obtained by summing stock changes and
ready-door jumps on the actual firings. The probe-only decoder reads the
endpoint offsets on either side, without opening the hidden traffic. -/

namespace OPH.ProbeScan

variable {V : Type*} [Fintype V]

/-- The sum of local phase changes is the net externally funded inventory
in an additive calibration valued in a commutative ring. Equal initial and final working stocks give the
local stock identity. Bilateral tickets give the weighted delivery identity. -/
theorem read_inventory {R : Type*} [CommRing R] (q grant debit credit toPayees before after : V → R)
    (stock : ∀ u, debit u = credit u + grant u)
    (hand : ∀ u, after u - before u = debit u * q u - toPayees u)
    (delivery : (∑ u, toPayees u) = ∑ u, credit u * q u) :
    (∑ u, (after u - before u)) = ∑ u, grant u * q u := by
  calc
    _ = ∑ u, ((credit u + grant u) * q u - toPayees u) := by
      simp only [hand, stock]
    _ = ((∑ u, credit u * q u) + ∑ u, grant u * q u) - ∑ u, toPayees u := by
      simp only [add_mul, Finset.sum_sub_distrib, Finset.sum_add_distrib]
    _ = _ := by rw [delivery]; abel

/-- Each full group of three issues at a site pays each one of its sides.
At a working recipient every arriving surplus is paid before the probe
clears. A train of 3^d probes at the start therefore makes the last site
of any d-contact working path issue at least once, for any starting hands. -/
theorem coverage (d : Nat) (count : Nat → Nat)
    (origin : 3^d ≤ count 0)
    (along : ∀ i, i < d → count i ≤ 3 * count (i+1) + 2) :
    1 ≤ count d := by
  induction d generalizing count with
  | zero => simpa using origin
  | succ d ih =>
    have step : count 0 ≤ 3 * count 1 + 2 := along 0 (Nat.zero_lt_succ d)
    have start : 3 * 3^d ≤ count 0 := by simpa [Nat.pow_succ, Nat.mul_comm] using origin
    have next : 3^d ≤ count 1 := by omega
    exact ih (fun i => count (i+1)) next
      (fun i hi => along (i+1) (Nat.succ_lt_succ hi))

/-- Either sign of a unit in the combined binary and ternary readout
cannot be the sum of two equal product readings with zero remainder. -/
theorem signed_unit_no_equal_products :
    ∀ r : ZMod 6, r + r ≠ 1 ∧ r + r ≠ -1 := by decide

/-- A two-unit input does admit two equal outputs as an inventory equation. -/
theorem even_control : (1 : ZMod 6) + 1 = 2 := by decide

end OPH.ProbeScan
