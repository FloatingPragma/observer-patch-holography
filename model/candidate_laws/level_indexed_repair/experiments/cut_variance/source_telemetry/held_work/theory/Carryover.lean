import ObserverPatchHolography.PayRule.Settlement

/-! A two-stage held receiver comparison. Gate receipts are counts of selected
outgoing doors of forwarders. A gate remains held through both placements.
Intermediate readings can distinguish placements with the same combined grants. -/

namespace OPH.HeldCarryover

open OPH.PayRule OPH.PayRule.Network

variable {V : Type*}

/-- The gate goes on either before both placements or after both, with the same
network throughout their clearance. The common part funds fixed sites. Each
switch selects a contribution to the funding at every site. -/
theorem diagonal_cross_same [DecidableEq V] (N : Network V) (s : State V)
    (diag cross : List (Action V)) (common a₀ a₁ b₀ b₁ : V → ℕ)
    (hd : N.LegalWork s diag) (hc : N.LegalWork s cross)
    (sd : (N.work s diag).Settled) (sc : (N.work s cross).Settled)
    (gd : ∀ v, granted diag v = (common v + a₀ v + b₀ v) + (common v + a₁ v + b₁ v))
    (gc : ∀ v, granted cross v = (common v + a₁ v + b₀ v) + (common v + a₀ v + b₁ v)) :
    N.work s diag = N.work s cross := by
  apply N.work_final_eq hd hc _ sd sc
  funext v
  rw [gd, gc]
  omega

/-- A gate separates its incoming tickets by issuer and door. A set of ports may
name one gate, both gates or the entire boundary. -/
def tickets (ports : Finset (V × Fin 3)) (s : State V) : ℤ :=
  ∑ p ∈ ports, (s.sent p.1 p.2 : ℤ)

/-- Reset contrast, computed from four fresh runs. The right side compares the
same second placement fresh and after a first placement, with the gate still
mounted. The only inter-arm hypothesis is the combined terminal count equality. -/
theorem reset_contrast_eq_carry (ports : Finset (V × Fin 3))
    (s first00 first10 fresh11 fresh01 endDiag endCross : State V)
    (balance : tickets ports endDiag = tickets ports endCross) :
    ((tickets ports first00 - tickets ports s) + (tickets ports fresh11 - tickets ports s)) -
      ((tickets ports first10 - tickets ports s) + (tickets ports fresh01 - tickets ports s)) =
    ((tickets ports fresh11 - tickets ports s) - (tickets ports endDiag - tickets ports first00)) -
      ((tickets ports fresh01 - tickets ports s) - (tickets ports endCross - tickets ports first10)) := by
  omega

end OPH.HeldCarryover
