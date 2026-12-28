import Lean.Elab.Tactic.Omega

/-!
One working observer, immediately before its next above-quota issue.
All counters start on the common settled opening cut. By Corollary 5.3,
across all stations, tickets in flight and the collector there is at most
one outstanding unit of comparison current.
-/
namespace LevelIndexedRepair.CollectiveCurrent

/-- Local solvency exhausts both ordinary inputs at a marked departure.
`priorExtraIssues` counts earlier marked debits at the payer. The one-unit
bound applies to extra admissions plus marked receipts less those debits.
The last two equalities compare the credit and the version of this debit
with the same debit after the entire reference has first cleared. -/
theorem markedDeparture (ordinaryGrants ordinaryReceipts admitted received
    extraAdmissions markedReceipts priorExtraIssues paid : Nat)
    (hgrants : admitted ≤ ordinaryGrants) (hincoming : received ≤ ordinaryReceipts)
    (hpaid : paid = ordinaryGrants + ordinaryReceipts + priorExtraIssues)
    (hone : extraAdmissions + markedReceipts ≤ priorExtraIssues + 1)
    (hsolvent : paid + 1 ≤ admitted + received + extraAdmissions + markedReceipts) :
    admitted = ordinaryGrants ∧ received = ordinaryReceipts ∧
    extraAdmissions + markedReceipts = priorExtraIssues + 1 ∧
    received + markedReceipts = ordinaryReceipts + markedReceipts ∧
    paid + 1 + received + markedReceipts =
      ordinaryGrants + ordinaryReceipts + priorExtraIssues + 1 +
      ordinaryReceipts + markedReceipts := by omega

end LevelIndexedRepair.CollectiveCurrent
