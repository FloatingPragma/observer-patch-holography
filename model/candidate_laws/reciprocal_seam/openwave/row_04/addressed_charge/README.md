# Row 04 · Why the charge reading at an address needs no rule of its own

**The charge that an owner reads at its address is fixed by the flux readings of its seams.** A completed primary service that enables no strict descent returns the record its two owners compare: their loads and the oriented flux of their seam. Continuity of the electric seams then returns each owner's charge. The persistence of the charged single therefore uses no separate rule that protects a charge reading. [Lean proof](GaussAddress.lean) · [Exhaustive check](check.py) · [Receipt](result.json) · [Complete local state](../full_local_state/README.md)

## The premises and their sources

| Premise | Source | What it supplies |
| --- | --- | --- |
| Strict descent of the squared load | [Counting realization of 28 October 2026, item (iv)](https://github.com/FloatingPragma/observer-patch-holography/blob/fed8e95b9137d1640f46645c26983c48590165fd/paper/screen_microphysics_and_observer_synchronization.tex#L278-L303) | A repair needs a load gap of two. |
| Identity when nothing is enabled | [Local quotient repair of 26 November 2026](https://github.com/FloatingPragma/observer-patch-holography/blob/2ed8644d60066b3a819c6731988959bf86075345/paper/reality_as_consensus_protocol.tex#L563-L605) | A completed local repair with no enabled transaction returns the same state of the physical quotient. |
| The quotient holds the overlap data | [Same paper, repair on overlap-invariant data](https://github.com/FloatingPragma/observer-patch-holography/blob/2ed8644d60066b3a819c6731988959bf86075345/paper/reality_as_consensus_protocol.tex#L1723-L1724) and [hidden transformations preserve overlap data](https://github.com/FloatingPragma/observer-patch-holography/blob/2ed8644d60066b3a819c6731988959bf86075345/paper/reality_as_consensus_protocol.tex#L2265-L2267) | A transformation that changes what two overlapping observers compare hides no implementation. It changes the state. |
| The seam flux is overlap data | [Specification, electric seams](../../../SPEC.md#electric-seams) | Two observers overlap when a seam connects them. Both read its oriented flux, with opposite signs. |
| Continuity | [Specification, electric seams](../../../SPEC.md#electric-seams) and the [finite conservation proof](../../row_01/seam_field/SeamField.lean) | At every owner the outward flux sum less the charge is the same before and after every registered operation. This is what lets a [closed cut read the charge inside](../../row_01/closed_cut/NATIVE_READOUT.md). |
| Disjoint supports | [Specification, material repair](../../../SPEC.md#material-repair-and-booked-measurements) | A service on one seam writes that seam and its two stocks. |

No premise protects a charge reading at an address. Continuity names the charge: its residual is the outward flux sum less the charge.

## Statement and proof

Let an owner read load one, and let a completed primary service act on one of its seams.

**Statement.** The owner's load reading and charge reading are the same after the service.

1. A strict descent needs loads zero and two at the two ends (`descent_iff`). One end reads load one, so no transaction is enabled.
2. With nothing enabled the service returns the same state of the physical quotient. The loads of both owners and the oriented flux of their seam are overlap data, so each is unchanged.
3. The service writes no other seam. The owner's outward flux sum is therefore unchanged.
4. By continuity the outward flux sum less the charge is unchanged. The charge reading is unchanged (`charge_fixed_by_flux`, `single_keeps_load_and_charge`).

By induction over the owner's completed receipts, an owner that reads load one and charge −e reads both after every finite sequence of services on its seams, services elsewhere and source-free field steps (`charged_at_each_receipt`). A field step writes no stock and keeps the outward flux sum of every owner. The joint reading of load one and charge −e names one stock line, so the [rank-one argument](../full_local_state/README.md) gives the complete local state.

**The exchange that the argument excludes.** An exchange of a charged and a neutral single keeps both loads, the total charge and the squared-load score. Booked with its current, it changes the flux reading of its seam by one whole unit (`exchange_changes_flux`), so it is no identity on the compared record. With the flux left unwritten, it breaks continuity at both owners. In neither form is it a quiet service.

The Lean file imports the standard library alone and compiles without warnings. Its theorems depend on the axioms `propext` and `Quot.sound`.

## Exhaustive check on the registered comparisons

The check runs the registered electric comparisons on all 49 ordered stock pairs and three incoming flux words.

| Reading | Count |
| --- | ---: |
| Terms of the completed service and the booked exchange that obey continuity at both owners | 312 of 312 |
| Inputs without a strict descent; each returns one term with loads, flux and stocks unchanged | 47 |
| Rewrites of those inputs that keep both loads and the total charge | 205 |
| Of these, flux reading unchanged and both charge readings unchanged | 167 |
| Of these, flux reading changed and a charge reading changed | 38 |
| Rewrites that change one of the two without the other | 0 |
| Rewrites with the charged single and the flux unchanged; in each the single keeps its stock line | 25 |
| Full exchanges of those inputs that change a load or charge reading at an address | 34 |
| Of these, a compared load changes | 20 |
| Of these, both loads stay and a charge changes; each changes the flux when booked and breaks continuity when unwritten | 14 |

The 34 exchanges are those of the [quiet selector](../QUIET_SELECTOR.md).

## What this decides

- **What holds.** The charge reading at the address of a load-one owner follows from the compared record and continuity. The compared record is unchanged because nothing is enabled at load one: the theorem `single_keeps_load_and_charge` takes that as its hypothesis, so the load half of its conclusion is a component of the hypothesis and the charge half follows from continuity. The open line of the choice ledger moves from the addressed charge to the flux of the seam and continuity.
- **What fits.** The electric seams answer to the closed-cut readings of charge. Every electric rule under which a closed cut reads the charge inside has continuity and a flux that the observers on the cut read.
- **Not yet shown.** An origin of the quiet branch outside the law. The [independent audit of 10 December 2026](../../AUDIT_20261210.md#follow-up-audit-of-row-04) reads "identity when nothing is enabled" as a definition of the cited paper, independent in date and a declaration in kind. The persistence rests on that identity for loads and flux together with continuity. Continuity alone does not give it: a booked exchange obeys continuity and moves the charge. The electric seams entered the specification on 3 December 2026 in a commit that also carries files of this row. In the exhaustive check, the count of rewrites that change flux and charge together and the continuity break of an unwritten exchange are arithmetic identities of the charge table and test nothing of the law.
- **What would show it.** The audit of the exact version that is filed.

## Replay

From the repository root:

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.addressed_charge.check --verify
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_04/addressed_charge/test_addressed_charge.py
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/addressed_charge/GaussAddress.lean)
```
