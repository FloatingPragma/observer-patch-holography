# What does B learn from a neighbour’s clock?

**Level-indexed repair v0.1 · 2a and 2b.** On a bounded Level 202 preparation, B used four credit marks from its neighbour U to predict **160 of 160** later detector answers. On the complete Level 5 comparison the same forecast got **112 of 160**. U’s rhythm survived there. B stopped seeing the predicted three-payer groups.

This gives an operational calibration between two local counts. It also identifies an earlier record that explains a striking apparent phase reversal. The [joint measurement proof](JOINT.md) rules out one proposed quantum clock without assuming how much time a receipt takes.

## The prediction made before the new runs

Use the [returning circuit](../CIRCUIT.md), all 32 openings, orientation 1. The [plan](PLAN.md) fixed increasing priority, reversing the original order within intakes. In one registration U and B exchange credit marks. In a matched replica C and B exchange them. No observer gets both streams at once. Each credit is one received payment. A report gives the highest credit B has learned from the other registered observer.

| Preparation | B | U | C |
|---|---:|---:|---:|
| Bounded 202 | 65155 | 65158 | 65266 |
| Complete Level 5 | 2043 | 2046 | 1576 |

B asks whether the last three operations ending on a specified receipt were receipts from **three different neighbours**. Call the answer positive if so. Number payments from U starting at k=0. B uses only the marks nₖ it sees on those receipts. The [forecast](read.py) is

    a = 1 − n₀/2
    fₖ = 3k + 2 − a − nₖ

Use the first four values, then repeat them in order. A one predicts a positive sign at B credit 3k+3, a zero predicts a negative sign. The opening mask, U’s private operations and elapsed durations are absent from this forecast.

For example, on opening 6 on the patch B sees **2, 5, 7, 10** at its own credits **2, 5, 8, 11**. That gives 0,0,1,1. Stop reading the marks. B predicts negative, negative, positive, positive, negative at credits 15,18,21,24,27. All five occur. On Level 5 with that opening, all five later signs are negative.

| Check on 32 new openings per level | Bounded 202 | Complete 5 |
|---|---:|---:|
| B’s mark equals U’s count at the matching dispatch | 288/288 | 288/288 |
| Mark decodes the corresponding opening bit, cycling through 8,1,2,4 | 288/288 | 288/288 |
| Sign forecast at 15 through 27 from **only the first four** | 160/160 | 112/160 |
| Sign agrees with the mark of that group through 18 | 192/192 | 192/192 |
| Sign agrees with the mark of that group at 21,24,27 | 96/96 | 48/96 |

On the patch each U payment comes one credit before the sign. By then B’s other entries can already constrain that answer. On Level 5 only 48 payments arrive strictly before their sign, and all 48 precede missed positive signs. The later forecast from the first four marks avoids this timing ambiguity. B could also extrapolate its first four signs on the patch. Comparing the marks matters because on Level 5 it separates the repeatable source reading from the lost detector response. The data do not localize the cause of that loss.

## A second answer at fixed earlier readings

For this comparison use C–B. On B’s own credit t read X from the triple ending there, Y from the triple three credits earlier and Z from the latest positive C mark. Z is positive for multiples of three, negative for remainder one. C’s own triple sign at its credit t agrees in all sampled cases. Equal indices label the comparison and impose no simultaneity.

On the eight adjacent-pair openings 3,6,9,12 with and without 16, (X,Y,Z) visits the eight sign triples at credit 9. Every three credits on bounded 202 it changes to (−Y,X,Z). All 48 successive comparisons pass per panel through credit 27, versus 32 on whole Level 5. Thus the X+ pool becomes X− after six credits while the Z probabilities stay half and half. A qubit describes those single-answer averages. [Keeping B’s joint answers](JOINT.md) changes the minimum dimension from two to eight when the description respects the same mixtures.

**Change one train position.** Pair each q without bit 4 with q+4. On each full 32-opening panel, all 16 pairs have identical (X,Y,Z) at 9, opposite X at 12 and identical X at 15. In eight pairs even B’s retained operations and C marks through credit 9 agree. In the original decreasing-priority patch, adding C’s entire retained word and received marks leaves those eight ties intact through B’s operation 18. The next receipt differs. B’s own credit-9 record alone permits at most **24 correct forecasts out of 32** for X at 12 under equal weights.

**One earlier payment resolves the ties.** U and B identify the first payment on their shared contact by ordinal. B receives it by credit 3. Let j count U’s own operations through that issue, starting at 1. U predicts X at 12 positive iff j is odd and X at 15 positive iff j≤2. Both answers agree in every one of the 128 prior trials and **64/64** fresh trials. In each new pair U’s credit at this first issue is unchanged. U’s earlier issue to another neighbour disappears and j falls by one. B receives no j field. This prediction requires a comparison of records.

For the new U–B registration all 16 pairs per level still have identical retained B entries and marks through credit 10. On the patch the fourth U mark separates them at credit 11. A new input is available before the tested answer. These trials change the opening and preserve certain measured populations. They do not demonstrate a reversible change of relative phase at fixed complete input. A stronger test would vary a local operation after preparation, keep the source readings and incoming records matched, and predict a difference beyond this classical account.

## Does receiving three clock marks measure an interval?

[Repeat mask 28](dispatch.py) on the original decreasing-priority patch with U and B directly registered. This is the [two-interval comparison](../period_bounds/dispatch/OFFSETS.md). U’s operations 48–52 consist of a receipt, an issue to B, two receipts and an issue to V. B’s returning payment supplies the first of those two middle receipts. On increasing priority the middle receipts exchange order.

| Latest B mark known to U | U24 | U25 | U26 |
|---|---:|---:|---:|
| Decreasing priority | 24 | 27 | 27 |
| Increasing priority | 24 | 24 | 27 |

The gains between operations 48 and 50 and between 50 and 52 are 3 then 0, or 0 then 3. The nine U→B dispatches retain the same local operation and credit counts. The gain dates a change in U’s information. Treating that gain as elapsed time would assign zero to a strictly ordered span. The interval ratio and the [midpoint](../midpoint/README.md) remain conditional.

## Replay

Run `python -IBS read.py` and `python -IBS certificate.py` here with Python 3.11 or later. They check the hashes of the [original](../circuit_train.json.gz), [additional orientations](../return_phase/held.json.gz) and [new archive](new.json.gz). With the law’s dependencies and a C compiler, `python -IB acquire.py` reproduces the new archive and `python -IB dispatch.py` verifies the extra registration and its recorded marks. Both traversals run to settlement and check the retained prefixes. The evidence concerns those prefixes on prepared trials. A patch is not the complete Level 202 sphere. The counts are exact comparisons with shared preparations, with no estimate of a population frequency or a physical second.
