# Both source readings survive a meeting. Which one paid which exit?

**Observers can recover both inputs after the two outputs have done their work. They still have four ways to trace the moving excesses through the two meetings.** Separating the releases in time leaves the same 29 directed payments and makes the matching unique. These are observations on a prepared complete Level 202 sphere with ordinary service. [Plan](PLAN.md) · [222 trials](books.json.gz) · [248 further trials](within.json.gz)

## 2a · What the two witnesses see

Use two of the [three approaches](../return/README.md). The left input travels through 32676866 and the right through 33358336. Three possible launches per input give individual readings 0, +1 and −1 modulo three, checked separately on the [85-station meter](../README.md). Fire both together, or clear one release before funding the other. The arms below are named by the actual payers. No spatial angle is assumed.

| Segment | Matched contacts |
| --- | --- |
| First meeting X | 32670725 and 32670721 both pay 32670726 |
| First arm | X → 32670723 → 32670744 → Y |
| Second arm | X → 32670725 → 32670748 → Y |
| Second meeting Y | 32670751 pays 32670746, then pays 32670748 which pays 32670739 |
| Work after clearance | One further grant at each capture site gives 32670746 → 32670741 and 32670739 → 32670742 |

The two witnesses record the tasks on their respective first credits. An empty preparation leaves both dark on that challenge. A deposit at either capture alone lights just its witness. A single flight lights the first. Both tasks occur on all 162 pairs. The 29 payments exclude the challenge and subsequent assay.

**A positive control.** An optional bit 1 on the left lead and bit 2 on the right let witness 32670741 identify the schedule on its first receipt. The first input that arrives alone pays out before the second arrives. Two arrivals before an issue combine their reports. The second witness always sees the union. Adding bit 4 on 32670748 marks the second arm. Both receiving priorities gave the same table.

| Reports enabled | Together | Left then right | Right then left |
| --- | --- | --- | --- |
| Neither | (0,0) | (0,0) | (0,0) |
| Both inputs | (3,3) | (1,3) | (2,3) |
| Both inputs and second arm | (7,7) | (1,7) | (2,7) |

For each fixed schedule, priority and marking, the compact flight and work words at all six circuit sites, both capture sites and both witnesses agree across the nine source pairs. The full meter adds their sum \(S=q_L+q_R\). **For each sum, the three compatible input pairs have three different differences \(D=q_L-q_R\).** A reader of these words and the sum can guess the difference with success at most 1/3 on the uniformly enrolled nine pairs. This bound concerns that menu and reader. [Exact projections](readings.json)

## A separate measurement of each input

Calibrate the two disjoint incoming trees from the six single flights. Then fund any one of 13 left sites and any one of 19 right sites together. Include both immediate payers to X. After the work challenges, use just the first fresh outgoing door of each reporter during the original 85-grant assay. The decoder receives neither the funded addresses nor the earlier clocks.

For a lead payment \(u\to v\), the measured hand table advances by \(q_u-q_v\) modulo three. Sum the changes relative to the blank along one lead, excluding its immediate payer to X. The terms telescope to the launch weight since that final payer has weight zero. The extra visit to 32670725 on the second arm occurs outside this sum. Sites off the travelled part of the lead contribute zero. All reporting sites have one resident before the assay. This predicts both individual inputs, hence both the sum and the difference. The two disjoint sums agreed with the withheld launch weights in **247 of 247** cases.

**Seven left and eleven right reporters are necessary and sufficient** among these 85 first-door readings. Keep precisely the upstream stations whose outgoing step changes weight. For each such station, compare funding it with funding its successor directly. At fixed opposite launch, only this one station changes its first assay door, yet its input value changes. The 276 comparisons cover every opposite choice. Even an arbitrary nonlinear decoder of a fixed subset needs every one of those stations. Earlier records break the restriction. The successor receives one additional flight credit in the first preparation. [Disjoint readers, minimality and clock control](separate.py)

## 2b · How much of a track is shared?

Follow a moving excess, leaving one resident in place at each occupied relay. On a single intake followed by an issue, the incoming excess has only one continuation. At X and Y an intake of two before two issues permits both pairings. Each choice at X is compatible with each choice at Y. The [enumerator](routes.py) consumes every ticket once, respecting every local receipt and issue order. It finds four assignments on each of the 54 joint launches and one on each of the 108 serial launches. On the wider 247-pair menu, 56 arrive together at both meetings. The left input leads in 94 and the right in 97. The receipt order gives these facts. Alternating lanes predict them without interpreting a service as elapsed time.

The four assignments give two ways to reach each prescribed pairing of sources to captures. Every earlier mark, including the arm bit, survives the reassignment. The marks travel by union rather than being attached to individual excesses. If a resident can itself be the paying unit, still more allocations fit. Distinguishing all resident units just for counting gives \(3^2 2^{27}\) choices on the joint 29-payment history and \(2^{29}\) on the serial one, by multiplying the stocks available at successive issues. Both newly granted units could stay at their respective launchers. These counts assign no probabilities.

## What could make the two assignments interfere?

**A finite conditional prediction.** Hold a source-to-capture pairing fixed. Suppose the two inputs have independently transported scalar couplings \(Q_L,Q_R\) to a common reciprocal link phase. Write \(\Phi\) for the phase along the first arm minus the phase along the second. The only difference between the two assignments is which input took each arm. Subtract the oriented edge counts for one input. The six coefficients are exactly one traversal of the circuit. For the other input every coefficient reverses. The relative phase is therefore

\[
 (Q_L-Q_R)\Phi\pmod{2\pi}.
\]

The receipt checker verifies the edge coefficients for each pairing. Closing the two paths makes the angle independent of endpoint phase conventions. [Finite holonomy and character theorem](../../../../../../../Lean/Screen/HolonomyInterference.lean) · [Ticket and coefficient check](routes.py)

* Equal couplings cancel for **every** scalar connection. More generally, if every unit has the same coupling, the product of scalar propagation factors is fixed by the directed payment counts, whatever the matching. Comparing assignments with the same endpoint pairing also keeps any sign depending only on that endpoint permutation fixed.
* Using only the measured residues as couplings would have to give the same answer after adding three to either representative. That requires \(3\Phi=0\bmod 2\pi\). At \(\Phi=2\pi/3\) a calibrated complex contrast would have real parts \(1,-1/2,-1/2\) and imaginary parts \(0,\sqrt3/2,-\sqrt3/2\) for differences \(0,+1,-1\). A real contrast alone would merge the two signs. Other angles require an independent lift of the residues.
* The hand increments actually used by the two meters telescope to \(q_X-q_Y=2\) on **both** arms. Their difference is zero. This is a property of the calibrated table. A separately measured nonzero loop phase remains open.

The two arms both left tickets. The alternatives within one joint history concern the matching of inputs to those tickets. Neither assignment is selected by the books. Nor does ambiguity make them coherent quantum alternatives. The next test needs an independent interaction that follows a source response onto one arm, a calibrated loop comparison and a phase-sensitive outcome measured without separately revealing the matching. The source readings, paid tasks and route marks alone establish no electric charge, exchange statistics or particle species.

## Reading one input with one fresh receiver

[A paid return into the incoming lead](readback/README.md) identifies the three original right-hand launches on the first receipt at 32674310. For all 19 launch sites, every answer occurs with every source increment. A bypass and a comparison of the complete local histories locate the information that the receiver uses.

[Two local books](local/README.md) recover both source increments on all 247 releases when the probe interval is closed. [Three local clocks](local/CLOCK.md) suffice without waiting for closure. One change of grant timing can give a false identification at unchanged directed payment totals.

## Replay

Run `python3 -IBS routes.py` and `python3 -IBS separate.py` for independent scoring. Run `python3 -IB native.py` and `python3 -IB native.py --within` for fresh acquisitions on collars of five and eight contacts. The six single releases and four local controls accompany each set of 27 pairs. The wider menu uses ascending receiving order and no marks, with one matched blank. Every used working contact has its physical neighbour. The exterior is quiet.
