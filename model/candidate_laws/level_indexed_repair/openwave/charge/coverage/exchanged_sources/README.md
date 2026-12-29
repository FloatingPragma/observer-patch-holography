# Can both sources be tested from the same exchange-symmetric preparation?

**Yes. Seven ordinary grants suffice on the complete Level 0 opening 5007. Six or fewer cannot do it.** From the resulting cut a grant at 0 and one at 1 each travel through 117 payments. The last payment comes from 34 in the first trial and 35 in the second. Two consecutive grants at either source give **one collection debit at 34 and one at 35**. Ten repeated-source tests connect all six outlets. Any fixed meter of their six separate counts which adds the two pulses on these tests must assign **the same single-pulse value to all 38 sources**. [Native books](books.json.gz) · [Independent verifier](check.py)

## What the observers can compare

Use the original receiver priority and one resident at each working site after ordinary settlement. Admit single grants at **0, 2, 5, 7, 21, 28, 32**, clearing between admissions. Their 227 paid contacts bring the next paying doors into agreement in every pair of working stations (0 with 1, 2 with 3, and so on). Working neighbours, incoming door order and the common collector already respect these exchanges. The earlier books remain part of the preparation. In particular, 0 and 1 reach the new cut with 222 and 221 local entries respectively.

Fork this one prepared cut. Give a single pulse at a selected observer, then a further admission there to mark the end of the reading. We did this separately for **all 38 working observers**. On interchanging the selected source, every observer’s new issue and receipt entries, including their payloads, agree byte for byte with its partner’s entries in the other run. For a grant at 0 or 1 the source records the interval from its credit 109 to 112. In a control we omit the seventh preparatory grant. Only one pair then has different ready doors. A pulse at 0 takes 99 payments and one at 1 takes 92. Both are collected by 32. All counts come from matched issues and receipts. The collector's passive side emits no ticket.

For any longer sequence of individually cleared grants, exchanging every source predicts the exchanged sequence of **directions**. Each payment uses the corresponding ready door, arrives through the corresponding inlet, and advances those same two corresponding records. Induct on the payments, then on the grants. The 38 native tests additionally match the payloads on those single-grant trials. Neither assertion identifies absolute notebooks on opposite sides of the exchange. [Acquisition](acquire.py)

## What this tests about a charge reading [OW-01, OW-12]

For the two identical grants used as a held comparison, **all six outlet observers** receive the same number of credits on the two runs. At each fixed outlet the *entire ordered word* of outgoing doors and incoming receipt positions agrees once its incoming payer and message are hidden. In particular the collection counts at 32 through 37 are (0,0,1,1,0,0) on both runs.

Suppose that a fixed calibrated charge meter on those records reads pulse values \(q_0,q_1\) on the two singles. If two successive pulses from either source carry twice its single-pulse charge, the matching outlet records require \(2q_0=2q_1\). This forces equal real charge on the two sources for this meter. It allows arbitrary gains and nonlinear processing. With errors at most \(a_0,a_1\) on repeated-pulse additivity and at most \(b\) on the equality of the doubles, the inferred difference obeys \(|q_0-q_1|\le(a_0+a_1+b)/2\). The unit still needs independent electrical calibration.

A concrete alternative pays one unit per debit at 34 and a half per debit at 35. It returns 1 and ½ on the two single pulses. It returns 1½ on **both** double pulses. One fixed outlet can independently distinguish the doubles if it reads which neighbour paid. At 34 the first receipt uses inlet 0 on 00 and inlet 1 on 11. Twenty working sites end on different ready doors. Thus the equality premise applies to the specified outlet records; an independent electric probe could read more. The experiment does not establish any charge value on an isolated particle or a confined constituent.

### Five comparisons cover all 38 sources

Every single grant produces exactly one collection debit, so any fixed function of the six counts has at most six single-pulse values. Each line compares two grants at the first source against two at the second, always from the common cut. The other four outlets record zero collection debits on the doubles.

| Sources tested separately | Outlet on the first source’s single | Outlet on the second source’s single | Collection on either repeated-source program |
| --- | ---: | ---: | --- |
| 0 and 1 | 34 | 35 | One at 34 and one at 35 |
| 20 and 33 | 35 | 33 | One at 35 and one at 33 |
| 21 and 32 | 34 | 32 | One at 34 and one at 32 |
| 26 and 37 | 35 | 37 | One at 35 and one at 37 |
| 27 and 36 | 34 | 36 | One at 34 and one at 36 |

Write \(f_j\) for the reading when only outlet \(j\) records a collection debit. On a line with outlets \(j,k\) the double count vector is the same, even for a detector with different gains, signed contributions or a nonlinear response to two active outlets. If the repeated-source reading adds, the common reading must equal both \(2f_j\) and \(2f_k\). The five equalities connect all six outlets. Thus all 38 sources have the same single-pulse reading. No electrical invariance under a detector swap is required. This reasoning needs the six separate collection **counts** only. The stronger equality of the outlet clock and issued-door records above was established for the first pair.

The pooled debit meter directly passes all ten repeated-pulse tests. A proposed electrical instrument has to establish its own repeated-pulse additivity and coverage by these readings. The theorem permits a common value of zero. With a common nonzero electron calibration, the 38 single-pulse preparations all have that unit. To extend to an arbitrary program or a signed difference of programs, establish additivity on that larger preparation grammar. No separated charged product was enrolled here. With an exact fixed six-input detector and additivity discrepancy at most \(a\) on each repeated-source trial, neighbouring outlet values differ by at most \(a\). The farthest outlet from 34 in this table is two links away, so every single-pulse value is within \(2a\) of the source-0 unit. [Finite implication and error bound](Pulses.lean)

The older [half-unit calibration](../README.md#what-the-six-outlets-can-establish) assigns its reading per **restored 162-grant cycle**. We also ran those cycles on this very cut. They restore every door and give outlet counts (28,26,28,26,28,26) and (26,28,26,28,26,28). The older signed meter again gives 1 and ½ on its cycle normalization. An electrical identification would have to determine which of these preparation and composition operations an observed charge obeys.

## Why seven grants are necessary

The [checker](check.py) supplies five modular meters on the measured contacts. For each, the fixed stock weight \(w_u\) is opposite at paired stations, zero at collection, and satisfies \(3w_u=\sum_v w_v\) over its three outgoing doors modulo 648. Starting at ready door zero with offset zero, increment the local door offset by \(w_u-w_v\) when paying \(v\). Three steps close by the checked relation. The sum of stock values and door offsets is conserved at every payment; grant \(u\) increases it by \(w_u\). At a cut with one resident and paired equal doors, every term cancels against its partner. These five meters are witnesses for preparation cost. Their values have no electric calibration.

From the measured initial doors the five required increments are (332,262,154,359,494). Zero to three grants among **all** working sites give 9,767 distinct five-component sums. No two of those sums add to the required vector, so up to six grants cannot suffice. The seven-grant native preparation attains the symmetric target. With grants restricted to 0 and 1, exhaustive closure reproduces 972 door configurations; their exchanged copies are disjoint from the original set. [Earlier two-source census](../README.md)

**Exchanging the original doors is a different preparation.** The measured original ready doors differ from their exchanged copy at 20 sites. The exact exchanged copy is also physically reachable, in 552 paid contacts using 20 grants. To check minimality for this target, each station must issue at least the clockwise difference between its original and target door, modulo three. Subtract the incoming working payments implied by those counts. Any station with negative implied external funding must issue at least three more times: incoming counts from other stations can only increase in any feasible solution. Repeat until funding is everywhere nonnegative. At every stage the component counts bound every feasible solution from below. Collection cannot decrease with more issues at any site, and between one-resident cuts collection equals total grants. The least counts give 20 collected units, and the native bookings attain them. The experiment rechecks the two exchanged first pulses on this preparation as well.

Run `python3 -IBS check.py` to verify all the records and bounds. Run `python3 -IB acquire.py` in the reference-law environment to reproduce the native books.
