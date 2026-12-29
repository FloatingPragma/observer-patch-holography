# Can one phase setting distinguish a half-unit electric response? · OW-01, OW-12

A detector that reports angles wraps after one turn. On this complete Level 0 sphere two source registers can have exactly **half a turn** of difference on such a detector even when it conserves its reading at every payment and uses the same stock calibration on all three collector placements. Splitting the applied exposure supplies a test of this ambiguity. Eight equal exposures rule out a half-turn difference if their angles add on the same two preparations. Two suffice if the two registers at collector home 19 have equal phase per unit of stock. [Native probe records](../ternary/README.md) · [Exact integer checks](read.py)

### What the observers can read

Use the forty measured working triples from the [three-placement experiment](../README.md), in the door order that each payer recorded. On a separate copy of each cleared preparation, every working register purchases its next issue. This reads its ready door. The six outlet observers also record how many payments they made into collection. The blank and test copies end with one resident at every working register. Giving each stock unit a phase, and accounting for the payer's change of door and any exit, defines a calibrated angle on those records. Funding labels are withheld from that calculation. Both instruments below predict all 39 outcomes, including the doubles and triples, from the independently recorded source admissions.

| Calibration in turns | One grant at register 0 | One at register 1 | Difference, modulo one turn |
|---|---:|---:|---:|
| Independent gains on the outlets | 0 | 23/24 | 1/24 |
| Zero gain at every collector | 1/6 | 0 | 1/6 |

The same readings recur on all three placements. Multiplying the first instrument’s scores by 12, or the second instrument’s by 3, gives identical half-turn contrasts at one setting. These are explicit calibrations of observers’ books. Neither was selected by an optical detector.

### Why splitting the exposure has a different prediction

Write $h_u$ for the stock phase at register $u$, in turns modulo one. It may depend on the applied exposure. Assume an additive stock reading portable across the three installations, stable additive outlet gains within each, a local offset for the ready door and conservation on each measured full turn. That turn brings the payer back to its original door and gives one unit to each of its three working neighbours. Thus $3h_u=\sum_{v\sim u}h_v$ modulo one. The forty equations come from individual funded tests on matched preparations. No collector has to transmit a phase.

Put $d=h_0-h_1$. The reader gives an integer coefficient for each paid turn. Adding their balance equations with those coefficients cancels every entry except $24d$. A second combination cancels every entry except $6[d-(h_{38}-h_{39})]$. These two directly checkable identities establish:

- With independent outlet gains, $d$ is a multiple of 1/24 turn at each setting. After eight identical composable subexposures the total difference must therefore be 0, 1/3 or 2/3 of a turn.
- If the two stock phases at home 19 agree at the subexposure, $d$ there is a multiple of 1/6 turn. Doubling gives the same three possibilities. An independent equality measurement at that home suffices. Zero gains at all six hidden registers is one way to enforce it.

The two witness instruments attain the respective smallest positive steps in the table. Their multiples permit a half after any smaller positive number of equal repeats, because $nj$ can equal half the period modulo 24 for every $1\le n<8$ (and modulo 6 at $n=1$). A detector obeying the turn relations at each setting and varying *continuously* from zero has $d=0$ throughout a connected sweep. The finite-repeat tests above require only the specified composition comparison.

**A precision target.** Suppose each of the forty full-turn equations at the subexposure holds to within $\epsilon$ turns of phase, including the effects of calibration transfer between placements. The absolute coefficients in the first identity sum to 88. If the full exposure and eight repeats give differences agreeing within $\eta$ turns, a full-exposure difference within $\delta$ of a half requires $88\epsilon+3\eta+3\delta\ge 1/2$. This follows by multiplying the full difference by three and using the circle distance to an integer. Independent error bounds can instead be weighted by the individual absolute coefficients.

For an electric test, independently calibrate one full exposure as one *unwrapped* electron turn and a smaller exposure as its repeatable fraction. Check repeated pulses on identically prepared, independently addressable products, using a phase-sensitive detector and a common reference. A sharp half-unit charge difference would then give a half-turn. The mounted probe records establish the working contact relations and the two counter-calibrations. A physical phase coupling, its composition on a product, an electron standard and coverage of isolatable products remain open. [Electron-turn and product coverage](../../../TURN.md)

Run `python3 -IBS read.py` to verify both integer certificates and both instruments on the native books.
