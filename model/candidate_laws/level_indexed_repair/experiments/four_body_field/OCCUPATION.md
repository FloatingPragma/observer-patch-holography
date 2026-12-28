# What a field of local occupations predicts

The opening books and the four grants predict which doors pay and in which order each working observer receives them. On the four registered exposures, this reproduces all **1,184 local payment and receipt entries**, including twenty occasions when a station spent two units in one service. The calculation transports integer occupations. It never chooses which of two units at the same station left first. [Independent predictor](occupation.py) · [Per-arm outcomes and controls](occupation.json) · [Measured books](records.json.gz)

## Local rule and controls

At a working station, let **m** be its previously present spendable stock, excluding the permanent resident. Let **S** be the incoming slots paid in the preceding intake, in the receiver's known priority order. Each working neighbour can make at most one payment to that slot during a service. The next door is **h**, one past the last door on the station's own debit book. The station has n = m + |S| to spend. It spends k = min(n, 3) units, one through each of the consecutive doors h through h+k−1, modulo three. It keeps n−k and its next door becomes h+k modulo three. A working payment increases the receiving slot's occupation. Each payment to an outlet contributes to that outlet's own count. The four units are conserved exactly at every transfer stage, including the units already collected.

We use the 38 pre-exposure last-paid readings, the known connections and local priorities, and the registered four grants. As a separate calibration, observer 0's sixteen earlier credit increments identify the same 38 next sides using single-release data. The native engine's next *scheduling* lane after both preparations is even. It is an execution convention for reproducing simultaneous admissions. No observer uses it as elapsed time. The calculation needs none of the held receipts as input. The comparison reads the three possible debit doors and three possible intake slots. Label payloads and clock-message contents are outside this prediction.

| Seed | Initial grants at 0, 1, 8 | Paid issues | Working receipts | Predicted outlet counts at 32–37 | Entries changed by odd-first service |
| --- | --- | ---: | ---: | --- | ---: |
| 1879 | 2, 1, 1 | 163 | 159 | 0, 1, 1, 1, 1, 0 | 7 |
| 1879 | 1, 2, 1 | 164 | 160 | 1, 1, 0, 1, 1, 0 | 16 |
| 1901 | 2, 1, 1 | 141 | 137 | 0, 0, 1, 1, 1, 1 | 20 |
| 1901 | 1, 2, 1 | 132 | 128 | 1, 0, 1, 1, 0, 1 | 0 |

Both scheduling choices give the observed *total* count at every directed door on all four trials. Only the three nonzero discrepancies in the last column distinguish the starting lane in these books. Keeping the earlier hands as they stood *before* the sixteen diagnostic releases predicts the wrong outlet counts on all four. The sum of absolute errors across directed working/terminal issue counts with those stale hands is respectively 90, 88, 59 and 53. The changed-lane and stale-hand controls test different premises.

## A number-preserving isometry and its receipt record

Consider the finite local sector n ≤ 4 at a station with three working inputs. Give each (m,h,S) a distinct orthonormal input basis ket. The four-unit bound allows previously retained units and fresh arrivals in every combination consistent with n. Let F be the three outgoing door occupations. Give every distinct S an orthogonal record |S⟩. The number-basis map is

$$
|m,h,S\rangle\longmapsto |n-k,(h+k)\bmod3,F\rangle\,|S\rangle_{\mathrm{record}}.
$$

It preserves the inner product on this basis. From the output recover k = ∑F, n = (n−k)+k, h by subtracting k modulo three, and m = n−|S|. The source enumerates all **84** legal inputs, with 3, 12, 21, 24 and 24 in sectors n = 0,…,4, verifies recovery on each and checks conservation. The map thus extends linearly to an isometry on their span, with an inverse on its image. Each working edge routes an occupied output door to a distinct neighbour's incoming slot. At collection keep the six terminal modes distinguished by the payer's recorded door. These maps compose on the supplied graph and service order without adding particle identity labels.

Erasing the intake record leaves **15** distinct mechanical/output signatures. One such signature has **eight** mutually distinct inputs. At n=3 with h fixed all three outgoing doors are occupied, the station is empty afterward and its hand returns to h. Every subset S of the three input doors gives that same result if m=3−|S|. An isometry which retains precisely that mechanical output must distinguish eight alternatives in its remaining record. The three-bit intake subset achieves this lower bound on the defined local sector. Some stations have fewer working doors; the four measured histories sample only part of the sector.

There is a measured one-door example at station 1 in the first 1879 arm. On its credit 118 it received through priority slot 0, from station 2, and paid side 2 at entry 240. On credit 121 it received through slot 2, from station 10, and again paid side 2 at entry 246. Both times the spendable holding before intake was zero and the hand selected side 2. The receiving book distinguishes the two inputs even though the outgoing occupation, remaining holding and new hand are identical.

If one represents the two different intakes by coherent amplitudes, their outgoing mechanical factor in that example is the same and their receipt factors are orthogonal. Tracing over the receipts makes the reduced mechanical reading identical for either relative sign. The native records establish the number and door predictions. A phase-sensitive instrument acting on retained records and independent evidence for the preparation amplitudes would be needed to establish physical coherence, Born probabilities or particle statistics. No mass, spin or metric coupling is measured by these counts.

Run `python3 -I -S -B occupation.py` to check the basis and all four stored exposures with the standard library. Run `python3 -B occupation.py --verify-opening` to replay the preceding preparations with the native service and check the initial scheduling lane before comparison.
