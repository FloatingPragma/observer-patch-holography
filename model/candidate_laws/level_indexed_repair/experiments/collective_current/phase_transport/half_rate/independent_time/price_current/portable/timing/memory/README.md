# The payer before the last one

**2a and 2b · OW-03.** At U the [six steady controls](../README.md) never show P alone immediately followed by S alone. The five slow releases do, 13 times in the measurement window. Allow every worker’s delay to depend on both intakes. Adding **one slow release** to a steady control then fixes the same interval between U's successive marks on all 96 releases of each bounded Level 202 patch, from intake 2 through 22. The very first interval can differ.

[Exact replay](read.py) · [Free releases](../../../../passive.json.gz) · [Two bills and the currents](../../README.md) · [The four return paths](../README.md#what-is-predicted)

## A clock for both changing modes

Observer U (65180) counts intakes of payments between successive issues. At each of the first 22 intakes it hears either P (65157) or S (65171), in alternation, sometimes with another payer. For each matched payment to worker $y$'s intake $j$, after worker $x$'s intake $i$, assume

$$
t_y(j)-t_x(i) = h_x(I_{i-1},I_i)+f_{xy}.
$$

Each $I$ is the unordered set of payers, including any outside the panel. Use the empty set before the first intake. Dates increase locally, with one date for payments grouped in one intake. Handling and directed flight durations are positive and transfer between preparations within a patch. They ignore older history and payload. No start date or simultaneous release across copies is assumed.

**Calibration.** Take 80 intakes from each of the 31 workers on releases 0 and 54 only. Their bills are (6, 6) and (5, 6). Eliminate dates within each release by comparing sums along paths with the same endpoints. Pool the resulting integer equations for durations. There are 251 independent equations in 409 variables on the first patch and 236 in 389 on the second. Equal positive handling and flight times give a joint solution.

Use **the second interval** at U on release 0 as $\Delta$. To test another gap, match U's payment to P or S and the payment back to U's next intake. Subtract $\Delta$ from the four terms for this route and reduce by the calibration equations. All six recurring combinations give zero. On each patch the 94 other releases therefore have **1,880 of 1,880 intervals** equal to $\Delta$ from intake 2 through intake 22. Only the three books at U, P and S are needed to check the actual return signatures on these releases. Reversing receipt priority preserves the payer sets. The reader verifies the reversal on all 31 books.

This covers the phase measurements from P5 to S10. The P period is $T=2\Delta$. With the [previous phase convention](../../README.md) a quarter turn and a half turn per intake give angular frequencies $\pi/T$ and $2\pi/T$ on the lowest nonnegative branch. Sampling permits shifts by $4\pi m/T$ with integer $m$. The timing comparison uses no current or bill as an input to elapsed duration.

**Why the first gap is separate.** Give every handling and flight 1,024 units. Add one unit to handling only on the eight first-intake cases listed in `CHANGED`. Both choices permit strictly ordered dates with room for handling on all matched books through intake 80 for controls 0 and 54 and 42 elsewhere. The first gap changes from 4,096 to 4,097. The next twenty stay at 4,096. The reader checks the changed solution by constructing the dates. The numbers are arbitrary common units.

## A check away from the clock

For the four [longer routes](../README.md#accounting-for-the-waits) add a separate calibration prefix from release 18. Take only U's first ten intakes and their issues, and the first 30 intakes at the other 30 workers. The 1,002 matched payments increase the two ranks to 260 and 245. This prefix helps price waits at relays. **None of it enters the two-control clock proof.**

Start at U's next issue to C (65183) from intake 11 onward. Give the route reader U’s book only through this issue and the other 30 books through intake 42. Match the next payment on each specified leg. Count handling and flight plus time when a relay receives again before it pays the next station. A signed path between the two intakes proves these extra waits in units of $\Delta$, using no U entry from intake 11 onward.

The final C → U ticket is absent from the supplied U prefix. Given the alternating returns above, each calculation predicts the intake at which U will record that ticket. On each patch **all 372 comparisons on the 93 releases outside these three settings agree**. The 12 comparisons on the calibration releases also agree. Taking the next ticket from C instead fails every prediction. The four paths can share a final ticket.

This is a retrospective test. We selected calibration releases after inspecting existing records. Other workers’ books can include events after the return. The comparison reconstructs a withheld local reading. It does not forecast a future event from earlier data alone.

Run `python3 -IBS read.py` here. For further comparisons `build(rev)` uses only the two clock controls at mounting 0 or 1. Pass its result and an ordinary-priority book dictionary to `assess(bundle, trial, core=True)` for the three-book check. Each Boolean concerns one successive gap, starting with intake 1 to 2. A false result means the test supplies no equality certificate. These finite comparisons leave longer memory, unconstrained processing times, physical units and the independent rest energy of the same oscillating excitation open.
