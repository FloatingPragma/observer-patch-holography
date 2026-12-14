# A neutral fragment across a gap at the same or lower contact price

**Both outcomes occur after twelve free counts on every one of 24 tagged preparations.** One outcome restores every electric reading. The other lowers the price by exactly 1/108 on N or 3/108 on P in phase units. Both keep the three ordered charges and signs. Averaging all terminal outcomes after each selected launch gives a mean increase above .615. This distinction matters when deciding which readings could measure the work of separation.

[Records](separation_work.json) · [Full propagation](separation_work.py) · [Independent integer checks](test_separation_work.py) · [First arrival](open_tail.md) · [Closed comparison](finite_threshold.md) · [Leave the starting price unread](coherent_split.md)

## 2a · Measure the same active contacts twice

Repeat the [opened path](open_tail.md) on Level 202 radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Count continuing records at the twelve holders listed in the receipt from 1557806156 to 1557806862. Keep the companion at 1557806159 parked, faces parked and exterior zero. Number the active holders from 0. Retain all eleven appointments, all electric writes and all waits. The left ends of the active links in order are A (8,4,0), B (9,3,7,1), C (6,10,2), D (5).

At release resolve a finer question than in the earlier experiment. Record the complete layout of positives C, lowers L, neutral uppers U and vacancies 0. Keep individual positive colours coherent. Require the three [ordered tags](mobile_nine.md#what-the-observers-can-repeat), a positive at 11 and the first seven places 00CUCCC. Each occupied triple then has two positives with an even sign. Within the full colour singlet this fixes the [three-even direction](collective.md#exact-results-without-a-last-count). No nonempty [contiguous singlet division](singlet_cuts.md) passes initially. Both occupied ends are positive, and a determinant division would make the first pair odd.

The start is the D boundary just before switching to A. On these preparations the only D exchange, between 1557804864 and 1557804352, compares the third and fourth positives. It is even. A D visit at launch would add only a phase. Run A B C D three times **without an intermediate probe**. Read the layout and signs at the end of D, before switching again. Require the same last five places (7 through 11) and all three tags. In the receipt C,U,L are 1,4,5 respectively.

| First seven places | Difference in active price on N | Difference on P |
|---|---:|---:|
| 00CUCCC at launch | 0 | 0 |
| U0C0CCC at the stop | 0 | 0 |
| U00CCCC at the stop | −1/108 | untested |
| U0CC0CC at the stop | untested | −3/108 |

Holder 1557806156 now records an upper and 1557806145 a vacancy. The lone upper is a colour singlet across the gap from a singlet of eight members. The parked companion is still immediately to its left, outside the nine. On P two uppers are indistinguishable. The observation establishes separation of an upper without attributing a trajectory.

**Why the price is sharp.** Use the [registered switching comparison](../../SPEC.md#switching-contacts). Subtract the constant parked term. On each indicated layout the same central pair is even, so the full D generator has the definite value ΣE²/108 in thirds-of-charge readings E. The selected projectors lie inside its eigenspaces. The no-change outcome interchanges U and vacancy, which have equal charge. On N the lower-price outcome also moves a positive from 2 to 3, changing cut 2 from 1 to 0. On P it moves a positive from 4 to 3, changing cut 3 from −2 to −1. These statements compare records at the two stops. Six times the phase price gives the specified bridge work units.

## 1 · Rates, controls and precision

There are eight initial layouts on N and sixteen on P. For **each** layout the two indicated separation probabilities individually exceed **.00000026** conditional on that start. Across the 48 predictions they range from about .000000282 to .000022671. Holding only 0–1 at count nine, retaining its electric wait, removes every upper arrival by twelve. Even an upper at 3 must cross 2–3 at three, 1–2 at six and 0–1 at nine to arrive in time.

The calculation propagates all 55,440 layouts times five colour directions for each guide. An independent integer calculation keeps all layouts on possible paths between the named inputs and outputs, intersecting forward and backward reachability at each count. This is a computation of terminal amplitudes. No monitor is inserted. Within a visit close the retained layouts under every disjoint active swap. Each such basis has at most 1,620 layouts. Each omitted path fails to reach the requested output.

Use the [integer colour basis and exponential bounds](whole_sweep.md) with L = 2³⁰. Per direct sum of contact blocks or inactive electric phases the operator error is below 10⁻⁸. Rounding the two components of one column costs at most √(2 × 8100)/L < 128/L in norm. The 33 active contacts and 12 waits together cost at most 45(1+10⁻⁸)⁴⁵(10⁻⁸ + 128/L) < .000006 in amplitude. The integer check gives modulus above .000520 in every case before this allowance. The squared lower bound follows. An absolute error below 10⁻⁷ per conditional rate would separate these predictions from the held control.

**Preparation matters.** Start from either [mobile pair](../row_14/mobile_charge.md) at the A origin, with the two additional vacancies as above. The layout and tag measurement selects one of the listed starts with total probability above .00009 on N and .0066 on P for every mixture or superposition on that pair. This uses four simulated probes, the two lines and equal sums with relative phases 1 and i. For rates a,b,x,y put m=(a+b)/2. The minimum over the pair is m−√[((a−b)/2)²+(x−m)²+(y−m)²]. Allow 10⁻⁶ absolute error per selection rate including the input calibration. The effect norm error is under 4×10⁻⁶. Multiply the selection floor by the conditional bound for a conservative frequency per original attempt. The receipt gives nominal joint frequencies in trillionths. No archive repetition or laboratory precision is assumed.

**Include the failures.** On separate copies of each resolved launch measure the change in mean electric price and the final odd frequency on link 5 including its write, retaining every output. Add π/2 times the odd rate to the electric change. On all 24 starts the resulting mean D change is between .615 and .914, even allowing .0001 absolute error on each measured term before multiplying the odd frequency. The electric part alone can have either sign. Each visit preserves its own generator, so the full mean equals the sum of mean changes at switches from D back to D. The two sharp successful endpoint differences cannot replace that sum.

The result excludes a strictly positive **endpoint** increment necessary for every such split on this opened guide. It retains the independently established four-visit bound on the closed guide. The sharper launch measurement, the opening and the finite stopping rule matter. A comparison of endpoint reports cannot establish the peak work required in between, the energy supplied by a controller, irreversible escape, or the separate rest energies of the two bodies.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.separation_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_separation_work"
~~~
