# Two outside observers can read the entropy of the inside journals

Observers 33 and 65 predicted how often observers 0 and 7 would report each pair of last paid doors. In the first held drive the inside pair (0,2) occurred **133 times in 315 marks**, as forecast. The two outside observers could read this change on 33’s door 0. At door 1 every normalized frequency in their marked journal agreed with the earlier control. A new pulse paid for by 33 supplied the missing comparison. It also worked on a third, prospectively tested drive, with 38 returns in 144 trials exactly as predicted. Both outside readouts gave the inside entropy. [Active-probe forecast](ACTIVE.md) · [5,407-purchase book](active-books.json.gz) [Registered comparison](PLAN.md) · [Full forecasts](forecast.json) · [Held books](books.json.gz)

| Relative funding at 0, 7, 33, 65 | Each of 33’s clocks | Inner pair (0,2) | Inside entropy, nats | Mean log of counted capacity, nats |
|---|---:|---:|---:|---:|
| 1,1,1,1 | 144 / 864 | 40 / 144 | 1.888543 | 1.694976 |
| 2,1,1,1 | 225 / 1,350 | 65 / 225 | 1.803405 | 1.768941 |
| 1,4,1,1 | 315 / 2,646 | 133 / 315 | 1.719159 | 1.816498 |
| 2,3,2,1 | 576 / 3,456 | 176 / 576 | 1.876274 | 1.704884 |
| 1,5,2,2 | 720 / 5,400 | 260 / 720 | 1.837765 | 1.724699 |

### How the outsiders read the inside pair

Each continuous drive funds one purchase at a time. All working homes have one resident. At a terminal payment by 33 the two outside observers retain both of their entire issue/receipt words for that purchase and 65's most recent paid door. Either observer can recognize a grant at its own home by the first issue in its local word. At 33’s door 0 the specific four-entry word `03 02 03 00` (receive, issue, receive, issue) tags one in nine of the marks caused by funding at 0. The other three donors never give that word. Seven occurrences in the held drive therefore give a funded-at-0 fraction of 63/315 at that mark. The two self-funding fractions fix the weights of 33 and 65. The remaining marks belong to funding at 7. This reading needs only the two outside books at the marked purchases.

At door 1 the purchases funded at 0 or 7 have identical conditional exterior word distributions, including 65’s last door. On designated pairs where 33 itself funds the following purchase, it can count the fraction $v$ ending at its own door 0. Those return fractions for the four possible prior donors, surveyed before the new run, are $(1/9,0,3/7,0)$. If $q_u$ is the fraction of marks funded at $u$, then $q_0=9(v-3q_{33}/7)$. The other weights follow from the two outside funding books as before. The equal drive gave ten returns in 36 probes. The third held drive had the identical passive marked exterior distribution, yet gave 38 in 144 probes. Both the clock and the distinguishing pulse belong to 33. The laboratory supplied consecutive purchase pairs and their cuts in the books. The outsiders need no readings at 0 or 7 to apply this probe calibration on those pairs.

A different calibration counts all terminal issues on the same drive. Let $r$ be the ratio of marks to this total. In a survey of the 54 recurrent settings the four donors produce 9, 3, 21 and 3 such marks, respectively. Consequently
$$
q_0=\tfrac92\bigl(\tfrac13-\tfrac27 q_{33}-\tfrac1{54r}\bigr).
$$
The same $q_{33},q_{65}$ from the outside books complete this measurement. The first registration described this as a collector receipt count. The native sink only tallies stock. The independent reader sums the six issued terminal tickets in the local books of 7, 33 and 65 and checks each against its paid route. This particular calibration uses one aggregate count from 7. The active-probe calibration uses the two outside books. At either mark, the inside frequencies of 0's last door 1 and 7's last door 2 are $2q_{33}/7$ and $(q_0+q_{65})/3+q_7+5q_{33}/21$. The [eight-outcome decoder](../entropy.py) then predicts their whole joint table. These fractions were checked separately for each possible donor on all four archived panels. Linearity extends the reading to every state-independent positive donor mixture on this recurrent ensemble. The specified continuous calendars realize the required frequencies without restoring an opening between grants.

### Which boundary capacity balances the entropy?

Fix the actual inner pair and count how many different exterior records are compatible with it. Do this once using only the exterior records above, then repeat with one bit from 7's funding receipt saying whether it funded this purchase. The following support counts were measured on all three held calendars. They were established separately by the census of possible purchases.

| Inner pair | 00 | 01 | 02 | 10 | 11 | 12 | 20 | 21 | 22 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Exterior alone at door 0 | 7 | 7 | 8 | 3 | 3 | 0 | 2 | 2 | 2 |
| Exterior alone at door 1 | 7 | 7 | 7 | 3 | 3 | 0 | 2 | 2 | 2 |
| With 7’s bit at either door | 7 | 7 | 10 | 3 | 3 | 0 | 2 | 2 | 2 |

One bit suffices to resolve every collision within each row of marked histories. The untagged records have collisions at (0,2). The tagged capacities $c_i$ sum to 36. Equal funding samples each of the 36 distinct marked histories equally, so the inner reference distribution is $p_i^*=c_i/36$. If $p_i$ are the inner frequencies after changing donors, standard finite probability gives
$$
H(p)+\sum_i p_i\log c_i=\log36-D(p\Vert p^*).
$$
Thus the two terms have opposite first variations at the equal reference in every funding direction. The measured ingredients are the capacities, the uniform reference on those histories and the two exterior readouts of $p$. The identity follows mathematically once they hold. The mean log capacity measures distinguishable records. At a changed drive the conditional entropy also depends on their relative frequencies.

In the second held comparison the funding fraction of 7 increases by 1/8 while 65’s falls by the same amount. Both clock rates stay at one in six. At door 1 **the entire distribution of untagged capacities** stays at probabilities (2/3,1/6,1/6) for capacities (7,3,2). Every statistic of that capacity alone therefore stays fixed. Nevertheless the newly predicted inner entropy changes, along with the tagged log capacity. At the equal reference an infinitesimal transfer from 65 to 7 gives the three inner probabilities 00, 01, 02 slopes (−1/9,−1/9,2/9), all others zero. The resulting entropy slope is $(2/9)\log(7/10)$ and the tagged log-capacity slope is its exact opposite. [Second preregistration](FIXED_RATE.md) · [Prospective counts](fixed-forecast.json) · [Independent native books](fixed-books.json.gz)

The six separately purchased 18-grant work ranges are the same at every enrolled recurrent setting, so the affine work volume stays fixed throughout both comparisons. Identifying the tagged log capacity with proper boundary area requires a geometric measurement with an independently fixed conversion. The measured stationarity on this four-home ensemble supplies no such conversion or prediction of gravitational acceleration. [Work ruler and matched preparations](../../work_area/README.md) · [Geometric gravity premises](../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean)

Run `python3 -IBS forecast.py` and `python3 -IBS forecast.py --fixed-rate` for the two forecasts, then `python3 -IBS read.py` for all comparisons, including the registered active-probe drive, from signed records. In the native environment, run `python -IB acquire.py`, `python -IB acquire.py --fixed-rate` and `python -IB acquire.py --active` for the three byte-for-byte replays.
