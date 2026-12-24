# Can every reading conceal an extra turn?

Follow up the [common clock test](PLAN.md) on the same
Spindle variant, Spindle and Loom. The final law remains
open. This question was set during generation after a
design check on five earlier settings outside the panel.
All sample definitions, preparations, addresses and
calibrations are as in that test.

## 2a · A different pair of angles on every trial

Could every hand move by **at least** one full triplet
turn in either direction under the joint operation?
Allow independent choices of triplet angle and doublet
phase at every sign. Also test higher and lower thresholds.
Keep the first port setting and the simultaneous generator.
Test each of the three samples on each of the three arms,
using only the observations from that arm. Keep ties.

Bound the two mixing amplitudes by the [spectral
calculation](local.py) with 32 subintervals. Allow free
relative phases and numerical error of $10^{-7}$ in
probability. Use the same frozen joint forecast $r$.
For each sign let $q$ be its nearest probability in
the allowed band. Sum the log likelihood ratios for
$r$ against $q$. Test in order 64, $8\pi$, $4\pi$,
$2\pi$ and $\pi$ radians. Only exclude if the score
exceeds $\log 1000$ at that threshold and every earlier
one. Print the later scores even after stopping.
No outcome enters the weights.

## 2b · Scope

An exclusion means some reading requires a smaller
angle, under this operation. It would leave the location
of that reading open. A common time and physical units
would each require separate evidence.
