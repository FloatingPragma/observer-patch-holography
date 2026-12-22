# Which motion does observer 13's clock predict?

**2a · Observer measurements.** Home 13 counts a mark each time it
answers ready on a load question, even when its partner waits. It
compares the total with squared movement recovered from the shared
payments. The prediction including fluctuations in the number of
payments fits this comparison. Subtracting the mean step and keeping
only the remaining spread predicts too little movement.

| Clock | Normalized squared movement ± SE | Full prediction | Centred steps alone |
| --- | ---: | ---: | ---: |
| 13's load marks | 2.2796 ± .0372 | 2.2918 | 2.1536 |
| Holders' ready ticks | 2.2572 ± .0360 | 2.2918 | 2.1536 |

Both comparisons use the same 4,656 transfers. For 13 the full
prediction misses by 0.33 residual standard errors and the centred
one by 3.46. This is a retrospective test of one scalar sum. Each
transfer has the same squared length in the assumed chart, so this
also measures the number of moves per clock.

## Which records enter

Use [Duet](../SPEC.md) with upper hands in the 240 Watch and Balanced
runs. The 5–19 preparation settles the loads and a booked sequence
of payments ends with two halves split on an edge. Ordinary proposals
run to first reunion. All 20 homes receive the records. Take all
13's load questions through the recorded stop. The booked load
comparison omits 13. Keep marks incomparable to the split or final
payment. This window depends on the stopping protocol. Home 13 alone
cannot locate the cut on its clock.

13 has 29,230 ready load marks at reserve label 6 and 2,881 at 7.
At 6 multiply by $z=\exp(-1/32)$, giving 31,211.69 corrected marks.
For a second clock sum the ticks from receipt of a half to payment
at each holder, including both holders at reunion. The result is
133,362 ready answers of all kinds. Each duration uses one home's
own ticks. The sums require no order between disjoint payments.

## Why the two predictions differ

**Conditional 2b · Spatial interpretation.** Assume the two unit
directions $n,m$ have adjacent cosine $\sqrt5/3$ on the L0 graph and
use their midpoint as position. Put $\lambda=3-\sqrt5$, $A=2/3$
and $b=1-\lambda^2/(3A)$. One move changes the midpoint by half
the difference of adjacent directions. Its squared step is
$\lambda/6$. Give only the closing step weight $1/z$.

Readiness on the upper pair of levels has probabilities
$p=\exp(-\lambda/32)$ at 6 and $Q=pz$ at 7. Each directed payment
out of a holder has proposal probability $1/600$. Its success rate
is $j=pQ/600$, reduced by $z$ on paying the other holder. Thus until
reunion the weighted squared movement has mean $j\lambda$ per
proposal, from six possible directions. The corresponding mark
rate at 13 is $.065Q$, since 3 of 30 load edges touch it. The two
holders together have ready rate $2(.1375)Q$ over all contacts.
Sum the rates to the common stop. The finite mean follows from
positive chances of reunion along bounded paths on this finite graph.

Take the total weighted squared movement, 593.7812, and divide by
the total clock count times $pA/78$ for 13 or $pA/330$ for holders.
For either clock the ratio of expectations is $2\lambda/A=3-b$.
This does not condition on realized tick counts.

With equal direction weights the mean step is $-\lambda(n+m)/12$.
Subtracting it removes $(1-b)|(n+m)/2|^2$ in normalized units.
The balanced launches give uniform expected occupation over distinct
unordered pairs. Indeed, the off-diagonal rates between such pairs
are symmetric. Loss to reunion occurs only on the 30 adjacent pairs
at the same rate there, exactly the support of the uniform starts.
Constant occupation therefore solves the balance equations, uniquely
by absorption. The 20 directions sum to zero, so the mean distinct
dot product is $-1/19$ and the mean squared midpoint radius is
$9/19$. This gives the centred prediction $3-b-(1-b)9/19$.

Restoring the mean contribution permits the unit-curvature reading
too. The clock does not determine a curvature, a travel speed or
a gravitational response. A finite walk on pairs fits the comparison.

## Check the result

Run `python -m model.candidate_laws.duet.geometry.clock`. The
[reader](clock.py) uses the [payment projection](../openwave/row_04/pair_inputs.json.gz)
and just two additional counts per run in the [receipt](clock.json).
Each line of four pairs gives 13's counts at 6 and 7 for replicas
0 through 3 in edge order 0 through 29. The two manifest hashes
identify the original archives. To re-extract the counts, append
`--extract DIR` with `watch_runs` and `balanced_runs` under `DIR`.
This checks the archive hashes, deliveries and 13's local counts
and ticks. The standalone check reuses the projected counts.

For each reference multiply the trial clock by its normalization
and the reference, then subtract from trial movement. The standard
error of the sum is the square root of four times the sum of sample
variances within the 60 archive and edge groups. For a ratio use
its measured value as the reference and divide that error by the
total normalized clock. This treats replicas as independent and
keeps all readings of one trial together.
