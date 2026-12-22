# Isolating endpoint retries and comparing elapsed times

**1 · 2a · 2b.** The [first directed control](results.json) failed
its [perfect-response prediction](PLAN.md). The first neighbour
could send the carrier straight back to its source on the following
write. The reevaluated counts suggest that every such retry costs
two writes on the directed paths. Keep that failed control.

## Prospective comparison

Repeat the directed preparation with one change to the external
switches. Keep each outgoing direction for **two writes** beginning
at launch. Each endpoint waits one extra write after a successful
arrival before the next launch. This prevents a new response from
meeting a switch still set to launch. The first request still
launches on 3. At the sender take X on the second close and each
successful arrival. Home 6 takes K on the first outward arrival
of each cycle as before. Extra coded hold W = 10. Use two L1
openings 1781001 and 1781002 for q = +1 and −1 respectively.
Require 192 returns in each. Stop the apparatus on the 192nd
arrival or after 4,416 active writes. Let the law finish. Verify
the full replay under the second legal order and read the seals
of 0, 6 and 79. No replacement of missed trials.

The first interior edge must transmit by the second write of a
launch, even if its slot preceded the first edge. Each subsequent
contact at worst waits for the next write. With eight outward
and three inward hops, deliberate answer delay 2 or 12 writes,
predict one departure and one receipt per endpoint per cycle,
11 movements, latency excluding the extra hold in [2,11].
A predicts K = X if its elapsed labels D are at most 11, and
K = −X otherwise. No B records, state, elapsed time from the
scheduler or post-hoc path filters. Check every prediction.

## Calibration from actual exchange records

On the two primary histories, two prompt controls, two original
directed histories and both new ones use all completed cycles,
including retries. Let a,r,s,u denote the labels of the original
A launch, B arrival, B first response send and A receipt.
Use $\pi/(6\log3)$ per reference write at its own origin. Suppose
the two station clocks can be compared with constant relative
rate p and offset h on each history. Give each encounter the
entire interval ending at its local label. Chronology requires

$$
 a-1+L\le h+p r,\qquad h+p(s-1)+L\le u,
$$

for any common nonnegative minimum one-way duration L expressed
in A's units. Check all combinations by eliminating h. Compute
the allowed p at L = 0 and the largest possible L over all p
by exact arithmetic. Test the two relative rates 170/171 and
172/171 independently on each history. These are sensitivity
targets from a [different comparison](../signal_clock/TETRA.md).
Require exclusion of both on each fresh history before claiming
that precision. The inequality tests do not give a positive lower
bound on range. Calculate also the timing spread with p = 1 and
the best possible uniform error of an exact reciprocal-duration
fit after allowing the rate to vary. Use the first outgoing and
last returning records only. No conversion of a reference count
into SI time or a contact count into distance.
