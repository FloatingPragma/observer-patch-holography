# Can a home predict where its next transfer will go?

**Yes, probabilistically.** A double tends to depart along the
largest outward closing reading and a vacancy along the smallest.
The measured rank effect reverses with the sign of the load.
After accounting for it, the experiment resolves no further common
preference for neighbours with higher measured dipole cost.
This is a first transfer under ordinary Thread repair. The final
law remains open.

[Plan](PLAN.md) · [Settings](settings.py) · [Receipts](view/hashes.json)
· [Reader](read.py) · [Results](results.json) · [Controls](test_first_move.py)

## 2a · A prediction on a home clock

On L3-1573001 at close 76, **home 0** carries a double.
Its outward closing readings toward 256, 3 and 64 are
0.948, −1.214 and −1.423. On the next write, conditional on
isolation, it assigns those destinations probabilities **1/2,
1/4 and 1/8**, with **1/8** for no departure. The double
first passes to 3. Both endpoint words confirm the transfer.

Use the [ordinary L3 Compass settlements](../compass/view/manifest.json),
manifest SHA-256
`f5c13bd46eb49de4e24a8148ef5fea0c769d9d3b5db913cddaeaff6cc30b7864`.
Use every close from 22 through the penultimate one. No preparation,
clock, contact or draw is changed. The separation of two write labels
at an origin is measured in units of $\pi/(6\log3)$. The order of
contacts within a write supplies no further elapsed time.

The two full deliveries at 0 and 1279 agree. At seal either can
reconstruct the prior settings and check the actual next comparison.
The origin already has its own three closing readings. The
isolation certificate and the separate angular comparison require
other reports. This is a retrospective test with predictors
restricted to the previous close. No calculation conditions on the
next appointment list, offer, remaining lifetime or later cost
group. The earlier studies examined these histories.

## 1 · When are the three comparisons isolated?

Let A have load $1+q$ for $q=\pm1$. Require its three neighbours
to have load one at close. This alone fails. Among 6,931, 2,186
and 7,475 such cases, respectively, 53, 63 and 49 encounter
a non-single before the first decision is over. For example, at
close 22 on 1573003 the neighbours of 1074 are single. On write
23 its very first word is 80, two doubles.

Use only prior loads and the opening ballot for a stronger test.

1. Mark every single with all adjacent non-single origins.
2. In ballot order on the edges joining initial singles, replace
   both endpoint sets by their union. Those edges all have score
   zero in the [priority rule](../../unison_shuttle/law.py).
3. Retain A only if each of its initially single neighbours ends
   this calculation with the singleton set containing A.

**Why this suffices.** Until A's first transfer, none of its
earlier contacts can have created an outside deviation. Trace
any foreign deviation at an incoming peer backwards to the last
initially non-single site on its path. Its next site was marked
with that origin at step 1. All subsequent transfers along initial
singles follow the ordered edges of step 2, so that origin would
be marked at the peer. This contradicts step 3. The test assumes
every initial deviation can already have reached all its single
neighbours. It can therefore discard safe cases. An independent
backward propagation recovers the same selected set.

## 2a · From the closing meters to first movement

Sign each meter outward from A, positive orientation at the
lower address. The three priorities on the next write are
$q C_{Aj}-1/2$. Sort them in decreasing order **from those
readings**. There are no ties. Until the first transfer every
eligible comparison is against a single. Either load passes
with probability one half under the ideal independent Gaussian
offer model. Enumerating eight sign lists gives probabilities
$(4,2,1,1)/8$ in priority order, with a miss last. The actual
appointments are a check. The outcomes come from the load changes,
verified against both the other endpoint and the new offer signs.
A deviation may move again or disappear later in the same write.

| Prior load | Highest outward meter | Middle | Lowest | Stay |
|---|---:|---:|---:|---:|
| Double | 2,463 | 1,144 | 605 | 604 |
| Vacancy | 656 | 1,414 | 2,828 | 701 |

At fixed readings, in this table's order, the probability law is
$$
 \frac{(5,4,5,2)}{16} + q\,\frac{(3,0,-3,0)}{16}.
$$
Thus even a charge average prefers both extremes to the middle.
Over 10,415 opportunities the native forecast gains 5,586.77
log units against reversing the order, 1,331.35 against just the
charge average, and 1,389.07 against equal destinations with the
same miss probability. This compares specific alternatives.
It does not exclude every possible predictor that omits $q$.

## 2b · Is there an additional common directional preference?

Define another ordering using only the [equal-final-load closing
meters](../compass/SECOND.md) on the same close. These readings
have zero multiplier in priority. They exclude all three of A's
own comparisons. For the [three angular gradients](../compass/LATE.md)
$G$ and diagonal equality mask $M$, form the least-squares template
$$
 u=G(G^\top M G)^{-1}G^\top M C,\qquad
 E_j=\frac{1280}{24}\sum_{e\ni j}u_e^2.
$$
Here $C$ has the canonical edge orientations. Of A's neighbours,
label the highest and lowest $E_j$ as H and L. Reversing the
sign of the meter field preserves this order. Changing only A's
charge at fixed readings also preserves it. Two receiver calculations
using different eigenbases and linear solvers agree on every
ranking, with cost discrepancies below $4.7\times10^{-12}$.
This noisy restricted projection admits other angular and circulating
contributions. It is a separate meter comparison, with no calibration
as a potential. The two orderings can be correlated.

For the native first-departure probabilities $P$ test an extra
factor $e^\delta$ on $P(H)/P(L)$, common to both charges and
all selected opportunities. Other probabilities can vary. Of
6,090 departures to H or L, 3,014 go to H and 3,076 to L. The
sum of the native conditional H probabilities on these trials
is 3,055.27. The joint interval for the extra factor is
**[0.87048, 1.07352]**, rounded outward. It includes unity.

For each H or L observation write $p=P(H)/(P(H)+P(L))$ and
$y=1$ for H. Add
$\log(1-p+p e^\delta)-y\delta$ to the log ratio favouring zero
over the specified $\delta$. Add zero for any other outcome.
Each ratio has conditional mean one under its rival. Within
a write the selected origins use disjoint sets of fresh edge
offers. Require the tested conditional odds given the prior
history and earlier selected outcomes in the same write. Multiply
ratios in write and address order. Selection can adapt to earlier
writes and the run can stop at consent. The nonnegative product
has expectation at most one under the specified rival, without
conditioning on the eventual sample size. The same reasoning
applies to each of the three fixed alternatives above.

Use $\log400$ for each comparison. Invert the convex log ratio
at this level for $\delta$. At the true parameter one test has
error at most 1/400. A union bound over this and the three
controls gives at most 0.01 under their respective conditional
models. Separate starts and charges are descriptive. The
reported variance scale is the square root of accumulated
$p(1-p)$ on H/L decisions. It is not a fixed-sample error bar.

**Scope.** The extra factor concerns the first direction given
actual prior readings. A response already carried by those readings,
a change of the waiting probability alone, a response to another
source or a later change of trajectory can escape it. The data
do not yet identify a massive particle in free flight, a measured
proper acceleration or a source-to-gravity implication.

## Replay

Use the [Compass setup](../compass/REPLAY.md) to regenerate the
full settlements. From the repository root, with the same environment,
the last two commands require only the included compact evidence.

~~~sh
p=model.candidate_laws.unison_thread.first_move
d=model/candidate_laws/unison_thread/first_move
python -m "$p.settings" "$work/full" "$work/first"
diff -qr "$work/first" "$d/view"
python -m "$p.read" | cmp - "$d/results.json"
python -m pytest -q "$d"
~~~

The [compact settings](view/hashes.json) store the previous label,
home, charge, three outward meter readings and the three neighbour
costs. The [original contacts](../ranging/view/hashes.json) supply
the outcomes separately. Compact replay does not certify the
original settlement. Byte checks refer to the generating environment.
