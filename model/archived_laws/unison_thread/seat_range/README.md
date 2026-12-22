# One clock and three directions

**The first time a double comes in through 294 cannot supply the
same ruler as 294's exterior seat detector at one constant scale.**
This conclusion on Unison Thread follows from a single bin of 295's
own elapsed times. The other time bins can have any probabilities
consistent with that bin. The test concerns a material transfer on
one preparation. A physical light calibration and the final law
remain open.

[Plan](PLAN.md) · [Reader](read.py) · [Results](results.json) ·
[Three-point comparison in Lean](TravelScale.lean) · [Checks](test_range.py)

The [follow-up on opposite preparations](EARLY.md) tests the
one-interval prediction. The contrast seen in the first sample
failed to replicate in 512 fresh settlements.

## 2a · Home 295 asks when a double comes back

Use the [eight-seat comparison](../seat_stock/README.md), L2-1552002.
Timing begins when home 295 sends to 294 on active write 5. A word
70 there means inside and gives a separate symbol. A word 68 starts
the clock. Take the first subsequent word 52 at 295 with partner
294. The detector reads the number D of local write intervals,
each $\pi/(6\log 3)$ on 295's modular reference. Keep no such
transfer by settlement as a separate symbol. Only the gate and
elapsed labels enter this detector. It has no real-valued meter,
remote seat, later trajectory or clock at another home.

At seal the four delivered histories at 0, 319, 294 and 295 agree
on active reports within each setting. Home 294 can determine the
exterior seat by its own close 6. Compare the two readings. Use
every setting in each of the two archived panels. The following
columns count **exterior** trials only.

| Measurement | 294 | 213 | 300 | 221 |
|---|---:|---:|---:|---:|
| [All seven swaps](../seat_stock/eight_view/manifest.json), exterior | 16 | 16 | 16 | 16 |
| D in that panel, same for each of the 16 | 14 | 14 | 7 | 14 |
| [Fresh draws](../seat_stock/refresh_view/manifest.json), exterior | 36 | 27 | 26 | 38 |
| D = 1 on fresh draws | 9 | 2 | 2 | 0 |
| No receipt on fresh draws | 16 | 17 | 15 | 23 |

Allowing the first arrival from **any** partner leaves both D = 1
counts unchanged. The later labels do depend on that choice. There
are 64 inside settings in the first panel and 129 in the second.
The original ordinary opening yielded an inside result. These are
controlled continuations of that opening. No additional repair was
run here.

## 1 · What exactly returned?

Follow the actual double at the selected seat through the recorded
transfers to singles. Stop at its first cancellation or meeting
with another double. On the 127 exterior fresh settings there are
56 receipts. Of these, 27 identify the original double. Six receive
another double while the tracked one is still distinct, 13 come
after its cancellation and ten lose identification at a like
encounter. All 13 receipts on D = 1 identify the original double.
On the coupled settings no receipt unambiguously carries the
original double. [The tests](test_range.py) also trace each arrival
backwards. The measurement concerns a localized transfer. Its
energy, subsequent identity across like encounters and connection
to gravity remain unresolved.

A discriminating example uses fresh settings 095 and 215. In 095
the double closes at 294 on 5 and moves to 295 in its first slot
on 6. In 215 the double closes at 300 on 5. On 6 it passes through
294 to 295. Both give **one** local interval. In contrast a double
at 221 on close 5 makes this receipt impossible even if the incoming
double could be unrelated.

## Why the zero and the two positive probabilities are structural

This comparison concerns the full fresh law conditional on the
specified inputs. The [priority](../../unison_shuttle/law.py) of
two singles is zero. Ties retain ballot order. At 221's outcome
all three neighbours of 294 and 294 itself are single at close 5.
The first partner of 294 must be 295 on 6, so it has no double
to send at that contact. There is no second visit on this write.

At 294's outcome all its partners are single. A strictly positive
priority with 295 larger than the other two puts that contact first
at both endpoints. At 300's outcome the contact from 300 to 294
can be strictly positive and first at 300. Then 294 compares with
300 before its two tied contacts 295 and 213, in that order.
Before its comparison with 294, 295 meets 293. Both start single
and meet each other first among their zero-score contacts. The
reader checks the required neighbourhoods. All these strict orders
have positive probability under the fresh independent closing
noise. The transmitting winners have positive conditional
probability under the next fresh offers. The two example
histories realize the orders. The result needs no lower bound
estimated from the 13 observations.

## 2b · First test of a common geometry

Keep the probability q of taking the exterior branch fixed and
use [294's statistical ruler](../seat_stock/GEOMETRY.md). Change
the preparation weights of the exterior seats in the order
294,213,300,221 according to

$$
 w(t)=(1+t,1,1,1-t)/4,\qquad -1<t<1 .
$$

This varies the mixture and keeps the conditional process at
each seat fixed. It is a laboratory choice. Equal weights are
the natural fair point. The two steps to $t=\pm1/2$ have equal
Fisher distance from there by exchanging the first and last
coordinates. If 295 were placed at that centre and the delay law
depended only on this range, the D = 1 probabilities would agree.
Their difference, conditional on taking the exterior, is exactly
one quarter of the D = 1 probability at seat 294, hence strictly
positive. Plugging in the fresh counts gives 1/16. This rejects
that isotropic timing model including any range-only delay noise.
The experiment does not independently place 295 at the centre.

### A test allowing dependence on direction

A weaker reading uses the statistical distinguishability of the
**whole timing distribution**. Could it recover 294's local line
element up to a single unknown length scale? A mismatch of the
squared ratio between just three preparations suffices.

For any bin j, write $M_{ji}$ for its conditional probability at
seat i. Include a bin for a missing return. Drop zero rows. Write
$S_j=\sum_i M_{ji}$ and $x_j=(M_{j,294}-M_{j,221})/S_j$.
Then $|x_j|\le 1$. Its probability is $qS_j(1+t x_j)/4$.
The information in the seat report for a unit change of t is
$q/[2(1-t^2)]$. Dividing the bin's contribution to Fisher
information by this value gives

$$
 f_j(t)=\frac{S_j x_j^2(1-t^2)}{2(1+t x_j)} .
$$

The inside symbol is independent of t. For every bin,

$$
 f_j(0)-\frac{f_j(-1/2)+f_j(1/2)}2
 =\frac{S_j x_j^2(1-x_j^2)}{2(4-x_j^2)}\ge 0 .
$$

[Lean](TravelScale.lean) checks this identity, the sign and the
strict obstruction given any nonnegative remaining sum. Summing
is legal even for unbounded waiting times since $\sum_j S_j=4$
and all terms at the three settings are bounded by $S_j$. For
D = 1 the numerator in x is positive and another seat contributes
to S. Thus $0<x<1$. This strict contribution cannot be cancelled
by what happens later. No positive constant scale reconciles
the two rulers.

On the empirical channel of the fresh panel, the three information
ratios are 0.25933, 0.28420 and 0.25200. The middle excess over
the average of its neighbours is 0.02853 with 0.01319 from D = 1
alone. These are descriptive estimates with sparse later bins.
The structural result uses only the support proof. With coupled
draws the contrast between 294 and 221 is invisible at every D.
A control in which all seats are read perfectly except for an
independent one-quarter erasure gives exactly 0.75 everywhere.

### Can another grouping of the elapsed labels repair this?

In the full fresh model the seats 294 and 300 both admit a first
receipt on every positive label D. For any finite number of writes
take preserving winners on every odd split. Singles stay single.
Pairs of opposite deviations can cancel, creating two singles.
No new deviations appear. The selected double at 294 or 300 starts
with only single neighbours, so it remains isolated. A vacancy
remains because the total deficit is 18. Thus repair cannot stop
during the wait. The same protected singles and ballot comparisons
permit the positive-probability one-write routes above afterwards.
Each finite prescription has positive probability. It can be
followed by settlement. On a connected finite graph one can move
a double one step along a shortest path to a vacancy per write,
preserving all other odd splits until some cancellation occurs.
At most finitely many such stages exhaust the doubles.

Consequently any report formed by grouping or randomizing just
the elapsed-label symbols has mixed support whenever it uses a
positive delay. Here the claim concerns discrete reports and
randomization independent of the seat and preparation given D.
If a bin with mixed support assigns unequal probabilities to two
seats, transfer weight between **those two** in the three-point
argument. It gives the same strict discrepancy. Therefore every
mixed bin would have to be constant across seats. The only
remaining possible exclusive bins come from the single missing
symbol. They could favour at most one seat. Since the four
conditional columns sum to one apiece, this is impossible if all
other bins are constant. The remaining common ratio would be zero.

This leaves open additional clocked events, other measured
quantities or a different link to physical distance. A [calibrated
light echo](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
as in `prop:cap-echo` requires separate evidence about flight and
turnaround. The timing detector here shows why that calibration
cannot be replaced simply by more precise estimates of these same
waiting probabilities.

## Replay

Use the [seat archives and full settlement instructions](../seat_stock/REPLAY.md).
From the repository root,

~~~sh
d=model/candidate_laws/unison_thread/seat_range
python -m model.candidate_laws.unison_thread.seat_range.read | cmp - "$d/results.json"
python -m pytest -q "$d" model/candidate_laws/unison_thread/seat_stock
(cd Lean && lake env lean "../$d/TravelScale.lean")
~~~
