# A loop report beyond the ordered contacts

**The direct test is inconclusive on all four spheres.** It
asks whether the raw loop readings depend on a fair choice
when at least one reporting home lies beyond the reach of the
ordered contacts. Under [Shuttle's central phase relation](PHASE.md)
the same reports give a positive change on every survey.
That inference uses the finite law connecting a signed
transfer to the turn of both measured channels. Neither calculation measures
a signal speed.

[Plan](MISSED_PLAN.md) · [All scores and mask hashes](missed.json)
· [Receiver 0](missed.py) · [Receiver 1279](audit_missed.py)
· [Controls](test_missed.py)

## 1 · A choice with two possible orders

Use the four ordinary L3 settlements in the phase comparison.
Receiver 0 gets the reports at its own seal. Receiver 1279
verifies them at a separate seal. Each origin counts
$\pi/(6\log 3)$ per active write. Alignment uses the reported
write labels. These comparisons use the final deliveries.
Earlier analyses of these same histories were known.

At labels $t=2,\ldots,T-1$, select odd-sum contacts that come
last for both homes. Write $R_e=+1$ if the lower address
wins the spare, $-1$ otherwise, and zero for other contacts.
The selected signs are fair and independent given the earlier
information and the other offers. Condition on their relative
signs within a write. The remaining choice reverses all of
them together. A selected split leaves a discrepancy in
either order, so the next write occurs in both cases.

Under reversal the two closing loads at each selected contact
exchange places. Its signed transfer changes by $-R_e$.
With the same electric meter errors, [electric balance](../circulation/SOURCES.md)
then changes its closing reading by $-R_e$ as well. The
current loop was formed before those transfers. The next
[appointment priorities](../law.py) can therefore be computed
for both choices. Only one sequence was observed. The
alternative order is used to check reachability. No second
detector record is created.

## 2b · Who could have received the sign?

Mark both homes of every selected pair. In the next write,
each contact marks both parties if either is already marked.
Repeat separately in each order. The contacts can carry
arbitrary information in this test, even when no load moves.
Retain a corner only if **the same reporting home** is
unmarked in both orders. This condition is invariant under
reversing the common sign. Count each corner once per write
even if several homes qualify.

Let $r_{ev}$ be the orientation of edge $e$ in stored ring
$v$, zero for a missing edge. Keep nonzero signed sums
$u_v=\sum_e r_{ev}R_e$. The table gives counts of such
corner and write pairs. The last two columns are checks of
the routing assumption. No further response tests are made
on those subsets.

| Start | Nonzero sums | Unreached reporter in both orders | Also mark homes with changed appointments | Also mark every neighbour of an endpoint |
|---|---:|---:|---:|---:|
| 717002 | 28,889 | 10,208 | 7,132 | 0 |
| 818010 | 6,330 | 2,180 | 1,511 | 0 |
| 919006 | 14,173 | 4,905 | 3,386 | 0 |
| 1020040 | 24,144 | 8,276 | 5,798 | 0 |

A neighbour's appointment order may already reflect the sign
before that neighbour meets the endpoint. Allowing every
changed list to carry the choice reduces the number of missed
reports. A neighbour could also learn an updated load while
retaining the same list. Giving every neighbouring home
access before the next contacts leaves no missed reporter.
In fact each affected five- or six-home ring has at least
four consecutive marked homes in that case. At most two
remain and each attends a contact with an initially marked
home. A [shared ring comparison](ORDER.md) can also reach
the reporting homes. Consequently a failure of the restricted
contact route would leave wider routes open.

## 2a · Direct comparison with a fair sign

Write $A,D$ for the noisy triplet and doublet traces and
$z=(2\Im A-3\Im D)/5$. For each write sum $u_v z_v$ on
retained corners, first on the same label as a control and
separately on the next label as the response. Under the tested
joint independence from the common sign the sum $S_t$ is
symmetric, conditional on the earlier history, the other
current offers, the relative signs and the unordered pair of
schedules. The later route is left free. The factor
$\exp(\lambda S_t)/\cosh(\lambda S_t)$ then has mean one.
There is one random sign per eligible write after conditioning.
The test needs no independence among the corners.

The next loop is fixed before the following winner signs.
The previous factor can be included in the history at the
next choice. A write with no eligible offer has factor one.
The resulting nonnegative products retain their expectation
bound at stopping. The [fixed mixture](MISSED_PLAN.md)
uses both signs of eight scales and two durations. The
threshold is $\log 800\simeq6.685$ across eight comparisons.
No raw score reaches it. The data leave this restricted
independence test unresolved.

## 2a · What follows with the central turn calibrated?

The [block phase calculation](PHASE.md) predicts that reversing
the common sign multiplies the next ideal traces by
$\exp(-iu_v/9)$ and $\exp(iu_v/6)$. Define
$a=0.4u_v(1-\exp(-iu_v/9))$ and
$b=-0.6u_v(1-\exp(iu_v/6))$. With $N=\sum u_v^2$ over all
retained pairs, the estimated response is

$$
\widehat{\Delta}=\frac{\sum\Im(aA+bD)}{N},
\qquad
\operatorname{Var}(\widehat{\Delta})=
\frac{3\sum(|a|^2+|b|^2)}{N^2}.
$$

This estimates the weighted difference of the actual ideal
reading and its value under the opposite sign. Condition on
the ideal evolution and steering. The four independent trace
errors per sampled corner have variance 3 and do not steer
contacts. Use the simultaneous multiplier 3.023342 for the
four two-sided detector intervals, separately from the direct
tests. Endpoints below are rounded outwards.

| Start | Same-write log e | Next-write log e | Conditional response | Simultaneous interval |
|---|---:|---:|---:|---:|
| 717002 | −0.808 | 0.504 | 0.08186 | 0.07619 to 0.08753 |
| 818010 | −0.516 | 1.712 | 0.14554 | 0.13327 to 0.15781 |
| 919006 | −0.708 | −0.741 | 0.12022 | 0.11204 to 0.12840 |
| 1020040 | 0.716 | 1.321 | 0.09203 | 0.08574 to 0.09833 |

The two columns of evidence answer different questions.
Even a purely real measured trace contributes to a predicted
change in the imaginary channel under rotation. The direct
test sees only the imaginary readings themselves. On these
records the calibrated implication resolves a nonzero response
where the appointment route alone cannot reach every reporter.
Using it requires the same phase law for the alternative choice.
It supplies no independent detection of a change in that
choice's unobserved reading. A waiting time, an independent
range and the physical interpretation of the causal links
remain open.

## Replay

The second reader uses the higher endpoint's words and a
total order by priority and ballot. It propagates three bits
per home, one for each reach control. The full masks match
byte for byte, as checked by their hashes. From the repository
root use

~~~sh
p=model.candidate_laws.unison_shuttle.transit
set -- ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010 ../runs/shuttle-L3-919006 ../runs/shuttle-L3-1020040
python -m "$p.missed" "$@"
python -m "$p.audit_missed" "$@"
python -m pytest -q model/candidate_laws/unison_shuttle/transit/test_missed.py
~~~
