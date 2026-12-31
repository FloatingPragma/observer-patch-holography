# Can a clock count what the neighbours have learned?

**The count is predictable to a bounded error, however long the history.** A reader can estimate the number of receipts in its causal past at itself and its three neighbours. In all 12 reserved comparisons the two adjacent readers' exact neighbourhood counts failed to keep a constant rate against each other. Counting the same six readers at both ends restores order by construction. The duration of a physical second remains open.

This is [level-indexed repair v0.1](../../../SPEC.md) with stock four, ordinary service and no later grants. The final law remains open. [Pair comparison](PAIR_TIME.md) · [Native replay](nearby.py) · [Reader](same_clock.py) · [Change of partner](nearby.json.gz) · [Selected contacts](same_six.json.gz)

## 2a · Changing the partner changes the answer

Use the complete spheres of Levels 0 through 2, both priorities and seeds 1477 and 74831. Reinstall the second reader at each working neighbour of 0. Keep every contact, source, collector, hand, grant and receiver priority in place. All original payment books agree byte for byte. The foreign marks depend on the choice. At the first four receipts of 0 they read

| Partner in priority order | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: |
| First | 3 | 3 | 3 | 6 |
| Second | 0 | 3 | 3 | 3 |
| Third | 0 | 0 | 3 | 3 |

The last two choices agree at receipts 1 and 3. This fixes the identity as the only possible affine conversion of the two pair clocks. They disagree at receipt 2. More generally the same argument applies to any fixed rule strictly sensitive to the current foreign mark at receipt 2, using otherwise the same ordinary local entries and no earlier foreign marks. The two anchor readings must be distinct. A reader that waits until the entire intake has arrived evades this particular comparison.

## 1 · How much can one register predict?

Fix a reader with three working neighbours. After its \(i\)th receipt write \(n_v\) for the number received directly from neighbour \(v\) and \(M_v\) for the latest credit of \(v\) in the causal past, including the current event. The local count of interest is

\[
 V(i)=i+\sum_v M_v .
\]

A single run installs only two monitored readers. We obtain the three \(M_v\) by repeating the monitoring comparison on unchanged ordinary books. This is a calculation on the law. Each mark separately is a native reading. The estimator below needs only the one observer's book.

**Bound.** Before the first direct payment \(M_v=0\). The first dispatch pays all three doors and an indirect path cannot arrive earlier. Thereafter let \(k=3n_v-c\) be the issue number at \(v\) of the last direct payment, with \(c\) fixed in \(\{0,1,2\}\) by its first door. Take the last dispatch at \(v\) whose report has reached this cut, directly or indirectly. Its mark is \(M_v\), even when several dispatches carry that same credit. At its end the cumulative number of issues \(F\) obeys

\[
 k\le F\le k+2.
\]

Otherwise the next direct payment would already have arrived. With distinct contacts the other routes between opposite lanes require at least three payments. Thus even a direct payment in the same dispatch arrives before an indirect report of that dispatch, including at a cut inside an intake. If \(e\) is the spare stock retained by \(v\) after that dispatch, conservation gives \(M_v=F-3+e\). At most three units arrive between sending opportunities. Thus \(0\le e\le3\), and a neighbour on lane zero retains zero because its first dispatch precedes its first intake. If \(r\le 3\) units arrive, the next visit leaves \(\max(0,e+r-3)\) spares. This never exceeds \(e\). If \(e>0\), every dispatch so far was full, so \(F=3n_v\). If \(e=0\), \(F\le k+2\). Hence

\[
 -5\le M_v-3n_v\le0 .
\]

With a lane-zero neighbour the error after first payment ranges over at most two units for the fixed \(c\). On that first payment the error is \(-3\). Consequently the following estimates of a **difference** of \(V\) between any two cuts have error bounded independently of their separation. Write \(d\) for the number of receipts between cuts.

* A reader on lane zero estimates \(4d\) with absolute error at most 15.
* A reader on lane one estimates \(4d-3b\) with absolute error at most 6, where \(b\) counts neighbours whose first payment falls in the interval. This puts the initial error for each neighbour inside its subsequent interval of width two. Once all have paid, \(b=0\).

Here we used \(\sum_v n_v=i\). The uncorrected second estimate failed from the opening. On Level 1, seed 74831, the error of \(V(i)-4i\) for reader 7 spans 14 including the opening and six from the third receipt onward. The checker uses the range of each cumulative error to check every subinterval without sampling cuts.

## 2b · A test on three directed tickets

The contact choices came from a search on seed 1477 at ordinary priority. Fix them before using the other seeds on those contacts. Use the same tickets at both priorities, stock four and default placement.

| Level | A | B | First B to A | A to B | Last B to A |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 84 | 87 | 2 | 37 | 156 |
| 2 | 282 | 267 | 2 | 24 | 584 |

Take the readings at each end, just through issue or acceptance. The early interval on A is **inside** the early interval on B in any chronology that respects these payments. On the late interval the containment reverses. To date A readings by \(s+rV_A\) in B units, with \(r>0\), necessarily

\[
 \frac{\Delta B_{\rm late}}{\Delta A_{\rm late}} < r
 < \frac{\Delta B_{\rm early}}{\Delta A_{\rm early}} .
\]

For example, Level 1 at ordinary priority and seed 93313 gives A readings 16, 424, 1615 and B readings 15, 463, 1839. This requires \(1376/1191<r<56/51\), an empty interval.

We checked three versions of this test. Each row counts exclusions from those same three tickets. A failure to exclude leaves the case undecided.

| Reading allowed | Seed 1477, both priorities | Reserved seeds 74831, 93313 and 93314, both priorities |
| --- | ---: | ---: |
| Any intervals within 15 and 6 respectively of four times the receipt counts | 3 of 4 | 2 of 12 |
| Exact \(V\) | 4 of 4 | 12 of 12 |
| Any separate nonnegative weights on own count and sum of neighbours, exploratory | 4 of 4 | 11 of 12 |

For the first test decrease the late numerator by 6, increase the late denominator by 15 and do the opposite for the early ratio. All three tickets lie after each neighbour first paid. The proposed broad exclusion did not transfer to most reserved examples.

For the third test use \(a i+b(V-i)\) with separate coefficients at each observer, fixed within one opening and not both zero. Cross multiply the two bounds. The difference between late numerator times early denominator and early numerator times late denominator is bilinear in the two pairs of coefficients. Its sign on the four choices of a single component per reader suffices. Level 2 at reversed priority and seed 93314 leaves an exception. With only neighbours at A and only own receipts at B the bounds are \(1669/4070\) and \(73/178\), in the allowed order. Trying middle ticket 25 after seeing the exception excludes all four choices. This extra comparison has no held status.

### Why the region matters

For each of the six endpoints of the three payments, follow incoming contacts backwards by ordinal through the original books. At each visited reader keep the prefix through the required entry. For each incoming side the last required ticket suffices, since the sender's prefix contains all previous tickets on that side. The [independent calculation](nearby.py) uses no foreign marks. It reproduces all three separate marks at each selected endpoint.

Now count the past receipts of the **same six** registers at both ends, taking the union of the two neighbourhoods. In the example above the three pairs in order of issue and receipt are \((21,22),(658,663),(2584,2585)\). All 48 transfers increase the count by one to nine. The increase must be positive because the recipient learns the sender's past and adds its own receipt. This is a control for using different regions, not a calibration of physical time. A count recovered by comparing the six readers' causal pasts is not a new local field on the payment.

Run `python -IBS same_clock.py` for the stored comparisons. With NumPy and a C11 compiler, `python -IB nearby.py` moves the partner on the original spheres and `python -IB nearby.py --reserved` reproduces the selected tickets, including the discovery seed. The [tests](../../../test_pair_time.py) pin the archives and exercise the native checker.
