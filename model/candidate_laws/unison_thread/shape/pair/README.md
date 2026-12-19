# When do the two cap signs first interact in a loop reading?

**At write 5 on these preparations.** The opposite-polarity mixture
raises the calibrated dipole cost by 0.052849 in all 304 matched
groups. Through write 4 the mean of every fixed linear combination
of the loop readings is unchanged. At 5, 20 groups give a mixed
response. The surface interaction predicts the entire measured
contrast, including its first appearance. These are tightly coupled
laboratory comparisons. Independently noisy readings of this size
would be far below resolution.

[Plan](PLAN.md) · [Appointment follow-up](ORDER_PLAN.md) ·
[Results](results.json) · [Reader](read.py) · [Delivered columns](opening.npz.xz)

## 1 · Preparation and recorded source

Use the [pair experiment](../../pair_motion/PLAN.md) and its
[reversal](../../pair_motion/STOCK_PLAN.md), 1,216 complete Thread
level 1 settlements. The [export](export.py) checks original file
digests, audits commitments and compares all four delivered copies
at 0, 79, 47 and 11. The clock step is $\pi/(6\log 3)$ per active
origin write. The comparison uses matching write numbers in the
specified protocol.

At each fixed background, probe orientation and release assignment
compare four arms pp, pm, mp and mm. The signs are the inside gains
of opposite caps on write 1. Use

$$
 \Delta X=(X_{pm}+X_{mp}-X_{pp}-X_{mm})/2.
$$

Each cap alone has the same marginal distribution in both mixtures.
For lower endpoint gains $f_1$ and the [calibrated first angular
band](../../pair_motion/read.py) $G$, the measured difference in
$\|f_1G\|^2/12$ is 0.05284886174, including the two probe transfers.
The common probe contribution and all terms linear in either sign
drop out. The release at 47 and 11 is on write 2.

The loop instrument reads both complex block traces, with independent
variance 3 per real quadrature in a run. These errors do not enter
the offer choices or appointments. The five-to-six-write excerpt
uses the original shared draws of each seed across all its arms,
sign assignments and probe orientations. Receivers agree on the
same data. They supply no independent repetitions.

## 2a · Why the early mixed mean is exactly zero

At write $t$ a loop reads the field before that write's gain. Let
$J$ take signed circulations in the recorded loop orientations.
For each arm compute the integer array

$$
 C_t=J\sum_{s<t}(t-s)f_s.
$$

For each cap separately mark every corner where changing its sign
changes $C_t$ for either fixed value of the other sign. Also mark
the entire closed one-step neighborhood of that cap's previous marks.
Begin with no marks. The neighborhood includes the corner itself.

This gives a support bound conditional on the delivered gains.
The [link update](../../../unison_loom/connection.py) adds the
central generator times the gain to the momentum, then takes a
drift. These central differences commute with the two blocks.
Until forces differ on a link, they give the accumulated phases
above, with coefficients $1/9$ and $-1/6$. A purely central change
with zero circulation around a loop cancels in every cyclic product
used by its force. If a loop force can differ, at the next update
its incident links may carry an additional difference, affecting
only that loop and its neighbors. Induction gives the mark rule.
A change of the true trace magnitude requires the neighborhood
term, since a new central phase alone preserves it.

Thus a mixed mean requires marks from **both** caps at the same
corner. This also holds for any fixed linear projection by linearity.
Products or correlations of readings at different corners can change
earlier. The distribution of a sum need not be unchanged.

* At 2 the cap gradients cancel around all loops.
* At 3 let $r,s,u$ be the relative rotations of pm, mp and mm
  against pp for one trace, computed from $C_3$. The mixed
  multiplier is $-[(r-1)(s-1)+(u-rs)]/2$. The gains are additive
  and the changed circulations have disjoint support. Both terms
  vanish. In 18 groups both sources have an effect somewhere. The
  largest single-arm displacement from pp is 1.298.
* At 4 no two supports intersect. At 5 the intersections allow 20
  groups. Every one produces a mixed response. The four arms still
  have zero mixed gain on every edge through 4. Two reversed groups
  acquire mixed gains on 5 itself, after the detector reading.

| Preparation | Groups reaching 5 | Respond on 5 | Groups reaching 6 | Respond on 6 |
|---|---:|---:|---:|---:|
| Free, both orientations | 48 | 2 | 48 | 4 |
| Exhaustive 1591014, positive | 64 | 6 | 64 | 18 |
| Exhaustive 1591006, negative | 64 | 8 | 64 | 8 |
| Reversal 1591006, positive | 64 | 2 | 64 | 4 |
| Reversal 1591014, negative | 64 | 2 | 60 | 0 |

Reversal assignments 33, 37, 41 and 45 lack a complete quartet
on 6. The last row there describes survivors only. A response in
the table exceeds $10^{-7}$ on at least one complex coordinate.
This threshold checks matched arithmetic. The [independent surface
reader](../../../unison_loom/reader.py) uses first opening differences
and earlier gains from actual words and contacts, without loop
or hand answers. Its mixed predictions agree within
$1.1\times10^{-14}$ through write 6. It conditions on the later
movements, so it is a prediction of the detector given those
movements.

At 5 the largest mixed complex trace is 0.004927. Even averaging
uniformly over all 64 assignments, each exhaustive panel has a
nonzero mean contrast, with peak modulus from 0.0000215 to
0.000154. Under independent detector errors in all four arms
the best linear projection of a given quartet's mean change $p$
has sensitivity $\|p\|/\sqrt3$. Its maximum over quartets on 5
is 0.00384 standard deviations. The data here cancel a common
error. This comparison cannot give a discovery probability or an
individual observer's ability to resolve the effect.

### A check independent of a calibrated baseline magnitude

At one corner and block write $Y=\mu+\xi$ with the same arbitrary
complex error $\xi$ on every matched reading. For each release
setting $b$, form $d_b=\Delta Y$ and $R_b=\Delta |Y|^2$. Then

$$
 R_b=\Delta |\mu|^2+2\Re(\bar\xi d_b).
$$

Across three settings take the cross product of the real and
imaginary parts of $d$, normalized to unit 1-norm. Its scalar
product with $R$ removes the nuisance term exactly. The reader
uses rational arithmetic on the delivered binary64 values.
The following settings were found retrospectively at 1591006,
negative probe orientation, corner 16, write 5.

| Block | Release assignments | Measured weighted contrast | Surface prediction |
|---|---|---:|---:|
| Triplet | 32, 48, 56 | −0.000009051 | −0.000009051 |
| Doublet | 32, 40, 48 | −0.000017913 | −0.000017913 |

In each block at least one of those settings changes the mixed
true squared magnitude by at least the absolute weighted contrast,
under the matched-error assumption. A further complex perturbation
bounded by $\epsilon$ in each reading changes this bound by at
most $4m\epsilon+2\epsilon^2$ for block size $m$, since the
projection cancels the common error even for the perturbed means
and $|\mu|\le m$. Both remain positive at $10^{-7}$. The signed
weights test existence across settings. They do not estimate the
uniform assignment average.

## 1 · Which appointment lists must remain the same?

The [follow-up](order.py) starts with pp. The opening difference
$D=f_1^{arm}-f_1^{pp}$ is a gradient. At the end of 1 the loads
agree. While all subsequent gains match, the momentum difference
stays central, the link phase difference stays a gradient and the
measured closing meter differs by exactly $D$ under the same draws.
The next local priority at a home of load $q_i$ against $q_j$ is

$$
 (q_i-q_j)\,\mathrm{sgn}(j-i)(c^{pp}_{ij}+D_{ij})
 - |q_i-q_j|/2
$$

with permanent lower-end orientation and original ballot tie order.
Sort these predictions at every home. If all local lists agree,
the matched signs and initial loads force the same contact results
by induction over legal service. This renews the premise for the
next close. If lists differ, the gains can still match. Use the
delivered comparisons to check that weaker condition before going
further. No offer signs are changed in this analysis.

| Next write | Eligible groups | Identical lists through write | Identical gains after opening through write |
|---|---:|---:|---:|
| 2 | 304 | 7 | 174 |
| 3 | 174 | 6 | 170 |
| 4 | 170 | 4 | 136 |
| 5 | 136 | 2 | 128 |
| 6 | 128 | 2 | 127 |

Every predicted list agrees with the delivery. Unequal priority
gaps exceed 0.000445. Free starts 1591005 and 1591024 with negative
probe orientation preserve all lists through 6. This is a conditional
one-step induction using the pp closes along that history. It does
not predict their future values from a ballot alone.

## 2b · Scope and replay

This demonstrates a shared response of two internal loop meters.
A surface explanation suffices. We have no independent conversion
to transverse distance, proper area, signal speed or gravity. No
single settlement contains all four preparations.

From the repository root the compact export suffices for the reader
and tests. The final command optionally rebuilds it from all original
archives. The [results](results.json) include all three manifest
digests, the export hash and the first responses by setting.

```sh
python -m model.candidate_laws.unison_thread.shape.pair.read
python -m pytest -q model/candidate_laws/unison_thread/shape/pair
python -m model.candidate_laws.unison_thread.shape.pair.export ../runs/thread-pair-159
```
