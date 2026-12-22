# Matching twenty homes from a single common sender

**Two observers can agree which contact a moving sign took, even
after independently renaming every home except its sender.** A
four-home pattern inferred from the polarization readings fixes the
registration. With the sender alone there were six maps. The five
alternatives would change at least 15 of the last 24 first departures.

This result uses a common three-turn dictionary. Two changes outside
that family give better fits to the archived outcomes. A [separate
direct comparison](INCIDENCES.md) tests both and recovers the local
assignments without requiring them to agree in advance.

[Reproduce](registration.py) · [Free releases](../frames/FREE.md)
· [Four marked homes](TETRAHEDRON.md) · [Direction control](DIRECTIONS.md)

## 2a · What arrives at the two detectors?

Use the existing [first 96 releases](../frames/launch.json.gz)
and [next 48](../frames/second.json.gz). Start opposite signs at
0 and 13, reversing them on alternate releases. Give every home
reserve 8.5, blank contacts and the upper preparation $e_4$.
There is no scheduled route. Each holder counts its ready replies
through departure or the shared strict meeting. The receiving
holder starts on the following question. Each strict meeting gives
two terminal phase answers. The answer at the opposite endpoint
reads the incoming sign. Score phase 4 against everything else.
The twenty homes can compare their delivered reports after settlement.

| Releases | Holder questions | Ready ticks | Tag 4 | Forecast total |
|---|---:|---:|---:|---:|
| First 96 | 28,389 | 22,350 | 124 of 192 | 117.00 |
| Next 48 | 11,735 | 9,209 | 54 of 96 | 57.93 |

The counts sum over both carriers. A joint question can occur on
both lists. They are no measure of simultaneous elapsed time.
These are archived simulated answers. Both archives had already
been studied. All splits below are retrospective.

### Inputs, prediction and blind checks

Convert a question index to its participating homes and the setting
at the holder's end. Rename the homes. Use no port numbers or
simulator probabilities in decoding. The first release of each set
reports all 30 contacts before cancellation. Every subsequent
report must use those contacts. Keep the local setting sense, the
approved moves and holds and the meeting setting. Failed replies
are included in the clock counts. No phase or work answer enters
a path forecast.

Take three **unassigned** measured matrices from the
[baseline and three insertions at 0](../frames/AXES.md). Use the
[earlier calibration](../frames/FREE.md) of the input column $x$
and detector row $y$. These are supplied across homes along with
the convention for local positive and negative settings. For each
assignment of the matrices to the contacts predict

$$
 P(4\mid\text{prefix})=(1+yH_m\cdots H_1x)/2.
$$

Here an inverse turn is used for the opposite local setting. This
prediction assumes all homes use the same upper frame. The
doublet filters and the strict sign are scalar in this preparation.
Consequently the two final phase bits are independent conditional
on the earlier records, even though the two paths are related.
No later events are used to select a release.

## 1 · Which assignments survive?

First consider all 60 assignments with one of each turn at every
home and the same type at both ends. They are enumerated from the
[unlabelled contacts](TETRAHEDRON.md). No assignment at 0 is fixed.
Choose by conditional log likelihood on the first 96 pairs. With
the same anonymous names across panels, freeze the selection and
score the next 48. The tag-4 probabilities from this selection
agree with the stored simulator check values within $10^{-10}$
when unblinded.

| Comparison against selected assignment | Deficit in natural log units on the next 48 pairs |
|---|---:|
| Nearest of the other 59 | 13.725 |
| Nearest of the 30 with reflected four-home pattern | 24.801 |
| Nearest of nine others with all three local names at 0 fixed | 28.383 |
| Average probability over assignments separately for each tag, conservative gap | 16.390 |

The last comparison uses the likelihood upper bound below for
the pooled forecast. It forgets the persistent assignment. Its mean
squared probability error is .23135 against .16059 for the selected
map. Averaging **whole release likelihoods** over a common unknown
map is a different comparison.

For a conservative within-family test use the uniform mixture $M$
of the 60 **whole-panel** conditional likelihoods. Clip each
forecast in that mixture to $[10^{-10},1-10^{-10}]$. For assignment
$c$, form an upper bound $U_c$ on the product of observed-bit
probabilities by adding $10^{-8}$ per bit, capped at one. The bound
assumes at most that absolute prediction error for each conditional
probability, including calibration. This is a numerical allowance,
not measured uncertainty of a physical preparation.

If $c$ is true, the conditional expectation of $M/U_c$ is at most
one by summing the normalized mixture over all answers. Dropping
$c$ at ratio above 200 therefore has false exclusion probability
at most .005 per fixed panel under the stated conditional model.
This bound does not cover a search across analyses. Each panel leaves
just the same single assignment. The least log ratios among discarded
assignments are 19.05 and 9.63, both above $\log 200$. This controls
exclusion of a true member. It gives no probability that the family
is correct. In fact changing one contact at a time, allowing repeated
types at a home, improves the combined log likelihood by 2.638
on 9–18 and 2.189 on 14–19. These are the only improvements among
the 60 single-contact alternatives. The [three-panel test](INCIDENCES.md)
separates them on new settings.

## 2b · Turn the contacts into comparable bearings

Compute cyclic orders from the pentagons. The less frequent parity
of the ordered triple occurs at four homes. After unblinding, the
set is **4, 9, 12, 15**. It is unchanged by reversing the convention
for all cyclic orders, or by a common permutation of the turn names.
Twelve proper rotations of the contact graph preserve the set.
Every reflection moves it. Independent odd relabellings at different
homes would remove the shared premise.

For the [three-mode bearing convention](../../README.md), let
$d$ be contact distance and $G$ the cosine matrix of the directions
$n_h$. Its entries at distances 0 through 5 are

$$
 (1,\sqrt5/3,1/3,-1/3,-\sqrt5/3,-1).
$$

The checker verifies $AG=\sqrt5G$ and $G^2=(20/3)G$ by integer
identities on the reported adjacency $A$, separating the rational
and $\sqrt5$ coefficients. The trace is 20. Thus this is a
rank-three Gram matrix. Direct diagonalization also matches
the first three nonconstant modes. The angular interpretation
is supplied. No measured physical radius is required for these
comparisons.

The four directions of the marked set $T$ have mutual cosine
$-1/3$. For any unit direction $n$ their projections sum to
zero and their squares sum to $4/3$. The **third** moment distinguishes
the three neighbours of the sender,

$$
 B(n)=\sum_{t\in T}(n\cdot n_t)^3,\qquad
 B(n_1)=-8/9,\quad B(n_4)=8/9,\quad B(n_6)=0 .
$$

Thus even the direction with zero third moment is identified.
A second check uses the distances from 0 to the four marked homes,
which are 1, 2, 3 and 4 in some order. Sort the marks by these
distances. Each home has a distinct ordered list of four distances
to them. These are also four projections onto a common frame, since
$G=(3/4)G_{:,T}G_{T,:}$. The ambiguity under a common change of
spatial coordinates cancels in the comparisons. If the sender itself
is a mark or its antipode the ordering fails and three possible
rotations about that direction remain.

### Independent names on the second archive

Give all homes new unrelated names in the second archive. Match
only sender 0. Home 13 is its unique antipode and adds no constraint.
All six graph matches fixing the sender are enumerated. For each
transfer the first panel's assigned turns to the candidate matching.
Using the first 24 releases of the second archive, choose the best
map. Its lead is 13.406 log units. On the remaining 24 releases
its lead is 11.396. It predicts 27.18 occurrences of tag 4, with
26 observed. Conditional on the first archive's chosen assignment
being correct, the same mixture test on these six held predictions
leaves one match. This reuses the second archive. Its evidence
cannot be multiplied by the preceding 48-pair result.

Only then compare with the discarded names. All twenty matches
are correct. Among the 24 held departures from 0 all three bearings
occur. Changing the map changes 15 to 24 bearing reports. These
are recovered directions of observed departures. There is no
prediction of which random departure occurs next.

A common internal marking of a finite contact sphere explains
this alignment. It cannot by itself establish an absolute spatial
handedness, Lorentz symmetry, a physical torque or the radius of
a three-dimensional interior. The [test of a spatial turn](VECTOR.md)
and the [loop comparison](../frames/CHART.md) directly test two
stronger interpretations.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.registration
~~~
