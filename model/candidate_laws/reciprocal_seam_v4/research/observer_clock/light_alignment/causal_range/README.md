# Can an echo locate the charge?

**Two sets of launch observers distinguish all 349 pairs of
addresses tied by the pulse and electric positions. The
first changes in return probability reverse order for
61 pairs.** The agreement concerns which mark was enabled on a calibrated
tree. Assigning the same depth order to both sets of arrival
times fails.

There is also a constraint on any proposed position map.
A one-count message in each direction puts neighbouring
endpoints at most one light count apart if they are local,
stationary and share the chosen signal clock. Even with
those endpoints placed freely in three dimensions the
charge reacts too weakly to a phase gradient to interpret
its work as the rest energy of a single free branch.

[Fixed comparisons](PLAN.md) · [Second receiver](SECOND.md) ·
[Neutral returns](echo.py) · [Charged signals](SIGNAL.md) ·
[Replay](experiment.py) · [Tests](test_causal_range.py) ·
[Scalar implications](CausalRange.lean)

## What do the clocks record?

Use the reciprocal chart of Level 4, run
`20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The chart supplies the addresses and contacts. These are
calculations on fresh preparations. No archived detector
sample enters. Count each observer's continuing appointments
from its own release, including waits. The comparison
supplies a matching of those counts.

Use the 5111 active holders in the
[work comparison](../return_field/README.md). The pulse
corner averages leave 1015 pairs tied, the rounded electric
positions 357. There are 200 groups of coincident readings
on both instruments, each with a single pulse respondent
and one or more silent neighbours or descendants. Together
they contain 261 silent addresses.

For each group take either of the two outside neighbours
as launcher on separate copies. Enrol only the edges of
the group and the link to the launcher. Use the seam list
as the contact priority on that tree. Use the
[v4 neutral exchange](../../../../dynamics.py) with one
colour 4 at launch, vacancies elsewhere and zero flux.
Keep the same tree for every candidate mark. In each
experiment one target applies a phase to its own colour 4
at selected count boundaries, following that count's
contact or wait. All other targets do nothing. A blank
omits the phase. This supplied mirror can require work.
It receives no trigger in flight. Its schedule requires
the release correspondence.

On fresh copies the launcher reads only whether the colour
is home at stop n. Compare the first stop whose probability
differs from blank and separately compare all probabilities.
A first change in a probability requires repeated trials.
It is not the first detection in a single run.

| Mirror | Stops | First changes distinguished | Full records distinguished |
| --- | ---: | ---: | ---: |
| Sign at every count | 24 | 109 | 110 |
| (3+4i)/5 at every count | 24 | 344 | 345 |
| Same phase at every count | 48 | 345 | 346 |
| Same phase on odd counts | 48 | 345 | 348 |
| Same phase at 1, 6, 11, … | 48 | 306 | 349 |
| Other launcher at 1, 6, 11, … | 48 | 302 | 349 |

The last comparison uses the [withheld observer](SECOND.md).
For every pair the largest difference across the 48 stops
exceeds .0804 for the lower-address launcher and .0401
for the higher, above the withheld .01 criterion. The two
first-change orders agree strictly on 233 pairs and tie
on 35. Switching launchers loses 12 distinctions, gains
eight and reverses 61. Different paths and changed contact
priorities can change the order even on a fixed tree.

For example, observers 401 and 494 can distinguish the
seven targets 288, 290, 291, 480, 481, 482 and 483.
Their first changes in that order are 19, 16, 19, 10,
10, 4, 10 and 32, 20, 24, 16, 16, 8, 16 respectively.
The full records distinguish 480 from 481 at either
launcher. This resolves a mark on the same addresses
that affect the [charge purchase](../joined/README.md).
It does not show that the colour follows that charge.

On a matching the single colour evolves by
(I+i Swap)/(1+i), where Swap exchanges the active ends
and fixes all waiting addresses. For a phase with
denominator d the program carries integer real and
imaginary numerators over ((1+i)d)ⁿ. It checks the
denominator (2d²)ⁿ of every probability against the
total and compares with the direct matrix exponential
of each registered generator. A leaf waiting an even
number of phase applications between visits cancels
a permanent sign. This explains why a blank can be
indistinguishable from an enabled mirror.

For one unknown target per group and exact predicted
templates, read each of the 48 stops on 21000 independent
copies for each launcher. The chance of any absolute
frequency error reaching .019 is at most
2 × 48 × 400 exp(−2 × 21000 × .019²) < .01.
The closest template in maximum absolute difference is
then unique. This is a prospective count budget for
identity, without calibration errors. It does not resolve
arbitrarily small first changes.

## Can any local ruler fit the charged response?

In the [charged signal test](SIGNAL.md) every one of
13574 ordered neighbouring pairs can carry a signed
choice in one matched count. Use a common optical chart
in which the signal speed limit is one, with time in
the counts used by the work and kick readers. Allow the
release readings at i and j an unknown offset b. Assume
that the preparation, controller and final readout allow
this causal comparison on the same endpoints as the
low-energy experiment. A stationary separation D must
obey D ≤ 1+b and D ≤ 1−b. Hence D ≤ 1. This argument
needs neither a global clock nor equal release times.
If each receiver can move at most one unit between its
two readings, separation at the respective releases
is bounded by two instead.

Let Xᵢ be the proposed position of an address at release.
Let pᵢ be its probability and oᵢⱼ the probability of the
odd transported result on one link. For every purchased
input, the [work curvature](../impulse/BOUNDS.md) has trace

    K = g Σ_links |Xᵢ−Xⱼ|² (pᵢ+pⱼ−2oᵢⱼ) ≤ 3g Dmax².

The bound follows by dropping the odd result, using at
most three contacts per address and summing pᵢ to one.
It also holds for a single coordinate or any radial
distance that changes by at most the link length.
It covers arbitrary field occupations and label mixtures.

Suppose the measured work E above the fixed base is the
energy at rest, and the kick reads the curvature of that
same branch with squared energy E²+|q|² to second order.
Differentiation requires E K = 3 for the trace or 1 for
one Cartesian axis. A radial phase needs the additional
hypothesis that it measures a local unit gradient.
For E in the accepted band, use its upper end h.
The same upper bound applies to h times the mean K.
A mixture of such rest responses would require at least
the corresponding value for that product.

| Rate g | Credit h | Trial price below | Static E K at most | Moving E K at most |
| --- | ---: | ---: | ---: | ---: |
| π/4 | .218 | .21541 | .514 | 2.055 |
| π/8 | .185 | .17767 | .218 | .872 |

Thus even the moving bound misses the three-axis target.
At π/4 the trace requires some step of length at least
√(3/(3gh)) > 2.416. One axis requires more than 1.395.
At π/8 the lengths exceed 3.710 and 2.142 respectively.
Changing units consistently cannot fix a dimensionless
discrepancy. If the reported position may instead lie
within radius a of each stationary signal endpoint, the
trace at π/4 requires 1+2a ≥ 2.416. This is a necessary
aperture under the other assumptions.

The collective work switch may have no local realization
on this clock. A detector can also read a distributed
excitation, or a phase gradient can change internal
energy. The comparisons exclude the joint local
interpretation on the stated domain. They supply neither
a proper metric for the observers nor an electron mass.

## Can a calibrated guide supply the missing length?

The [tagged returns](../../../../openwave/row_26/priority_echo.md)
on the isolated 200-holder guide determine additive travel
times. The [compatible stops](../../../../openwave/row_26/relay_slice.md)
match local records of the same charge. All 199 contacts
belong to the active graph here. The releases differ.
The [transfer test](guide.py) asks how large a common
link bound would have to be if the isolated travel
readings were straight separations in the open network.

Use the five-write priority calendar to recover the
waits dᵢ. The length from j to k including waiting for
service is (5(k−j)+dⱼ−dₖ)/2. Also compare the rule that
counts one unit per link and charges the waits to
processing. Check every pair against the triangle
inequality along all open paths.

| Guide reading | Pairs exceeding one unit per open link | Least possible maximum link length |
| --- | ---: | ---: |
| Including service waits | 19876 of 19900 | 337/14 |
| One unit per guide link | 18239 of 19900 | 68/7 |

Observers 3922 and 1463 occupy slots 45 and 113 with
waits 1 and 4. Their guide readings are 168.5 and 68.
Only seven open contacts suffice along 3922, 1441,
1452, 1455, 1453, 1450, 1461, 1463. The path gives
both lower bounds in the table. This uses a separate
two-way message comparison on each link. It makes no
claim about transmitting the same quantum label along
the whole path in seven counts.

The bounds are sharp for extension of a scalar reading.
Let L be the largest ratio of guide separation to
shortest open hop count D over the 19900 pairs. At each
holder x assign the minimum of Xⱼ + L D(j,x) over guide
holders j, where Xⱼ is the guide coordinate. At any
guide holder the self term wins or ties by the definition
of L. Across each link every term changes by at most L,
so the minimum does too. The replay verifies every pinned
value and every link by integer shortest paths from a
single auxiliary origin. It allows coincident readings.

Neither calibration can be carried over as a straight
distance in units of one charged signal count. A length
along a curved guide, a processing delay and different
clocks on the two constructions remain possible. The
test preserves the measured return times on the guide.

## Replay

From the repository root with the model environment, run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.causal_range.experiment
```
