# Do the ordinary signs favor the full free turn?

**Yes, against the two specified shorter turns.** On each of the
six reserved L1 Latch openings the full turn gave the higher joint
log score for the first active read. The comparison uses the ordinary
sharp analysers. No analyser rotations, paired interventions or
detector uniforms enter the forecast.

[Plan](RETURN_PLAN.md) · [First-read probabilities and signs](native.json) ·
[Reader](native.py) · [Checks](test_native.py) ·
[Earlier deliveries](../windows/held.json.gz) · [Reserved deliveries](fresh.json.gz)

## 2a · What the observers can check after delivery

Each receiver can compare the first signs and appointments of all
80 homes after settlement. Count each reading once. Predict all signs
from the supplied port and analyser conventions and the delivered first
visits, offer pairs and load comparisons. Withhold all signs, closes,
loop reports and subsequent records. The two alternatives change only
the free turn before the first encounters. The comparisons condition
on the same first transfers, which precede these signs.

Each score difference is the natural log probability of the recorded
joint outcome at the full turn minus its log probability at the
alternative. Positive values favor the full turn.

| First active read | Signs | Strict pairs | Other singles | Gain over zero turn, nats | Gain over $0.2T$, nats |
| --- | ---: | ---: | ---: | ---: | ---: |
| Earlier 202612919–924 | 154 | 24 | 106 | 8.420 | 4.615 |
| 202612925 | 23 | 3 | 17 | 3.141 | 2.300 |
| 202612926 | 29 | 4 | 21 | 0.909 | 0.276 |
| 202612927 | 26 | 1 | 24 | 1.532 | 0.883 |
| 202612928 | 30 | 3 | 24 | 2.868 | 2.710 |
| 202612929 | 26 | 3 | 20 | 2.920 | 1.943 |
| 202612930 | 23 | 4 | 15 | 3.790 | 3.491 |
| **Reserved total** | **157** | **18** | **121** | **15.160** | **11.603** |

On the earlier opening 202612924 both shorter turns scored better,
by 0.678 and 0.869 nats respectively. All starts are retained. On
the reserved openings the full model's conditional expected advantages
were 16.191 and 11.017 nats, obtained by summing the relative entropies
of the predictive tables. These expectations describe the detector
model. The observed advantages come from the actual signs. The
unpaired singles contribute 12.751 and 9.746 nats of the observed totals.

## The joint reading

For a fraction $f$ of $T=\pi/(6\ln 3)$, the supplied [free turn](../../../unison_spindle/law.py)
leaves the axial triplet component fixed and multiplies its transverse
part by $\exp(-i f\pi/6)$. The doublet phase has the additional frequency
factor $(3+\sqrt5)/2$. Start the two normalized columns at the first
triplet and first doublet basis vectors.

For the first offers $l,h$ let $x=(l+h)/2$ and $z=(l-h)/2$.
The incoming angle is $z\sqrt{(1+1/(x^2+z^2))/3}$. With zero gain
the comparison uses just this angle. With unit transfer of either
sign, the outgoing turn $z/\sqrt3$ precedes the incoming link
rotation on the same port. Reverse both angles for the oppositely
directed hand. Compose all turns in the recorded local order,
exchanging the two columns of one hand with those of the other
whenever the gain is nonzero.

The [Latch rule](../../law.py) pairs the two incoming labels at
each strict repair and changes the sign of their joint doublet
component. Track both labels through every subsequent exchange.
If their final columns are $A$ and $B$, their joint amplitude
matrix is

$$
M=\tfrac12 A\begin{pmatrix}1&1\\1&-1\end{pmatrix}B^\mathsf{T}.
$$

For each ordinary analyser take the plus projector onto
$(e_0+q e_3)/\sqrt2$, with $q=1$ at even addresses and $q=i$ at
odd addresses. The minus projector is its complement. The probability
of a joint outcome with projectors $P,Q$ is
$\|P M Q^\mathsf{T}\|_F^2$. Score this pair once. For a single,
apply the selected projector to the sum of its columns divided by
$\sqrt2$ and take the squared norm. Distinct groups factor on this
opening because the strict pairs form a matching and all the port
turns preserve the two sectors.

The tests reconstruct every probability again with the other legal
ordering, separate comparison and link matrices, and the two local
marginals plus the joint plus probability. Repacking just the first
contacts and reversing every reported sign leaves all forecasts fixed.

## 2b · What the clock comparison leaves open

The readings distinguish the accumulated phase against the two
specified rivals. They leave open where and during which part of an
itinerary it accumulated. An apparatus giving the same turn before
the encounters gets the same score on a flat background. These
readings alone establish neither a transported proper duration nor
gravity. The [controlled pair experiment](PLAN.md) asks a separate
question about the placement of the free turn.

~~~sh
python -B -m model.candidate_laws.unison_latch.light.reciprocal.native
python -B -m pytest -q model/candidate_laws/unison_latch/light/reciprocal/test_native.py
~~~
