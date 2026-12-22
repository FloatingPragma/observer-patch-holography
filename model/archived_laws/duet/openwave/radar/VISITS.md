# Which homes appear together on a return?

**One observer can reconstruct all the contacts without receiving
an ordered route.** The [finite proof](FORCED.md) uses just 30 sets
of visited homes. There is also a way to read continuous response
strengths from the frequencies of pairs of visits, before imposing
any contact threshold.

[Visit lists and weights](flags.json.gz) · [Statistical reader](visits.py)
· [Measurements](visits.json) · [Resistance proof](Visits.lean) ·
[Exact predictions](bridge.py) · [Results](bridge.json)

## 2a · One report to home 5

Use the [two blocks of 4,096 consecutive returns](../energy_clock/LANDMARKS.md).
These are simulations of the three-spare preparation at A. Home 5
starts with an extra half. At each next recipient follow the next
payment out. A report ends on the first payment of the chain back to 5.
Every home on the chain can mark its own visits. This identifies
a sequence of shared events even when several halves meet. It cannot
then identify a particular half.

The original simulation used the contacts. We regenerated its
projected history from the same seed and checked both blocks against
the prior steps, waits, mergers and landmark counts. To the decoder
give just one bit per other home per report, set for **any** visit.
It gets neither the contact table nor arrival order, distances or
work values. For the weighted calculation give one more number for
the whole report. The original [profile reader](../energy_clock/PROFILE.md)
used target-specific stops and the contact shells. Here the decoder
can ask about *any pair* after the report has closed.

### Correct for recipient readiness

On a reserve offer from the current sender that the sender answers
ready, the recipient is uniform among the three neighbours before
its answer. With recipient ready probability $p$, multiply the
weight by $r/p$ on payment or $(1-r)/(1-p)$ on a wait. Use the
previous instrument setting $r=24/25$. Start at one and include
the final payment back to 5. Payment prices and waits are needed
to compute this number at the participants. The unweighted checks
discard it.

The weighted mean of a report has the law of a uniform walk for
its sequence of visited homes. At each marked question the two
likelihood ratios change the success probability to $r$ for all
recipients. Earlier payments can change prices, but at each retry
the destination is again uniform. Both processes terminate almost
surely by the bounded positive probability of a route back to 5.
Summing over terminating reports proves normalization and the visit
identity conditional on the entire preceding history. A ratio of
sample totals need not be unbiased.

Unlike the shorter target stop, the second moment requires a
bound through a whole return. For $i\ne5$ let $T_i$ be the expected
number of uniform steps to 5. The integer check solves
$3T_i-\sum_{j\sim i}T_j=3$, $T_5=0$, $\max T_i=35$. Use
$B_i=1+T_i/10$, with 4 at the initial sender and 1 on closure.
For every possible allocation of the other two halves to neighbours,
the code checks by rational interval bounds

$$
 \frac13\sum_{j\sim i}
 \left(\frac{r^2}{p_j}B_j+\frac{(1-r)^2}{1-p_j}B_i\right)<B_i .
$$

The expression is convex in each $p_j$. At least one half remains
at the sender before payment, limiting the others to two among all
three neighbours. The smallest verified slack exceeds .0227. Iteration
and the nonnegative limit bound the mean squared weight by 4. The
sample mean weight is .99856 and its mean square is 1.29407.

## 1 · Distances in a response network

For a nonempty target set $B$ away from 5 let $c_B$ be the weighted
probability of reaching it before returning. On the unit-conductance
contacts the chance of reaching 5 before $B$ is harmonic in the
interior, with boundary values 1 at 5 and 0 on $B$. These are also
the unit voltage boundary data. One step from 5 averages the three
outgoing drops to $c_B$. The current is $3c_B$, so the resistance to
the joined targets is $R_B=1/(3c_B)$.

For two distinct targets let $X=R_{\{j\}}$, $Y=R_{\{k\}}$,
$R_*=R_{\{j,k\}}$, and let $D$ be the unknown resistance between
$j$ and $k$. Split unit current, sending a fraction $s$ to $j$ and
the rest to $k$. The quadratic energy is

$$
 sX+(1-s)Y-s(1-s)D.
$$

Indeed the current is the linear combination of the two unit flows
and their difference has energy $D$. When the outlets are joined,
the voltages coincide. This minimizes the energy over the split
and the fractions are nonnegative by the harmonic maximum principle.
The [finite calculation](Visits.lean) gives
$X-R_*=(1-s)^2D$ and $Y-R_*=s^2D$. Therefore

$$
 \boxed{ R_{jk}=\big(\sqrt{X-R_*}+\sqrt{Y-R_*}\big)^2. }
$$

The new information in $R_*$ is how often **at least one** target
appears. It is lost if one keeps only separate visit frequencies.
This is a resistance, with no assumption that it measures physical
range. The [contact Green theorem](../../../../../Lean/Screen/DiscreteCoulombGreen.lean#L619)
and the [paper's cell calculation](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1473)
motivate the following separate L0 inversion.

## 2b · The map and the signed work predicted from it

Let $P$ project onto constants and $J=I-P$. At the population values
the mean-zero Green matrix and contact Laplacian are
$G=-JRJ/2$ and $L=(G+P)^{-1}-P$. This follows by centring
$R_{ij}=G_{ii}+G_{jj}-2G_{ij}$. With sample estimates, classify
an off-diagonal pair as a contact if $-L_{ij}>1/2$ in the declared
unit-conductance normalization. Compare $G(e_{13}-e_0)$ across
each contact **before** making this binary decision.

| Input | True contacts out of 30 | Extra contacts | RMS error in signed work |
|---|---:|---:|---:|
| All weighted reports | 30 | 0 | .01087 |
| First 4,096 | 30 | 0 | .01599 |
| Last 4,096 | 30 | 0 | .01667 |
| Unweighted flags | 30 | 0 | .00782 |
| Same weighted marginals with independent visits | 0 | 0 | .24693 |

The measured work comparison is the [six-route dipole](../DIPOLE.md).
The largest absolute error on the weighted estimate is .02418 rounded
up. The weakest inferred true contact has strength .8951, the strongest
other pair .0858. Taking the three nearest neighbours by resistance
also gets all sixty directed choices right. Unweighted flags happened
to give smaller errors here. Only the weighted profile has the uniform
walk implication above. These are comparisons on existing data with
correlated errors. The disjoint blocks are parts of the same history.

### Bearings from frequencies alone

As a further check after seeing contact recovery, take the largest
ratio of successive positive eigenvalues of $G$ in descending order.
Keep the modes above the gap and normalize each home's row in these
modes to a unit vector. Use no threshold on the contacts. The weighted
sample selects three modes with a gap ratio of 2.433. It recovers all
20 antipodes. Compared with the [separate pulse bearings](../../geometry/ball.py)
the RMS error in the 190 cosines is .02730. The two blocks give .03600
and .03430 and both select three modes. The product control selects
18 modes. This tests a specific angular decoder. It does not count
physical dimensions by itself.

### Exact finite prediction from the 30 witnesses

Use the [forced map](FORCED.md) in place of the statistical estimate.
The [executable](bridge.py) takes its adjacency $A$ and computes the
lowest nonconstant band of $3I-A$. Its eigenvalue is $3-\sqrt5$
with multiplicity three. The band projector has diagonal $3/20$.
Normalizing its entries gives all 190 angular cosines of the separate
pulse chart, including $\sqrt5/3$ for adjacent homes. Pairing the
bearings gives the [midpoint radius](../../README.md) in that dictionary.
The angular calibration and the two-half interpretation are supplied.

The same inversion on the forced graph gives the mean-zero potential
with values $7/12,1/4,1/12$ and their negatives. All 30 predicted
differences match the six-route signed bills **exactly**. That comparison
uses equally weighted opposite-pole paths and separate charge probes.
It does not apply to an arbitrary single history. A [single written
edge](../energy_clock/WEIGH.md) gives 1 on 0–1 where the potential
alone predicts $19/30$. The circulation survives.

The finite map, its angles in the declared chart, and this work
prediction are established on their stated domains. A common radial
unit, the force as a function of physical separation and an independent
absolute coupling remain open.
