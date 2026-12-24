# Can the receivers separate a flight from a local delay?

[Hinge Votes](README.md) · [Plan and follow-ups](CONTACT_MAP_PLAN.md) · [Contact recovery](CONTACT_MAP.md) · [Test](transit.py) · [Releases](transit.json) · [Checks](test_transit.py)

**The first nonlinear interaction changes the wave without moving the hand.** In the four preparations below the readers predict the joint response before making that release. A separate timing argument limits what they can attribute to travel. The final law remains open.

## 2b · Timing a complete exchange

At a given pair of consecutive local versions consider the transfers from a sender's complete group to the next complete group at each neighbour. Work in any proposed calibration of the events to comparable units. Let $e_i$ be the time assigned to the outgoing event at $i$ and $a_j$ the time of the next complete receipt at $j$. Allow each home its own delays and changing rates. If the three sends share an event and the three arrivals are read only as one group, every measured difference has the form

$$
T_{ij}=a_j-e_i.
$$

This interval can include waiting at the destination. The same equation with new endpoint terms holds on subtracting any delay common to the outgoing ports of one home or to the incoming ports of another. Even averaging opposite directions leaves only $(a_i-e_i+a_j-e_j)/2$. The [earlier two-home comparison](CONTACT.md) gives distinct positive processing and transit durations with the same records.

This counting argument covers a whole connected nonbipartite patch with $N$ homes of degree three and both directions observed. Make a separate copy of each home for sending and receiving. Join send copy $i$ to receive copy $j$ on each directed contact. The resulting graph is connected because an odd cycle supplies walks of both parities. The times on a spanning tree determine every endpoint potential up to a common shift. Thus $3N-(2N-1)=N+1$ independent linear comparisons remain. Every one vanishes for these intervals, including after any change of the source. Equivalently, on a six-home ring with alternating senders and receivers, subtract the two outgoing intervals of each sender in cyclic order and sum. All six terms cancel.

On Levels 0, 1 and 2 the [control](test_transit.py) varies the endpoint times, adds a delay to every send of home zero, then delays only one direction on one side. The first two comparisons cancel. The third is detected. Port-specific processing or waiting could imitate that last change. Measuring individual arrivals before grouping or calibrating an independent propagation observable would test a different premise. This algebraic limit applies to timing assigned to the grouped exchanges. It says nothing about a particular flight time hidden by the grouping.

## 2a · A change in the wave

Use the [four preparations](STOCK.md) on Level 2. At a fixed signing put $a,b,c,d=14,56,24,23$. Write $\delta f=f_{ab}+f_{cd}-f_{ad}-f_{bc}$. At the full reference this is the derivative of the mean of $f$ for a probability transfer to the first two pairs from the last two. Match contacts by the ordinary chart in this separate test. Each receiver measures the square of the norm of the three incoming words on a side. Take the same alternating difference around every six-home ring, using both choices of senders. These are contrasts of measured squares. They have no timing units.

Through version five the distribution of each incoming column is unchanged, so all these derivatives vanish. Before releasing $ab$, each home takes only its own waves through version five on $cd,ad,bc$. By [the column comparison](CROSS.md) it can predict every one of its $ab$ inputs as $ad+bc-cd$. Reconstruct the two retained words per row from that predicted prefix. Apply the local reflection once more and predict the entire reply. Verify the three words received at the other end of every contact on the withheld joint release.

For comparison, predict $ab$ by adding the **outgoing** words from $ad$ and $bc$ and subtracting those from $cd$. Keep this calculation on the full integer lattice. Square the linear prediction after the same detector rounding as the measured $ab$ words. Subtract that square from the measured square. This removes the part that squaring a linear wave would produce by itself.

Why can the two predictions differ? At a sender let $X_i$ denote one incoming column, $A$ the sum of all three, $B$ the sum of the retained columns and $s$ the ratio of the local square to its launch value. After undoing the outgoing sign the reply is

$$
Y_i=Z-X_i,\qquad Z=\frac{2(A+s B)}{3+2s^2}.
$$

The inputs including the retained words satisfy the linear comparison exactly at this send. For a common $s$ the same holds for the unrounded reply, with at most two lattice units of error per component after rounding. The [calculation](transit.py) fixes the last coefficient at the $cd$ value in all four calculations to test this. With the actual coefficient, $\delta Z$ can differ from zero even though $\delta s=0$. Each affected sender contributes the same extra vector on its three replies after alignment. In a difference of two squared replies its own square cancels, leaving the cross term with the difference of the two linear predictions. This gives a way to resolve the interaction beyond a sum of endpoint terms.

### What the receivers measured

Use signings from pilots 14171204 through 14171212 with $ab,cd,ad,bc$ in the [receipt](transit.json). The first two motivated the interference check. The third and subsequent signings test the forecast. At each signing the local calculation predicted all 2,880 withheld integers. Simply adding the outgoing waves failed by more than two lattice units at exactly senders 2, 5, 13, 14, 15, 33, 34 and 35. The hand at every home gave the same sequence on all four placements at that signing.

| Fractional bits | Directed columns with changed mean square out of 960 | Changed ring comparisons out of 300 | After subtracting the linear prediction |
|---|---:|---:|---:|
| 128 | 24 | 18 | 18 |
| 16 | 24 | 18 | 2 to 12 |
| 8 | 15 to 23 | 17 to 18 | 0 |
| 4 | 2 to 5 | 4 to 9 | 0 |
| 0 | 0 | 0 | 0 |

At full precision the same 18 comparisons change on every signing. A ring number in the receipt is twice its corner index plus the choice of sending parity, starting from the smallest incident home and following the side beginning at that corner. The two coarser positive signals at four and eight bits do not resolve a departure from the linear prediction by this test. The square is a wave reading. Its conversion to stress or travel time remains open.

## 2a and 2b · Equal mean angles with unequal entropy

On the two unit vectors uniform on the three external and two retained lanes respectively, the local update reflects in the direction $(\sqrt3,\sqrt2\,s)$. The angle parameter of the reflection is

$$
\theta(s)=2\arctan\big(\sqrt{2/3}\,s\big).
$$

It takes an input direction $\alpha$ to $\theta-\alpha$ before routing and rounding. Two such reflections on the same plane give a rotation by the **difference** of their parameters. Adding up $\theta$ as if it were the phase of a running clock requires a separate argument.

On the first six receptions all the mean ratios $s$ have zero response to each of the nine transfers. At version five the mean angles can respond since $\theta$ is strictly concave for $s>0$. Indeed the sign of $\delta\theta$ is opposite to the sign of $(s_{ad}-s_{cd})(s_{bc}-s_{cd})$ by integrating $\theta''$ over the two increments. The test verifies both signs by interval arithmetic on the exact executed ratios. Only the eight senders above respond, and every one changes sign between some two preparations.

**No function of all these mean angles, the mean square ratios through version five and the hand records determines the central journal entropy.** Here is an explicit pair of probability changes.

1. For each of the nine signings put its eight $\delta\theta$ values in a row of $M$ in increasing home order. Append one as the last entry of each row. At 256 bits [interval elimination](transit.py) gives $\det M<-2^{-175}$. Solve $M^T w=e_9$ for the last unit vector. The one-norm of $w$ is less than four. Expansion by cofactors checks both conclusions separately. The exact solution defines the probability changes. The interval computation certifies bounds on that solution.
2. Start with uniform independent signings and pairs, with either these nine signings or [all legal signings](WEIGHTS.md). Write $Z$ for the number of signings times 11,175. At signing $i$ change the probabilities of $ab,cd,ad,bc$ by $t w_i(1,1,-1,-1)$. Choose $t=\pm 1/(256 Z)$. All probabilities stay positive. Each signing keeps its weight, so the joint hand distribution stays fixed. The first eight equations cancel all changes of the mean angles exactly. Earlier individual prefixes keep their distribution. This uses the [same four placements](STOCK.md) at each signing.
3. At home 15 the visible mask counts are $1,5778,108,108$ in that order. The sign multiplicity is common to the four counts at any fixed signing. Since $\sum_i w_i=1$, the change in mean negative log reference probability is $t\ln(216/107)$. To get the entropy change subtract the relative entropy of the changed prefix law from the reference. Grouping by prefix cannot increase that divergence. The full divergence is at most the sum of squared probability changes divided by the original probabilities, using $\ln x\le x-1$. Thus
   $$
   0\le t\ln(216/107)-\Delta S_{15}
   \le 4 Z t^2\sum_i w_i^2 < |t|/4 .
   $$
   The entropy changes have opposite signs. The code also evaluates both finite changes directly for the nine-signing reference, pooling identical prefixes before taking logarithms.

In contrast the [two-column alarm at home 5](CROSS.md) changes in probability by exactly $t$. Joint records can distinguish the alternatives. This exclusion concerns the specified averages and hands. It leaves access to the individual waves, correlations, later measurements and other instruments open. A population identity can hold even when its change is too small to resolve in a finite sample.

## Replay

The [checks](test_transit.py) run four complete settled Hinge Votes releases for each of the nine signings. The [independent routing](kernel.py) verifies the seven groups used. The chart and measurement conventions are those of the [journal experiment](INTERFACE.md#replay). The reference weights are combinatorial. Pilot seeds select examples.

~~~sh
python -m model.candidate_laws.hinge_votes.transit
python -m pytest -q model/candidate_laws/hinge_votes/test_transit.py
~~~
