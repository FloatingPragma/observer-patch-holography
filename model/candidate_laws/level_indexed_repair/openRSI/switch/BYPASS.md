# Predict six receipt intervals at 12 from three issue dates and a loop

**2a and 2b · Level 202, q97, seed 1477, [preparation B](GAPS.md#the-record).** Observer 12 can withhold every receipt duration. To predict the six intervals in the [return test](RETURNS.md), request three **issue** dates at 12 and local measurements on a path from 27 to 25 avoiding 12. The estimate is exact up to one common difference in travel time around the loop. The words supply the measured event matches. The calibrated dates and the bound on that difference remain physical premises.

One direct clock test already fails on the first link. A constant positive time price for each kind of entry cannot give a constant delay on the first three payments from 27 to 44.

## The measured paths

Set $X=27,Y=12,Z=25$ on the twelve-buyer continuation when 18 has 57 receipts. Each direction uses its own payment ordinals after the cut. The [reader](bypass.py) checks every matching event on this six-observer circuit in the [source books](../../experiments/tidal_shape/loops/source.json.gz). The shortest mutual contact path from X to Z avoiding Y takes four links. Use

$$
 X\to44\to67\to42\to Z .
$$

| Contact in path order | Forward payments | Reverse payments |
|---|---:|---:|
| 27 to 44 | 37 | 30 |
| 44 to 67 | 30 | 23 |
| 67 to 42 | 24 | 24 |
| 42 to 25 | 24 | 30 |
| 25 to 12 | 30 | 37 |
| 12 to 27 | 37 | 37 |

At Y, use the issue to Z and then the issue to X just after receipt 184. These are both ordinal 11 to the respective peers. Read the later issue to X after receipt 200, ordinal 17, for a calibration of the unit. Their recipients record Z126, X134 and X150. All Y receipt numbers here identify events. Only the three **outgoing** dates are read at Y.

Assume a constant conversion per local clock over the measured intervals and a fixed, possibly directional, travel time on each link for the messages being compared. For each forward link of the four-link path, compare the first two departures and the first two arrivals. Equal converted gaps determine the next clock's unit starting from X. Likewise compare Y's two issues to X against X134 and X150. Each clock keeps its own origin. Use calibrated issue and receipt dates on one local scale at each station. A comparison using a very short reference gap needs a correspondingly precise clock.

## The loop formula

On each bypass link subtract the departure date from the arrival date for the first forward and first reverse payment. Let $F$ be the sum of the four forward values minus the four reverse ones. Local origins are still arbitrary. Write $v$ for Z126, $u$ for X134 and $L$ for the positive gap from Y's issue to Z to its issue to X after Y184. The four terms below outside F use the common unit established above.

For any row let $a$ and $b$ be the X and Z **issue dates** of the respective payments reaching Y at the two indicated receipts. A label such as X176 specifies the preceding receipt on the issuer's clock. The ordinal identifies the issue itself.

| Interval at Y | X credit before issue | X to Y ordinal | Z credit before issue | Z to Y ordinal |
|---|---:|---:|---:|---:|
| 184 to 186, reference | 133 | 11 | 126 | 10 |
| 226 to 228 | 176 | 27 | 159 | 21 |
| 244 to 245 | 194 | 33 | 175 | 26 |
| 247 to 248 | 198 | 34 | 177 | 27 |
| 250 to 251 | 201 | 35 | 181 | 28 |
| 253 to 254 | 203 | 36 | 183 | 29 |
| 256 to 257 | 206 | 37 | 186 | 30 |

Predict each duration D as
$$
 \widehat D=(b-a)+(v-u)+L-F.
$$

If the scaled local dates include arbitrary origins $o_i$, each forward-minus-reverse difference on $i\to j$ contains $2(o_j-o_i)$. Their sum contains $2(o_Z-o_X)$, precisely the origin term of $(b-a)+(v-u)$. Write $d_{ij}$ for the travel duration in a candidate common description. Substitution gives
$$
 \widehat D-D
 =\sum_{i\to j\text{ on }X\to Y\to Z\to42\to67\to44\to X}(d_{ij}-d_{ji}).
$$

Only **net** asymmetry matters. Individual legs may be asymmetric. A bound on its magnitude is a bound on the additive error of each prediction. All differences between the predictions cancel it. With absolute errors on the scaled date differences, add the bounds for $b-a,v-u,L,F$ and the net asymmetry. The scale errors must be included when bounding these differences. The six observations share the same calibration error.

**A second formula.** If the difference $H=(d_{YZ}+d_{ZY})-(d_{XY}+d_{YX})$ is known instead, the reference interval equals
$$
 D_{184}=(u-a)+(b-v)-L+H.
$$
The two subtractions now occur within individual books. This comparison needs a relative scale for X, Y and Z and no bypass origin comparison. With both H and zero net asymmetry, averaging the two formulas removes L.

## Bounds without any dates at 12

Even L can be withheld for an interval prediction. Assume zero net asymmetry. In Y's book the issue to Z comes strictly before the issue to X, so $L>0$. The first Z to Y payment after the cut starts after Z103 at date $b_0$ and arrives at Y155. The first X to Y payment starts after X104 at $a_0$ and arrives at Y156. These two receipts are in the opposite order from the target receipts. Fixed directional travel therefore gives
$$
 (b-a)+(v-u)-F < D < (b-a)+(a_0-b_0).
$$
For the upper bound use $b_0+d_{ZY}<a_0+d_{XY}$ in aligned dates. The origins cancel in the two differences. No local scale at Y is used. For the reference row, causal order separately gives $D>b-v$ because the exchange through Z is inside the interval. Use the larger of the applicable lower bounds.

On the control dates below these two strict endpoints equal each target duration minus and plus three. The interval is sharp there. Increase both directions of Y–Z travel by $\delta$, move Y's issues to Z earlier by $\delta$ and its receipts from Z later by $\delta$. The [reader](bypass.py) checks weak order at both $\delta=-3,3$ and strict order at zero. By linearity all six answers can move together by any $-3<\delta<3$ while every exterior date stays fixed. The two endpoint comparisons forbid any larger shift. The six durations must move by the same amount on that control.

## A check using the other returns

The direct estimates use the timed launches of the X and Z signals. There is also a prediction from the X return intervals. At Y184, Y200 and Y226, Y receives from X and pays 5 then Z. Z receives those payments at 126, 138 and 159 and pays 42 then Y. The returns reach Y186, Y202 and Y228. Under the same repeatable handling for those words, the three spans agree. Thus the reference interval determines the first of the six held targets. The [five control rounds](RETURNS.md) then give the other five by adding $R_y-R_{226}$, with all readings in X units.

The direct estimates need no handling law. They provide a test of the return method because the common loop error cancels in the comparison. On round 37, increasing the final response delay at Y by one and moving the arrival at X by one changes the return prediction by one while the directly inferred span stays fixed. This control preserves every directed travel duration.

## The failure of fixed entry prices

Between the first and second issues to 44, and again between the second and third, 27 records exactly the same word after the initial issue through the next one. Write a minus for an issue and a plus for a receipt.
$$
 (-46,+12,+44,+46,-12,-44).
$$
At 44 the corresponding two words are
$$
 (-67,-69,-27,+27),\qquad (+69,-67,-69,-27,+27).
$$
If each local entry advances the clock by a fixed positive amount depending on direction and peer, the two launch gaps are equal and the second arrival gap is strictly longer. In common units the three travel durations must obey $d_3-2d_2+d_1=w_{44,+69}>0$. This excludes constant travel for this pricing rule. A clock with waits that depend on the preceding history or a variable link can fit the order.

## Which information is necessary?

Run `python3 -IBS bypass.py`. The replay constructs artificial comparison dates respecting all 1,060 entries of the six books, with both directions on every circuit link taking 300 units. It changes the scale and origin independently in each book, keeping X's unit. With the receipt dates at Y withheld it recovers 667, 612, 609, 1215, 1212 and 1212 from the direct and return calculations. These numbers check the inference on a strict ordering witness. They have no physical unit assigned by the experiment.

As a control for cancellation, lengthen just 25 to 12 by one and shorten just 42 to 25 by one, shifting their corresponding arrival dates. The directed delays differ on two links but the net asymmetry still vanishes. Both predictions track the one-unit increase of all six durations. The independent [241-book comparison](../../experiments/tidal_shape/loops/ANCHOR.md) checks the issue-gap ambiguity on the full network.

The following perturbations of that witness each preserve the local word orders. They test the stated sets of measurements, leaving untimed contacts with the rest of the network free.

* **Remove the issue gap L.** Move Y's issues to Z earlier by one and Y's receipts from Z later by one. Both travel durations between Y and Z rise by one. All six target spans increase by one. Only one of the three issue dates read at Y moves.
* **Omit the bypass comparison.** Shift all dates at Z by one, and Y's receipts from Z by two. Both X–Y and Y–Z remain reciprocal. Every local duration read outside Y and all three Y issues stay fixed. The six spans increase by two. The change in the two directions on 42–25 is what the full loop detects under the zero-asymmetry premise.
* **Leave the net asymmetry free.** Move only Y's receipts from Z later by one. The net asymmetry changes by minus one. The six durations increase by one with every supplied date unchanged.

The operational ambiguity is a common shift of a specific set of durations. Resolving it on physical records requires a calibrated issue gap and a bound on the loop asymmetry, or another comparison such as an independent two-way travel difference. This establishes no absolute length, rotation or curvature from the order alone.
