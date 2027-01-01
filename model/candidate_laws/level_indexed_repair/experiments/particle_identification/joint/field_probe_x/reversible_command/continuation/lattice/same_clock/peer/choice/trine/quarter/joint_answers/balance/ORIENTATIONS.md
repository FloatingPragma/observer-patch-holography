# Six settings test the sign weights at the junction

**2a · The buyer can check a source assumption.** On each of the [three mounts](README.md), six settings suffice to test whether the four arrangements of signs for each product at each split occur equally often. The buyer needs only the three receipts, including which door delivered each. Even **all 24** earlier settings without changing the sign assignments can miss a violation.

This is a retrospective test on the existing 64-instruction archive at each mount. Use fresh copies of a single distribution on the five permitted splits. The controller must be able to reroute the **initial signs** between pairs while leaving each pair's split in place. The writer already ran every resulting instruction. We assume this preparation control and a common input distribution across settings. There is no physical exchange of records postulated between the three pairs.

## What to record

The three signs are read from masks on the buyer's first three arrivals. In pair order the low three bits of their entries identify doors 5, 3, 4 at 1028 and 4, 3, 5 at 32674306. Take a product of each pair of signs as well as the individual signs.

| Signs supplied to pairs 1, 2, 3 | Settings |
|---|---|
| First, second, third | Straight 2, exchanged 1, new 110 |
| Second, third, first | Straight 3, new 110 |
| Third, first, second | New 111 |

Straight and exchanged are the two [earlier gate orders](../../README.md). The new numbers name the [three switches](README.md#replay). Put the answers back in the original order of the signs. For each setting check that all three individual means and all three pair product means vanish. These checks pass on **360 tables**, covering both poles of ten preparations, six settings and three mounts. This includes the two timing inputs that fail the separate [state tests](splits/README.md). A pass here certifies only the orientation weights.

## Why no imbalance can hide

At split v let $m_h(v)$ be the average of the product of the signs selected by nonempty subset h, weighted by the probability of v. For each setting j, the junction's corresponding product is the initial product on that subset times a sign $c_{jh}(v)$ depending only on the split. The [reader](orientations.py) recovers the sign from the actual three receipts with all initial signs positive, then verifies the identity on the other seven assignments.

The measured mean is therefore $\sum_v c_{jh}(v)m_h(v)$. For every one of the seven subsets the six rows of coefficients have **rank five**. Thus the first six subsets have zero moments separately at every split if the checks pass. Expanding the probability of any particular triple in the eight sign products leaves only its split mass and its three-sign product term. Hence all triples of that product at that split have equal probability. Conversely, equal orientations make each of the six moments vanish.

The seventh subset, the product of all three signs, also fixes the five signed split masses. More generally the six settings determine every nonconstant sign moment even when the checks fail. Two distributions with identical tables can differ only by adding the same mass to all eight assignments at one split and compensating at other splits. Such changes are invisible to every channel whose average over the eight signs is constant across splits. This includes **all the balanced measurements** in the [effect calculation](EFFECTS.md). The unsigned split frequencies themselves require separate calibration.

## A control and a minimum

Give every instruction weight two. In one preparation add one at split 1 when the first sign is positive and subtract one there when it is negative. Make the opposite adjustment at split 7. Reverse all adjustments for the other preparation. Each has 80 entries. All 24 unpermuted measurements give ten copies of every sign triple on both. In the second line of the table, new 110 gives **48 versus 32** first positives after restoring the sign order.

Among these 24 operations combined with any permutation of the three signs, no five fixed settings suffice on arbitrary input weights. The exact search reduces 144 choices to 97 distinct lists of six coefficient rows up to overall signs. With five settings, the rows must stay independent at every addition for each of the six subsets. No such selection reaches five. When a subset lacks rank, take any nonzero vector in its null space. At each split perturb the uniform instruction weights by a small multiple of this component times the subset product. All other sign moments remain unchanged by cancellation, as do the tested frequencies. The new weights can be kept nonnegative and rational. The lower bound concerns fixed settings and the full three-sign readout.

Run `python3 -IBS orientations.py` for the replay and exact search.
