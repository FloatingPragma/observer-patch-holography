# Does a moving observer receive enough distinct records?

The [two-pulse determinant](SCREEN_FRACTION.md) changes by a product of two directional rates. For the same factor to carry the information comparison, the moving observer needs a corresponding entropy change on the same survey. **Reading the same herald twice cannot create a second independent herald.** A second experiment shows exactly when a product is possible.

[Code](joint_rates.py) · [Readings](joint-rates.json) · [Lean identities](JointRates.lean) · [Moving receiver](../../row_26/free_attraction/doppler/)

## Count source labels once

In the [four pulse surveys](held-wedge.json) the first column is independent of the mask. For the second column at observer 57, the three possible signed vectors are $(0,0,0)$, $(-1,1,0)$ and $(1,0,-1)$. The corresponding multiplicities are 7, 49 and 49. The radial seam by itself identifies the complete label. The two outer seams jointly also identify it. A single outer seam identifies a binary variable with multiplicities 49 and 56. Both facts hold in all four surveys, including the Level 2 receiver at 9. Reading a blank requires a clocked slot or a separate acknowledgement of that slot.

Take independent marked source trials. The observer receives the first $r,l,m$ outcomes on the three channels in their own local observation interval. Align their beginnings by the source trial identifier. A complete label is known on the union of the radial indices with the intersection of the two outer sets. The number is $q=\max(r,\min(l,m))$. The larger remaining prefix gives $s=\max(r,l,m)-q$ partially resolved labels. Requiring all three reports instead gives $\min(r,l,m)$. The code enumerates all 125 length triples with 0 through 4 labels per arm and compares the entropy of the complete received word with the formula below.

On the symmetric path $(x,(1-x)/2,(1-x)/2)$ the deduplicated entropy equals

$$
q H(\text{mask})+s\,h((1-x)/2),
\qquad
\left.\frac{dS}{dx}\right|_{1/15}
=q\log7-\frac{s}{2}\log(8/7),
$$

where $h$ denotes binary entropy in nats. The same count applies in the long-window limit with lengths replaced by rate ratios, allowing one boundary symbol per arm. This is a particular synchronized transmission protocol. Lost identifiers, disjoint time windows or an unknown phase require their own calculation.

## Compare two directions at each speed

Use the ideal radial rates $D_r=\gamma(1\pm\beta)$ and $D_l=D_m=\gamma(1\mp\beta/2)$. At 24 slots per channel at rest all counts are integers. Average opposite motions after counting labels. Divide each entropy derivative by its stationary value. The rightmost column is the desired area gain.

| Speed in units of $c$ | Any fully resolved label | All three required | One clocked outer carrier conveying the whole second column | Product |
|---:|---:|---:|---:|---:|
| $3/5$ | $29/16$ | $11/16$ | $5/4$ | $41/32$ |
| $4/5$ | $8/3$ | $2/3$ | $5/3$ | $17/9$ |

The one-carrier column describes a separate protocol in which the two outer directions are alternatives carrying the whole signed polarization. A blank must have the same framed slot. The difference between the product and its orientation-averaged number rate is $(\gamma-1)^2/2$, positive at nonzero speed. For one fixed list of complete reports with no elapsed-time weighting the entropy per source trial is unchanged.

Inserting the [period-4,096 rates](../../row_26/free_attraction/doppler/measurements.json) for the separate three channels gives gains 1.812061 and 2.663252 when every recovered label counts once. Requiring all three legs gives 0.687577 and 0.666705. The recorded area gains are 1.281055 and 1.886331. These entropy gains are calculated consequences of the measured rate ratios and the assumed synchronized stream. The moving experiment transmitted the signed columns. It did not generate the entire stream.

## A control that gives the product

Before drawing a new source label, choose a radial and an outer trigger with independent phases. Choose the two possible outer directions equally. For the integer test each trigger has 96 equiprobable phases and admits its own count of open slots, 24 at rest. Take a fresh accepted 59 preparation only when both channels are open. Keep a separate no-contact symbol and record the trigger time. The phase choices are independent of the source contrast. This experiment supplies the trigger and the fresh draw explicitly.

If the two admitting phase counts are $n_r,n_t$, direct enumeration gives $n_r n_t$ successes on the $96^2$ ordered choices. The entropy of the response is $h(P)+P H(\text{mask})$ for $P=n_r n_t/96^2$. Its derivative is $P\log7$. The normalized slope is exactly $D_rD_t$. The [finite proof](JointRates.lean) checks the prefix identities, the current gap, the derivative on a disjoint successful alphabet and the product count. The code also differentiates the four explicit outcome probabilities. Locking the two phases together replaces the normalized product by the minimum. Repeating a previously drawn mark at each coincidence also loses the fresh entropy.

Using the measured directional rates as the phase fractions relative to rest reproduces the measured determinant gains to $2\times10^{-7}$ for all six radial, transverse and oblique comparisons. The gain is applied **once**, by counting one unweighted aperture response per fresh success. Multiplying each such response by the rate product again would double count the change.

This control specifies a sufficient source mechanism. An observer must establish a new conditional record at each joint event, the statistics of the arrival phases, and the same calibrated comparison interval for the proper-volume survey. Distinct event tags and conditional frequencies after repeated arrivals can distinguish the mechanism from repetitions of one message. A gain in communicated signal rate by itself supplies none of those measurements.
