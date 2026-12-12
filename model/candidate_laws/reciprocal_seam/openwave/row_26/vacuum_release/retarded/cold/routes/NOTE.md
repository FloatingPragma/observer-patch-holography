# What do two paths round the same face tell the observer?

A charged mark can travel between two corners either way round a hexagon. A change confined to the initial amplitudes gives the same fractional change on both routes. They disagree here. The difference predicts an inward term in the release of the mark. The strength differs by **8.47224** between the lower and a colour. Dividing by the electrical factors would impose the common acceleration we want to test.

[Design and follow-up](DESIGN.md) · [Replay](paths.py) · [Readings](readings.json) · [Tests](test_paths.py) · [Finite identities in Lean](Routes.lean)

## Compare the same addresses

A uses the [90-word source](../source/stress/NOTE.md), high against the low and middle mixture with identical sharp probabilities. The charge kick recovers the work difference $W=s-1=0.686764646$. Each active bond contributes $W/2$. Use the [band and smooth start](../../ASYMPTOTIC.md#one-schedule-for-every-receiver), freely advancing field, c5 blank and paired comparison counts. All incident A contacts open. At first order only the two charged returns contribute. Average over six orientations of A. These are simulated means on the regular plane.

At $RN$ in face pitches B uses one lower ($p=-3$) or one colour ($p=1$) among upper singles and three parked compensators as in [the code](paths.py). Charges are in thirds. Index the six unit face directions $b_j$ cyclically, and the relative owner positions by $v_j=(b_j+b_{j+1})/3$. Prepare equal real amplitudes at alternating corners and mix the two triples equally. Calibrate out isolated prices at launch. Within a triple there is no one-step coherence. B starts at rest on this comparison.

* On copies compare $v_{j-1}$ and $v_{j+1}$. Within one parked-field window, exchange along the path up to its last edge, read that parity and undo the transport. Select the interference term by reversing one initial sign on copies. The third member contributes only a diagonal term. Divide by twice the opening coherence including the lottery. The paths differ by one electric write round the face. Their blank overlaps $F_P$ differ.
* On release copies leave the path unmeasured. Open the incident contacts together with the field parked. Count all landings, including returns. The coordinate is the initial curvature of mean position in pitches per squared exposure. Distinguish this clock from the field step and the [interval clock](../source/diamond/NOTE.md).
* Compare high minus mixture differentiated at zero source rate. Write $\delta V_P$ for the change of the real comparison and $h_P=\delta V_P/V_P(0)$. A local reweighting or phase on the opening that leaves each conditional field comparison unchanged multiplies the same endpoint coherence on both routes. Here the two complex blanks differ only by a positive factor. The normalized difference eliminates this alternative. It retains changes of the conditional field.

## Prediction from the two writes

Use signed weights $t_i$ equal to one on edges $j,j+1$ and zero elsewhere for the short path. Subtract one on all six edges for the long path. With $c,K$ as in the [front calculation](../../ASYMPTOTIC.md), put

$$
 x_i=b_i\cdot N,\quad m_i=1/2-3x_i^2/4,\quad
 X=\sum t_i x_i,\quad M=\sum t_i m_i,\quad
 \lambda=\frac{\pi K^2(4p)^2 W}{4c}.
$$

For a flat retarded plateau, taking the source derivative before the large-range limit,

$$
 h_P=-\frac{\lambda}{R}\left(X^2+\frac{2XM}{R}\right)+o(R^{-2}).
$$

Sum the two displaced kernels of section 4 of the front calculation with weights $t_i t_j$. In the source average the product of longitudinal projections gives $x_i x_j/2$. Mixed longitudinal and perpendicular products average to zero. Bounded source offsets drop out at this order by inversion. For the receiver offset $b_i/2$, the radial and transverse components are $d_i=x_i/2$ and $e_i=(b_i\cdot N^\perp)/2$. Thus $-d_i x_i/2+e_i(b_i\cdot N^\perp)=m_i$. Summing gives the stated expansion. The drive-off real denominator is $F_P(1+O(R^{-2}))$.

There is an additional price check here. At source slot $l$, take $a=l\alpha$ from the difference of source orders averaged over the endpoints and $b=T\beta$ from the difference of endpoints averaged over source orders. For the signed kernel $z=x+iy$ of the path, the real comparison per unit blank and bond work contains

$$
 -2\sin y(\sinh x\cos a\cos b+\cosh x\sin a\sin b).
$$

Both phase arguments are $O(R^{-1})$ by neutrality. The first term gives the quadratic formula above by the smooth frequency estimate in the front proof. In the second, $\sin y\cosh x=\operatorname{Im}\sinh z$. Its linear sum with smooth weights is bounded, with leading term unchanged by a bounded offset (see the [history argument](../../../../../row_27/phase_source/stationary/medium/autonomous/LIMIT.md)). Cubic and higher terms total $O(R^{-1/2})$ or less by the uniform kernel bound. The leading source dipoles in order are $d,0,-d$, directly from the site and charge tables. Thus the two parallel transitions have equal leading $\alpha$, opposite leading $\beta$ and equal work. Their possible $R^{-2}$ mixed terms cancel. The compensated comparison below preserves this cancellation. No similar cancellation is assumed for a general source.

## Predict the release without fitting its strength

Let $k_j=\sqrt3 v_j\cdot N$. Then $X=\sqrt3 k_j$ on both routes. The short $M$ is $5/8-3k_j^2/4$. The long $M$ is smaller by $3/4$. Therefore

$$
 h_{S,j}-h_{L,j}=-3\lambda X/(2R^2)+o(R^{-2}).
$$

The [release identity](../../ASYMPTOTIC.md#the-measured-comparison) gives the inward vector, with $F_S$ the isolated short overlap,

$$
 -\frac1{12}\sum_j v_j\delta V_{S,j}
 =-\frac{F_S}{144}\sum_j v_j(h_{S,j}-h_{L,j})+o(R^{-2})
 =\frac{F_S\lambda}{32R^2}N+o(R^{-2}).
$$

Indeed the sums of $k^2,k^3,k^4$ are $3,0,9/4$ by the six equally spaced angles. Perpendicular sums vanish by differentiating the angle-independent sums. [Lean](Routes.lean) checks the difference, landing projection and moment substitution. The kernel limit and interpretation of the comparisons are analytic inputs.

As a control subtract the mean $1/8$ from every $m_i$. The six increments $x_i+(m_i-1/8)/R$ now sum to zero. Integrate them around the sites and apply either sign of the resulting site phase times $\sqrt{2\epsilon\lambda/R}$ with equal probability. This reproduces the leading attenuation but gives zero route difference and **three times the predicted magnitude outward**. The phase control excludes an explanation by this site gradient. It supplies no extra source of gravity.

## What happens at finite range

At 42 pitches and wait 392, the lower's raw inward response is **−0.156** times the large-range prediction. We added two controls after seeing that reversal. Use the known source orientation and the static electric price table with the source off. Correct B at launch by the average over the two transitions (sector weights $1/4,1/2,1/4$). Separately counter the mean price at A from uniformly averaging the six B placements, by a local diagonal phase at every wait step. Apply the same settings to both sides of the work contrast. These are supplied phase references. No pull is used to set them. Keep all three comparisons.

| Ratio to the leading prediction | Lower | Colour |
| --- | ---: | ---: |
| Isolated price correction only | −0.156 to 0.855 | 1.103 to 1.916 |
| Plus launch reference | 0.972 to 0.995 | 0.954 to 0.996 |
| Both references | 0.972 to 0.995 | 1.000 to 1.0064 |
| From both paths with both references | 1.00024 to 1.00042 | 1.00024 to 1.00042 |

All 12 settings use 42, 48 and 55 pitches and waits 334 and 392. The two magnetic regulators differ by less than 0.0011 in the compensated release ratios. This is a convergence check. The instrument measures the initial derivative and its probe dependence. Neither a freely translating weighed mass nor an Einstein stress identification follows. The measured work can now be compared with [a neutral packet](../source/translation/NOTE.md) and [a stationary receiver](../source/band_response/NOTE.md).

Run from RER with the project Python.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.routes
python3 -B -W error -m "$p.paths" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/routes
~~~
