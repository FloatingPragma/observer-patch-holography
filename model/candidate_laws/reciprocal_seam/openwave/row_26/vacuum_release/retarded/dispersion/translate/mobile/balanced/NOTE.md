# Does an inward optical signal predict a pull on the entire receiver?

**For the radial preparation the light prediction works to within 2.8%.** The release is stationary in its launch statistics. No sum over waiting times is needed. A second setting gives exactly zero initial acceleration for every flux pattern in this experiment, even though its recoil is the same and it detects an added force. A reflected source keeps the optical observations fixed and reverses the first setting's response. These comparisons isolate a material effect.

[Design](DESIGN.md) · [Calculation](receiver.py) · [Readings](readings.json) · [Independent matrix tests](test_four_stock.py) · [Lean identities](Balance.lean) · [Light and source](../../../../../../../row_27/phase_source/stationary/radiation/standing/NOTE.md)

## One source and two observers

A prepares the stationary mixture of standing waves of the linked experiment. A knows the centre variance and measures the same six neighbouring histories on all angular controls. S emits the signed pilot. B and D receive at horizontal positions $R$ and $5R/4$, using c3 pairing and c6 local records. On independent copies near each position a group of neighbours assemble a neutral four-stock receiver. They open all contacts together and compare the mean axial position of its members at successive small exposures. Compare its initial acceleration with the same preparation on a blank. Positive points away from A.

Use the same chart of period 1024, c4 action $\kappa=18$, zero extra sector phase and displaced c5 reference. The common longitudinal field of the receiver is included on every material copy. The exposure generator is $\sum_e(I-S_e)/2$ with the field step parked **only during assembly and release**. Its exposure is distinct from the clock counts during propagation. The standing mixture has a stationary joint law on the observed region through 188 counts. These are calculated ensemble readings on a commissioned apparatus. No archived trajectories or proper-unit conversion enter.

## Change two choices on one edge

In the [coordinates of the earlier release](../NOTE.md) put a lower, charge $-3$, at $(-4,2)$ and three equal blue stocks, charge $+1$, at $(-2,1),(-1,2),(1,1)$. Fill the other sites with upper singles. Four is the least positive neutral count with these two charges. Each stock moves twice by the forward exchange on its track. The order, indexing stocks from zero, is $0,2,0,1,2,1,3,3$. This gives nine possible placements and eight advances of the centre by $1/8$ of a pitch. Turn the apparatus by $-60^\circ$ in the chart and translate by $(R,0)$. The faces $(-1,1),(0,1)$ become $L=(R,1)$ and $U=(R+1,0)$.

Prepare the nine alternatives coherently with no early report of which one. Each advance uses the other five sides of the chosen face in preparation. Swapping down the five links and reversing the first four restores every intermediate stock. The direct edge at release then measures a full loop. Both settings have **exactly the same stock word on each alternative**. Only moves 2 and 6, counting from one, change routes. They traverse the very same edge at different stages.

| Move | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Change in half the unequal-contact count | ½ | 2 | −½ | −2 | 1½ | −½ | 0 | −1 |
| Balanced setting | L | L | L | L | U | U | U | U |
| Sensitive setting | L | U | L | L | U | L | U | U |
| Absolute turns | 3 | 1 | 3 | 1 | 1 | 1 | 1 | 1 |

A search over connected four-stock shapes and monotone orders found this path by asking that each face and charge have zero net weight on the balanced setting. The signs and strength of the distant response were not inputs to that search. This is a supplied preparation, with no claim that the free law assembles it. The earlier five-track receiver completed each stock in turn. This design interleaves advances.

## What is matched

Use the independently computed one-turn blank visibility $V=0.9641479853$. Starting at $a_0=1$ set $a_{i+1}=1/(a_i V^{q_i^2})$ for the charge of each successive move. Multiply all even amplitudes by $s$, all odd by $1/s$, and normalize. With $w$ the reciprocal squared norm before normalization, every neighbouring product including visibility equals $w$. On the blank a common kick has mobility $\mu=w/8=0.0099100443$. Its probability flow through the intermediate placements cancels, so the group translates to first order.

Let $J_n,J'_n$ be the cumulative electric writes of the balanced and sensitive paths. Their difference is one ten-edge circulation $D$ at placements 2 through 5 and zero elsewhere. Start both at the same minimum plus $-2D$. This common bias is an integer circulation around the two faces. It can be made by two perimeter writes or supplied as a displacement on the assembly copies. It changes no magnetic reading during the parked exposure. The program verifies the exact writes against the native stock exchange, including the interior swaps. The difference of squared electric writes is now $(-16,8,16,8)$ on these four placements. The common initial gradient pairs to zero with every closed circulation. Hence setting

$$
 s^4=\frac{a_3^2+a_5^2}{2(a_2^2-a_4^2)}
$$

makes the mean work equal, with $s=1.93527444$. The mean squared-write contribution divided by 108 is 1.10518767 on both settings. Include the common cross term −0.04911335 against the initial Gauss minimum, including the staggered zero-momentum contribution to the inverse. The mean extra electric work is **1.05607432**. Any additional centred displacement has zero mean cross term. This matches the mean electric work on the blank and stationary ensemble, not every electric history or the full cost of constructing a controller.

In fact the mean opening work 3.72199753 on the blank and the **entire opening work and velocity curves against a common kick** agree between settings even conditional on the two flux values. The diagonal terms are identical. Each adjacent pair contributes $-w\cos(\Delta_i+k/8)$ to the work for a centre kick $k$. The signed list of face and turn pairs is only permuted. The velocity is the derivative. Nonadjacent placements cannot be connected by one exchange.

## An exact force discriminator

Write $l=\cos(B_L/\kappa)$, $r=\cos(B_U/\kappa)$, $t=\cos(3B_L/\kappa)$ for displaced c5 means after removing the blank visibility. These can also denote their averages. Use $D_i$ for half the count of unequal contacts. The [all-exit calculation](../NOTE.md#opening-every-contact) gives an initial acceleration $-\mu\sum (D_{i+1}-D_i)\cos\Delta_i$. Each step advances a quarter of the stocks by half a pitch. Two consecutive steps have a midpoint in axial position even if they advance different stocks. To test sensitivity add a diagnostic price $fX$ to all landings and all starting positions. Then each diagonal difference increases by $f/8$. Direct substitution gives

$$
 \chi=\frac{\mu}{8}(2t+2l+4r),\qquad
 a_{\rm balanced}=-\chi f,\qquad
 a_{\rm sensitive}=-\chi f+\tfrac52\mu(l-r).
$$

Here $\chi$ is the measured derivative of centre velocity against kick, on the illuminated copy. The first four diagonal differences on the balanced setting cancel within each turn magnitude at L. The last four sum to zero at U. Interchanging which loop accompanies the second and sixth moves leaves the displayed difference. [Lean](Balance.lean) checks these identities and the calibration algebra. The [matrix replay](test_four_stock.py) builds every first landing from the native exchange, evaluates the double commutator with arbitrary link phases and checks both signs of $f$. On the blank the injected potential $-z/(R+X)$, with $X$ measured from the first placement, gives $-z\mu/[R(R+1)]$ by telescoping. The direct calculation recovers both signs at five ranges. These are detector checks only. The model run adds no potential. A pull mediated by a different change of the generator, or affecting the range or clock map itself, requires its own test.

## Prediction from the light observations

For zero-mean Gaussian excess of variance $v$, the two-turn optical factor relative to blank is $C=\exp(-2v/\kappa^2)$. Read this real factor on separate copies at the two receiver faces using the calibrated charged gate. Then $l=C_L^{1/4}$ and $r=C_U^{1/4}$. These two local optical readings predict the sensitive response for every angular preparation. They use a larger aperture than the horizontal row alone.

For the [radial spectrum](../../../../../../../row_27/phase_source/stationary/radiation/standing/NOTE.md#from-the-local-magnetic-excess-to-both-optical-readings), the variance is $D/R$ to leading order with $D=0.65840434$. At fixed offsets the first difference matters. Refine the wave quadratures first with cutoff and boundaries receding. In polar coordinates the stationary-phase expansion through the next order gives $v(x)=D(\varphi)/|x|+D_2(\varphi)/|x|^2+O(|x|^{-3})$ near the horizontal. The stationary points stay nondegenerate and the doubled-frequency integrals decay by repeated integration by parts in the spectral band. The two faces have horizontal offsets $1/2$ and $1$, with vertical offsets $\sqrt3/2$ and zero. Reflection gives $D'(0)=0$ for the radial preparation. Thus $v_L-v_U\sim D/(2R^2)$ and

$$
 a_{\rm sensitive}\sim-\frac{5\mu D}{8\kappa^2 R^2}.
$$

For the optical secant $\theta$ use the derivative in encounter probability per slot at zero, on the same stationary preparation. With $c=1/\sqrt6$, $\beta=5/4$, $h=1/3$ and $g=1/(2\sqrt2 h^2)$, the linked low-frequency result gives

$$
 \frac{a_{\rm sensitive}}{\theta}\ \longrightarrow\
 \frac{5\kappa\beta\mu}{2c g\,2^4 V^4}=0.03103712 .
$$

This comparison uses neither a launch-age sum nor a fitted strength. The actual one-draw angle measured by a seven-face aperture is a different reading and includes a factor $1/41001$ in its signal change.

| Near range | From optical secant | Direct acceleration | Relative discrepancy |
|---|---:|---:|---:|
| 96 | −1.37120 × 10⁻⁹ | −1.33375 × 10⁻⁹ | −2.73% |
| 128 | −7.72880 × 10⁻¹⁰ | −7.54713 × 10⁻¹⁰ | −2.35% |

## The same pilot can accompany opposite motion

Compare the odd angular control labelled 2 with its horizontal reflection, labelled −2. Reflection sends $(x,y)$ to $(x+y,-y)$ in axial coordinates. It preserves total work on every draw. The odd correction vanishes at the centre and all six neighbours. Every horizontal encounter is fixed pointwise. The two sources therefore agree on the central histories and the **signed pilot contrast**, including both optical readings. This need not hold for every raw off-axis reading.

The sensitive response at 128 is $-1.12881\,10^{-8}$ versus $+9.49754\,10^{-9}$. The local face L distinguishes the preparations. The two receiver settings on one source have equal recoil. Recoil need not be identical across the different sources.

To see why the difference persists, let $K,b,d_p$ have the meanings in the linked contour calculation. The angle of the stationary point moves by $K/b$ per unit observation angle, from differentiating its stationary equation. Its curvature is even about zero. The squared angular weight for the odd control therefore contributes

$$
 D'(0)=\int \frac{w(p)}{\pi b}\,\frac{2(4+2d_p)}{1-d_p}\,\frac Kb\,dp=5.22805118 .
$$

Reflection reverses the derivative. The leading ratios to the radial acceleration are $1\pm\sqrt3 D'(0)/D$, or $14.7533$ and $-12.7533$. This is a transverse change sampled by an oblique pair of faces. It does not imply any reversal in gravitational attraction.

**Scope.** The calibrated common slope is zero on this opening, even where the pulse turns inward. The background contains extended standing radiation with a supplied angular distribution. Its work grows with the cutoff. Neither a compact source mass nor the geometry of a free body has been derived. The [two compact stars](../../../recoil/pair/field/NOTE.md) test another mechanism with the field running. The [interior pulse](../../../../cold/region/disk/causal/NOTE.md) tests a premise for a spatial gravity theorem.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate.mobile.balanced
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m "$p.receiver" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
file="$PWD/$d/Balance.lean"
(cd Lean && lake env lean -DwarningAsError=true "$file")
~~~
