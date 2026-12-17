# Five clocks with unknown relative rates

**2b · Conditional theorem.** At a matched event, **24 directional tidal readings in five frames** decide whether the full curvature tensor has positive constant-curvature form. Each observer uses a single clock whose rate may differ arbitrarily from every other observer's. Four reciprocal bearings also recover those relative rates when the shared sectional curvatures are nonzero. Twenty-four is minimal among the point tests specified below. At the other extreme, even complete radial echoes and angle-independent redshifts for one central observer allow zero scalar curvature.

**2a · Evidence boundary.** We use the [v5 frame list](../panel.py) from the [fork 204 comparison](COMMUTATOR.md#two-independent-count-channels-for-the-forecast) as a proposed survey. This is an exact calculation on those directions. The current [coincidence comparisons](../coincidence/README.md) do not register the freely moving reflectors, return stamps and meeting velocities used here. No background curvature or clock rate is extracted from the archive by this proof.

[Plan](PLAN.md) · [Reader](isotropy.py) · [Exact rank receipt](isotropy.json) · [Checks](test_isotropy.py)

## Compare two views of the same plane

Use a smooth Lorentzian four-dimensional interpretation, a common event O and future unit timelike tangents $n_i$ there. Each observer sends and dates the [two-launch echoes](COMMUTATOR.md) in several bearings on one continuing display. Divide the cubic endpoint difference by its known slope factor, with the sign there. In a unit bearing $e$ perpendicular to $n_i$ the resulting reading is
$$
 d_i(e)=\lambda_i^2 L_i(e),\qquad
 L_i(e)=-R(n_i,e,n_i,e),\qquad
 \lambda_i=\frac{d\tau_i}{d(\mathrm{display}_i)}>0.
$$
Use the source-free comparison for a vacuum test. A signed difference between driven preparations cancels their common background. The common limit within each frame matters. Independent resetting of the rate for each bearing defeats the comparison. The same test applies to any instrument proving this equation, including a [calibrated small-pencil clock](../matter/POLE.md) with the appropriate sign. A static redshift by itself does not prove it.

Take the [rotation-free frames](../matter/VACUUM.md#five-velocities-or-three-given-ricci) with $n_i=(\sqrt{1+|w_i|^2},w_i)$. XY, XZ and YZ denote normalized sums of their own rest axes. The first bearing in each row is its reference $p_i$.

| Frame | $w_i$ | Reference | Other bearings |
|---|---|---|---|
| 0 | $0$ | X | Y, Z, XY, XZ, YZ |
| 1 | $(3,0,0)/4$ | X | Y, Z, XY, XZ, YZ |
| 4 | $(0,-3,0)/4$ | Y | X, Z, XZ, YZ |
| 8 | $(4,0,4)/7$ | XZ | X, Y, XY |
| 9 | $(0,4,4)/7$ | YZ | X, Y |

For each moving observer, the reference is along its relative velocity up to sign. The rest and moving versions of this bearing see **the same timelike two-plane**. Indeed let $n_i=\gamma n_0+w e$, $\gamma^2-w^2=1$. The boosted bearing $e'=w n_0+\gamma e$ satisfies $n_i\wedge e'=n_0\wedge e$. Reversing a bearing also preserves this quadratic reading. Thus
$$
 L_i(p_i)=L_0(p_i),\qquad
 \frac{\lambda_i^2}{\lambda_0^2}
 =\frac{d_i(p_i)}{d_0(p_i)}
$$
when the denominator is nonzero. Opposite signs refute this registration. A zero on the same plane in both frames leaves its rate ratio undetermined. For nonzero overlaps divide each row's readings by the measured ratio. Omitting the four duplicates then gives exactly the [twenty calibrated readings](README.md#from-directions-to-an-open-spacetime) in a single unit, even away from isotropy.

**Registration is a separate comparison.** Mirror and observer can exchange roles on matched launches. If the local echo slope is $m$ then the measured relative Lorentz factor is $(m+1)/(2\sqrt m)$. A smooth change of display leaves this slope invariant at launch. Four linearly independent meeting tangents, here 0, 1, 4 and 8, have an invertible Lorentz Gram matrix. A fifth tangent or a moving probe is fixed relative to that basis by its four inner products. For a future unit probe $v$ with $\gamma=-g(n_i,v)>1$, its bearing is $(v-\gamma n_i)/\sqrt{\gamma^2-1}$. These checks need matched paths and additional speed comparisons. They require no common clock rate. A filter name alone supplies no such identification.

## Exact decision and uncertainty

Check that every row is constant across its bearings and that the rest reference is positive. These conditions are necessary and sufficient for
$$
 R_{abcd}=\kappa(g_{ac}g_{bd}-g_{ad}g_{bc}),\qquad \kappa>0
$$
at O. Necessity follows by substitution. For sufficiency, form the symmetric six-by-six curvature matrix on $01,02,03,12,13,23$ in that order. Its 21 entries obey the cyclic relation $R_{0123}-R_{0213}+R_{0312}=0$. A directional row is minus its evaluation on $n_i\wedge e$ twice. The 19 within-frame differences annihilate the tensor $R_*$ with $\kappa=1$. Append the cyclic row and the rest X reading. The [rational calculation](isotropy.json) gives determinant $-8658059625/144627327488$ in the reader's order. Thus vanishing differences leave exactly the line through $R_*$. The sign comes from the rest reference. Equality with a zero rest reference forces a zero curvature tensor, although the relative clock rates then remain undetermined. With all six directions in each successive frame the ranks of differences including the cyclic relation are $6,11,15,18,20$.

The result is stable at this registration. Suppose $d_0(X)>0$, and every within-frame ratio $d_i(e)/d_i(p_i)$ differs from 1 by at most $\eta<1$, including uncertainty. Require positive reference readings. Put $\kappa_0=L_0(X)$. Each normalized difference $[L_i(e)-L_i(p_i)]/\kappa_0$ has magnitude at most $\eta(1+\eta)$, since the rest survey measures $L_i(p_i)/\kappa_0$. The largest absolute inverse row sum restricted to the 19 difference columns gives
$$
 \|R/\kappa_0-R_*\|_{\mathrm{max}}
 \le \frac{71111467}{1876800}\eta(1+\eta).
$$
Here the norm is the largest absolute component in the designated rest basis. This bound assumes the exact directions above. Any bearing, slope, finite separation or velocity errors must be bounded in the corresponding readings, or the matrix must be bounded anew. No absolute duration is obtained. In the exact positive case the curvature radius in **rest display units** is $1/\sqrt{d_0(X)}$ locally.

## Why fewer than 24 cannot decide this point test

Count one scalar of the form $d_i(e)$ per measured direction, allowing arbitrary known bearings and velocities. Assume unrestricted algebraic curvature at a point with one independent unknown positive multiplier per frame. Give the observer the registration for free. No other measurements relate the multipliers. This bound concerns the number of limiting scalars on a positive decision path. It says nothing about the number of emitted pulses, nor about methods using a field equation, areas, known Ricci or extra rate comparisons.

1. **At least five velocities.** For four independent timelike velocities use them as a vector basis. All possible tidal readings at one of them involve only curvature matrix entries whose two bivector labels share that basis index. This leaves out the three disjoint pairs among 21 entries. The resulting rank is at most 18 on the 20-dimensional curvature space even with calibrated clocks. Dependent velocities obey the same bound by continuity of minors, and a smaller set can be enlarged to four. The null space then contains a non-space-form perturbation invisible to all those readings.
2. **Each independent scale costs one scalar.** With $N$ readings in $m$ nonempty frames, the within-frame differences impose at most $N-m$ homogeneous equations. If $N-m<19$, a tensor $S$ independent of $R_*$ satisfies all differences. Then $R_*+tS$ for sufficiently small nonzero $t$ has equal positive readings in each row. Rescaling each clock by the inverse square root of its row's common factor reproduces **all** the positive space-form data exactly. Such tensors occur locally, since the quadratic metric jet in normal coordinates realizes any algebraic curvature tensor near a Lorentzian origin. Choosing later directions from earlier readings cannot distinguish alternatives giving the same transcript.

Consequently $N\ge19+m\ge24$. The table attains both lower bounds. The [deletion test](test_isotropy.py) also constructs an exact non-round alternative after removing **each** individual reading.

## A central observer can see every radial redshift and still miss curvature

For $H>0$ consider the regular local family
$$
 g_c=\operatorname{sech}^2(H\ell)(-dt^2+d\ell^2)
      +r_c(\ell)^2d\Omega^2,\qquad
 r_c(\ell)=\tanh(H\ell)/H+cH^2\ell^3 .
$$
Near zero the lapse is even, $r_c$ is odd with unit derivative, and the centre is geodesic. All these metrics have the same two-dimensional radial metric. At a fixed radar range $\ell$ the round-trip duration is $2\ell$ and the stationary proper rate relative to the centre is $\operatorname{sech}(H\ell)$ in **every** direction. Free legs through the centre with radial launches also agree exactly, since radial surfaces are totally geodesic. The transverse pencil areas differ. Only $c=0$ gives the stated de Sitter chart.

Indeed with proper radial distance $d\chi=\operatorname{sech}(H\ell)d\ell$,
$$
 r_c=\chi+(c-1/6)H^2\chi^3+O(\chi^5).
$$
At the pole the three timelike sectional curvatures are $H^2$, from the lapse second derivative, whereas the spatial ones are $(1-6c)H^2$ from $-r_c''/r_c$ in $\chi$. Mixed components vanish by time symmetry. Thus $\mathcal R=(12-36c)H^2$. At $c=1/3$ the scalar curvature vanishes despite the de Sitter radial data. **Two tilted comparisons distinguish this family** since frame 1 measures $d_1(Y)/d_1(X)=1+27c/8$, equal to $17/8$ in that example. This control assumes redshift versus radar range. Independent proper area as a function of range would itself distinguish the metrics.

## From a point to an expanding universe

If the positive test holds at **every point of a connected open region** of a smooth four-metric, then $\operatorname{Ric}=3\kappa g$ and $\mathcal R=12\kappa$. Contracted Bianchi forces $3\,d\kappa=6\,d\kappa$, hence constant $\kappa$. The Jacobi equations in a normal neighbourhood give the local de Sitter metric. A finite survey at isolated points requires additional control between points. Even local de Sitter geometry admits expanding and contracting families of probes. To identify expansion, track a specified freely moving congruence over time. These comparisons also leave the cross-preparation proper rate ratio of [the scalar test](../matter/REVERSAL.md) open. One common change of clock scale per preparation survives the overlap calibration.

Replay from the repository root.

    r=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.radar
    .venv/bin/python -B -m "$r.isotropy"
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$r.test_isotropy"
