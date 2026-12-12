# Two boundaries can predict a clock ratio without a moving observer

A smaller boundary in a proper survey can look **larger** when the same observers time light along it. A clock close to a positive mass runs slowly compared with a distant reference. The extra travel time can outweigh the reduction in proper area. If the observers instead move the boundary to keep the *optical* volume fixed, the sign can reverse again.

This distinction supplies a test for the [common-flash preparation](../LISTEN.md). All twelve measured filter responses lose optical weight as the work increases. **That sign rules out one proposed identification** under the conditions below. It leaves open which physical boundary these observers can survey.

[Recorded signs and synthetic controls](readings.json) · [Replay](measure.py) · [Independent tests](test_lapse.py) · [Finite algebra in Lean](Lapse.lean) · [Rest-frame area theorem](../../../../../experiments/modular_monopole/README.md) · [Static exterior](../../../../../experiments/static_exterior/README.md)

## One surface, two measurements

Consider a static spherical reconstruction with lapse $N>0$ and proper spatial metric $g$. A reference observer C times the light. On this common normalization the optical metric is $(N_C/N)^2g$. Use $c=1$. Two groups A and B on concentric boundaries measure proper areas $A_a,A_b$ and optical areas $L_a,L_b$ **on those very surfaces**. The optical measurements use tangential propagation or an identified local optical metric. A fastest chord through the interior would require its own reconstruction. Each static group has constant lapse over its surface. Exactly,

$$
 \left(\frac{N_b}{N_a}\right)^2=\frac{A_b L_a}{A_a L_b}.
$$

Thus two surveys predict the ratio of proper time intervals for the same successive static signals. Delay at a relay must be subtracted. No value for $N_C$ is needed. The result uses no field equation and makes no inference of an acceleration between unsampled locations.

Now take first variations about flat space with common vacuum contributions removed. Denote a reference radius by $R$ and put $\nu=\delta\ln N$. Define three area deficits, all positive for a loss.

| Record | Area measured | What is held fixed |
|---|---|---|
| $P_R$ | Proper | Proper volume $4\pi R^3/3$ |
| $T_R$ | Optical | The exact boundary used for $P_R$ |
| $O_R$ | Optical | Optical volume $4\pi R^3/3$, allowing the boundary to move |

The proper measurement can be supplied by the [stationarity implication](../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) if its independently identified entropy change $s_R$ and positive proper area price $\eta$ satisfy $s_R=\eta P_R$ to the stated accuracy. The first comparison gives

$$
 T_R-P_R=8\pi R^2(\nu_R-\nu_C),\qquad
 \nu_b-\nu_a=\frac{T_b-P_b}{8\pi b^2}-\frac{T_a-P_a}{8\pi a^2}.
$$

In a weak static metric, the inward acceleration at release of a geodesic clock is $\nu'(r)$ to first order in the perturbation. A constant exterior flux $4\pi r^2\nu'(r)=4\pi\mu$ implies $\mu=(\nu_b-\nu_a)/(1/a-1/b)$ for $0<a<b$. Otherwise this quotient gives an average of $r^2\nu'(r)$ weighted by $1/r^2$ on the interval. The two readings do not establish constancy. A common static geodesic law for the released clocks remains a hypothesis.

## Two volume matches remove the unknown interior moment

For either spatial metric let $h$ denote its first variation. Then $-\delta A+2\delta V/R$ is the area deficit at its **own** fixed volume. A boundary displacement cancels because the ratio of the first area and volume variations of a round sphere is $2/R$. With $K(h)=(\partial_i\partial_jh_{ij}-\nabla^2h_{ii})/2$, the [ball calculation](../../../../../experiments/modular_monopole/README.md#from-an-area-survey-to-attraction) gives this deficit as $\int D_R K(h)\,d^3x$, where $D_R=(R^2-|x|^2)_+/(2R)$. In these first-order formulas the integrals use reference volumes.

The optical perturbation is $h-2(\nu-\nu_C)I$. Its $K$ is $K(h)+2\nabla^2\nu$. Write $F(r)=\int_{S_r}\partial_r\nu\,dA$. Integration by parts with the ball weight zero on the boundary gives

$$
 X_R=O_R-P_R=2\int D_R\nabla^2\nu\,d^3x
     =\frac2R\int_0^R rF(r)\,dr .
$$

Consequently

$$
 \boxed{\mathcal Q_{ab}(X)=
 \frac{bX_b-aX_a}{b^2-a^2}=\frac{2}{b^2-a^2}\int_a^b rF(r)\,dr .}
$$

Every change inside $a$ enters through the same flux, independent of its radial distribution. For a compact lapse source inside $a$, $RX_R=R^2 F-J$ with $J=\int |x|^2\nabla^2\nu\,d^3x$. Differencing eliminates $J$. If the flux is constant across the surveyed shell, the mean inward release acceleration there is $\mathcal Q_{ab}(X)/(4\pi r^2)$. Spherical symmetry makes this the acceleration in every direction. The angular and volume methods use different weightings and need no boosted contraction when these optical surveys are available.

For the ordinary Einstein calibration $K=8\pi G\,\delta\rho$, with mass change $M=\int\delta\rho\,d^3x$ supported inside $a$, the same cancellation gives $\mathcal Q_{ab}(P)=4\pi G M$. The OPH value $G=1/(4\eta)$ requires the normalized stress first law $s_R=2\pi\int D_R\,\delta\rho\,d^3x$ on those regions. In an ordinary compact static exterior with $\mu=GM$, an independently testable consequence is

$$
 \mathcal Q_{ab}(O)=2\mathcal Q_{ab}(P).
$$

This tests the required flux average. The two individual optical deficits need not equal twice their proper counterparts. If the optical and proper deficits instead coincide at both radii, the mean flux is zero. One must not transfer a deficit between the two surveys merely because their area units agree in the blank.

## A sign check with one boundary

Suppose the excess rest density including the support is nonnegative everywhere inside $R$ and zero outside. Assume the ordinary weak exterior lapse through the reference radius $B\ge 2R$, including the limit of a reference at infinity. Put $F=4\pi GM$ and $I=4\pi G\int |x|^2\,\delta\rho\,d^3x$. Then $I\ge0$ and

$$
 RP_R=R^2F-I,\qquad
 RT_R=R^2F(2R/B-1)-I\le0.
$$

The inequality applies to $T$, not $O$. It also requires the reference location. A clock on that same surface gives $T_R=P_R$. Positive *total* mass without the sign of the second moment does not imply this bound.

On the [recorded stock change](../listen.json) at X=59 and X=22, take the first and third spare preparations. The Y-absent fraction increases by $4881178904/679230663551$. With $k=31/287$ the slope of the mean optical loss in that fraction is $L_Y-k(L_B+L_C)$, using the [three measured closure losses](../pulses.json). It is positive on every filter, so the same sign holds at the uniform reference. The table gives the finite increase in loss, in the optical chart's own units.

| Centre and surrounding enrollment | 0.7 | 0.8 | 0.9 |
|---|---:|---:|---:|
| 59 released | 0.00377973 | 0.00239136 | 0.00075970 |
| 59 full | 0.00538825 | 0.00427657 | 0.00168889 |
| 22 released | 0.00382248 | 0.00295494 | 0.00149708 |
| 22 full | 0.00541105 | 0.00534237 | 0.00407341 |

The regular limit, conditional on the listening selection, gives a loss increase of 0.00563389 units. No fixed positive conversion turns these loss slopes into $T_R$ under the far-reference hypotheses. The existing [electrical hands](../hands/NOTE.md) do not locate a proper reference at $B\ge2R$. Nor do the two levels of the simulation give two nested regions of a single source. The preparation changes which records are retained. It has yet to establish a nonnegative physical density increment, an independent proper-volume match, or an optical-volume match. This test excludes the specified combination of interpretations, not attraction in the model.

## Errors, scale and controls

Area deficits have units of length squared. $\mathcal Q$ and $\mu$ are lengths, and acceleration has units of inverse length. Use positive interval arithmetic on the exact area ratio before taking a square root. For fixed calibrated radii let $E_P,E_T,E_O$ bound the absolute errors of the deficits at each surface, including matching, clock transfer and weak-expansion errors. If $|\hat s-\eta P|\le E_s$, $\eta,\hat\eta\ge\eta_{\min}>0$ and $|\eta-\hat\eta|\le E_\eta$, take $E_P=E_s/\eta_{\min}+|\hat s|E_\eta/(\hat\eta\eta_{\min})$ for the estimate $\hat s/\hat\eta$. The clock difference error is bounded by $\sum_{R=a,b}(E_T(R)+E_P(R))/(8\pi R^2)$. Divide by $1/a-1/b$ for the angular estimate of $\mu$. For the volume estimate of $F$, put $E_X=E_O+E_P$. Its error is bounded by $(bE_X(b)+aE_X(a))/(b^2-a^2)$. Add any bound on the departure of $F(r)$ from that weighted mean before dividing by $4\pi r^2$. Include geodesic-transfer errors separately. Vary uncertain radii over their allowed intervals with $b>a>0$ throughout. A sign test requires errors smaller than the observed margin in common units.

[Lean](Lapse.lean) checks the finite ratio, algebra of the first variations, shell cancellation, sign, doubled estimator and numerator error bound. The curvature formula, integration, physical identifications and shell regularity are separate. In the [five synthetic shell controls](readings.json) at 4 and 8, all have the same spatial mass length 0.03. The two estimates recover 0.03, 0 or −0.03 as the lapse is matched, held constant or reversed. Moving the reference can reverse the outer $T$ while leaving both estimates fixed. Moving the lapse source inside the inner surface changes $O$ but preserves the estimated mass. The [independent test](test_lapse.py) integrates both finite volume elements on smooth-interior controls, moves each boundary by solving for the volume and takes centred differences. It also reconstructs the observed means directly from all accepted masks. These controls test the formulas. The synthetic geometries supply no physical calibration of Reciprocal Seam.

Run from RER. The replay reads committed records only.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.return_area.lapse.measure --verify
d=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/rotating_rim/return_area/lapse
python -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Lapse.lean")
~~~
