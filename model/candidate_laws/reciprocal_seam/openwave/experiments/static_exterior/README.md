# What would one source make a falling body and a light receiver record?

Six electric pulses at face 9 predict the initial acceleration of the charge −3 packet as 0.00001271133 face spacings per squared exchange exposure. Omitting the next seam misses 26–27% of the charged response. [Read the six pulses and the held prediction](../../row_27/pentagon_light/local_response/README.md) · [Same recoil, three outcomes](RING.md)

**A shorter proof is available for a static spherical source.** In the exterior, apply the OPH regional comparison in the rest frame and in one moving radial frame. The two comparisons together determine the pull, clock ratio and light bending. There is no need to reconstruct the full tensor in ten frames here. The comparison must hold throughout the exterior used by the experiment. Two samples at different places cannot supply that result.

**The first returning pulses at 59 and 22 fail a necessary test of that interpretation.** Four receivers discern sixteen arrival orders that no four points on the same round shell can report for shortest light paths. This result uses neither a radius nor a mass fit. We also reconstructed how the birth changes the direction of the light, and predicted the returns independently. The mechanism is a change in which paths enter the experiment. The proper spatial survey and source calibration needed for gravity remain open.

[Experiment design](DESIGN.md) · [Theorem 6.2 of the Einstein paper](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=30) · [Lean first integrals and readings](Exterior.lean) · [Lean arrival order test](Order.lean) · [OW-26](../../solutions/row_26.md) · [OW-27](../../solutions/row_27.md)

## Work back from the observers

The [published tests](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md) ask for inverse-square attraction between masses, with independent strength for full credit, and for bending plus a gravitational clock or propagation comparison. The [maintainer's ruling](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) allows a finite implication from measured premises. The common test is whether **the same source** fixes a released probe's range and a light receiver's records. A fitted exterior or an installed response cannot qualify the premise.

A and B compare the numbers of ticks between two identified signals. A also times an immediate reflection from B. Each has surveyed a sphere, and uses its area to define a radius. A releases a small body at rest. Its own carried clock and the observers' area markers give the initial second derivative of the body's area radius. On an oblique ray the endpoint receivers compare its bearing against local outward markers and the swept central angle. No master time or absolute clock origins enter.

### From the entropy budget to the same three predictions

Use $c=\hbar=1$. The [regional bound](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean) requires a shared calibration of proper balls, entropy and stress. On a frame where the modular response is $2\pi C_\ell T_{uu}$, the fixed-volume area response is $-C_\ell G_{uu}$ and the saturated total response vanishes, the contraction is $G_{uu}=(2\pi/\eta)T_{uu}$ in the zero vacuum convention. Here $\eta$ is independently measured entropy per unit proper area. Each relation needs its error allowance. The three estimate errors contribute at most $(e_b+\eta e_a+e_s)/(\eta C_\ell)$ to the contraction error. A limit needs the estimates to converge on the same geometry. An area law alone fixes no contraction.

Assume static spherical geometry with increasing area radius and no horizon on the surveyed patch. Write
$$
 ds^2=-w(r)dt^2+dr^2/f(r)+r^2d\Omega^2,\qquad X=\sqrt f=dr/d\ell,\quad N=\sqrt w .
$$
The parameter $t$ labels the static symmetry. Stationary clock readings are $Ndt$. Assume a regular centre, a common energy calibration including supports, and a negligible cosmological term at the claimed precision. The rest contraction is $R=r^2G_{\hat0\hat0}=1-f-rf'$. With rest density $\rho$, the regional result gives
$$
 2\eta [r(1-f)]'=4\pi r^2\rho,\qquad M=\int_{\mathrm{source}} X\rho\,dV,\qquad dV=4\pi r^2 d\ell .
$$
Use a regular centre to kill the integration constant. Continuous matching across the source boundary assumes no unaccounted surface layer. The weight $X$ matters at finite compactness. Weighing a sum of local energies without a ruler does not give this mass. No assumption of zero interior pressure is needed.

In the empty exterior define $P=r^2G_{\hat r\hat r}=f-1+rfw'/w$. A radially moving observer of rapidity $s$ reads $B=(1+t)R+tP$, $t=\sinh^2 s>0$, as the static flux is zero. The two vacuum comparisons $R=B=0$ give $P=0$. Now $[r(1-f)]'=0$ and $(w/f)'=0$. Hence, for $\mu=M/(4\eta)$,
$$
 f=1-2\mu/r,\qquad w=C f .
$$
This derives the shape without assigning the lapse. The positive constant $C$ cancels. [Exterior.lean](Exterior.lean) proves the first integrals on connected open intervals by differentiating and using the zero derivative theorem. The radial Einstein contractions and the laws of propagation are identified analytically here. The formal proof takes them as hypotheses. It also takes a calibrated energy primitive with a regular reference, which may be continued piecewise by matching at boundaries.

* **Falling body.** The radial geodesic equation at release gives $a=-d^2r/d\tau^2=fw'/(2w)=\mu/r^2$ on its carried clock. The corresponding proper radial separation acceleration at that instant is $a/X$ inward. A test mass with inertial mass $m$ gives the weak slow force $-mM/(4\eta r^2)$ in the outward convention. This requires common free propagation and an independent inertial calibration.
* **Clocks and echo.** For $r_A<r_B$, $\Delta\tau_A/\Delta\tau_B=\sqrt{f_A/f_B}<1$ at positive mass. A times $2\sqrt{f_A}\int_A^B dr/f$ for a prompt radial return. A fixed turnaround must be measured separately.
* **Bearing.** Let $\alpha$ be the local angle to the outward marker while $\phi$ increases. The optical circumference radius is $u=r/N$ and $d\sigma=dr/(XN)$. The ray conserves $u\sin\alpha$. Its direction obeys $d\alpha/d\phi=-du/d\sigma$ by differentiation along the ray, continued through an ordinary turn. Thus
$$
 \Delta\phi+\alpha_B-\alpha_A
 =\int\left(1-X+\frac{ra}{X}\right)d\phi.
$$
Both terms are positive outside a positive mass. To first order the integrand is $2\mu/r$. Integrating along a straight reference path $r=b/\sin\phi$ from 0 to $\pi$ gives $4\mu/b$ at distant endpoints. The finite comparison uses the actual endpoints.

If the exterior readings allow $|R|\le e_R$, $|B|\le e_B$ and $|2\eta r(1-f)-M|\le e_M$, then
$$
 |4\eta r^2 a-M|\le e_M+2\eta r[e_B+(1+t)e_R]/t .
$$
The bound conditions on radius, boost and $\eta$. Vary those over their calibration intervals before using it. The last term shows why an uncalibrated moving frame gives no useful acceleration bound. A constant $w$ gives the same spatial survey with zero attraction. In this family a second independent comparison is essential unless an independent theorem supplies it.

### Predict a control before reading the ray

A separate synthetic uniform ball of radius 2 has density $3\log(2)/(32\pi)$ and supplied $\eta=\log(2)$. The regular fluid has central pressure 0.00173409. The proper energy is 0.75347378 and the weighted energy is 0.69314718. The two balances predict $\mu=1/4$. A and B use radii 8 and 12. A launches an outward ray at $60^\circ$. An independent solver follows Fermat's equation in Cartesian isotropic coordinates. The calibration, source and closed-form control geometry are supplied in this sensitivity test.

| Held instrument | Prediction | Control reading |
|---|---:|---:|
| A release | 0.00390625 | 0.00390625 |
| B release | 0.00173611 | 0.00173611 |
| A to B clock ratio | 0.98907071 | 0.98907071 |
| A round trip | 8.15983758 | 8.15983758 |
| Bend in radians | 0.02419777 | 0.02419777 |

The blank gives zero bend. Flattening the clock at fixed spatial metric removes the pull. Flattening the spatial metric at fixed lapse preserves the rate ratio and changes the bend. This checks numerical sensitivity, with agreement required within $3\times10^{-12}$, without assigning these numbers to Reciprocal Seam. [Independent propagation](ball.py) · [All controls](ball.json)

## What produced the real signal on the small spheres?

### An exterior measurement separates two directions from the common response

At 59 retain the [first enrolled strict births](../../row_26/operational_coarea/consensus_code/README.md). Contacts 57, 58, 56 are tried in this order with one closed. The three masks leave one of the three faces intact and join the other two. A witness distinguishes the first mask. Let its frequency among accepted trials be $x$. Changing the two stock lotteries at fixed charge counts gives $x=69/1483,1/15,19/221$. The calibrated eight-contact mean work is $2629/168+(965/84)x$. This does not include the entire support and exterior field. The [echo experiment](../../row_27/conditioned_echo/README.md) resolves both signs of the timing contrast, and a null.

On separate copies fire unit circulations on loops 22, 19, 24 of the fully open fan. The signed seam meters at 41–43, 77–79 and 52–55 read the difference of an exterior and an interior potential, with the sign oriented by each launch. The first two pilot returns determine the interior response. For the three inner coordinates $u$ and 25 exterior coordinates $y$, in the orientation where the sum of face columns vanishes, the update is
$$
 9(u_{n+1}-2u_n+u_{n-1})=P_k W y_n-(7I-\mathbf1\mathbf1^\top)P_k u_n .
$$
$W$ counts the exterior neighbours at each inner face. $P_k$ retains coordinate $k$ and averages the other two. Each intact hexagon has unit area and six neighbours including the two other inner faces. Equal potentials on a merged pair and the sum of their areas give precisely this projection. The first three pilots give the matrix $9u_1=P_k$. The second returns give $(7I-\mathbf1\mathbf1^\top)P_k$. The two remaining launches mix the three loops in ratios $(2,-3,1)$ and $(2,-3,4)$. The forecast reproduces **23,100** signed seam differences on five charts, counting the two mixtures at all ten appointments and the three pilots at appointments 3 through 10. This count includes correlated readings. Fully open and twice-closed controls give ranks three and one, versus two for each birth mask. [Procedure](ports.py) · [Pilot records and held checks](ports.json)

Conditional on an imposed exterior drive the symmetric internal restoring coefficient is 4 and the surviving difference coefficient is 7, in every single-closure mask. These are local response coefficients. Whole-sphere eigenfrequencies also depend on the exterior. The trigger-weighted projection has three simple responses.

| Incident pattern | Mean prompt gain | High minus low |
|---|---:|---:|
| $(1,1,1)$ | $1$ | 0 |
| $(2,-1,-1)$ | $(1+3x)/4$ | $+9696/327743$ |
| $(0,1,-1)$ | $3(1-x)/4$ | $-9696/327743$ |

The gains move in opposite directions while their sum stays fixed. Counting every trial gives the same mean projection on all three preparations. This explains a directional redistribution without positing any common change in clock rate. The [independent replay](../../row_27/conditioned_echo/test_projection.py) extends the reconstruction to the separate echo apparatus. The [area experiment](../../row_26/operational_coarea/optical_horizon/README.md) checks the ruler. The [release experiment](../../row_26/vacuum_release/README.md) checks attraction on a separate preparation.

### A test requiring only which signal arrives first

Can the marked first arrivals be treated as prompt point-to-point light times of static observers in the positive-mass exterior just derived? We tested this *specific* identification. On each mask transmit a circulation and on a matched copy delay it by three records. Reverse the sign and exchange sender and receiver. Each station is a ring of named owners, with the signed seams listed in [the receipt](order.json). Each counts its own committed comparisons under c3 and c6. A station can recover its magnetic contrast by accumulating the signed seam changes around the ring with weight $-1/(3A_f)$ per comparison. The code checks that reconstruction against the face meter. [Order reader](order.py)

In a stationary linear step the delayed pulse is a translated copy. All the tested links give exactly three records between the two arrival marks on the model schedule. If these clock units are identical proper standards and the signals are static transfers, the connected network has equal rates. The strict clock comparison above then places every station at the same area radius for *any positive mass*. We do not have to know that radius. In a spherically symmetric optical domain a shortest direct path between such points has time strictly increasing with their angular separation. Reducing the angular sweep of the longer path proportionally while retaining its radial history strictly reduces its length. This uses an attained shortest path with positive optical radius and no excluded angular region.

Write the four receivers' unit directions as $v_i$ and two targets as $p,q$. If $p$ is nearer than $q$, $v_i\cdot(p-q)>0$. Four vectors in three dimensions satisfy $\sum c_i v_i=0$ with some nonzero coefficient. A pair giving the signs of $c_i$ at all nonzero entries would make the dot product of this sum with $p-q$ strictly positive. Hence all 16 strict orders are impossible. [Lean proof](Order.lean)

The addresses below were found by a search on the incidence graphs. They are witnesses to a finite contradiction. The same physical signed loops then run on all three masks. The second sphere uses only individual hexagons.

| Centre | Four receiving rings | Eight target pairs, in order |
|---|---|---|
| 59, Level 1 | 1, 8, 19, 23 | 16/10, 7/2, 16/6, 9/2, 26/9, 6/0, 26/7, 10/0 |
| 22, Level 2 | 1, 5, 11, 76 | 38/24, 34/27, 50/24, 50/27, 59/17, 37/21, 21/14, 71/21 |

In each of the six panels the first-minus-second time signs are $+---$, $+--+$, $+-+-$, $+-++$, $++--$, $++-+$, $+++-$ and $++++$. Reversing the labels supplies the other eight. The smallest gap is one record. An error strictly below half a record per travel time preserves every order. The minimum first mark exceeds 16 million counter divisions at a trigger of 100. The 456 directed measurements agree with an independent leading-path sum. A regular tetrahedral control returns 14 of the 16 patterns. The code uses the manifest and per-level archives of [release 20261203-electric-seams-v1](../../../RUNS.md), manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a.

**Scope.** This excludes an exact positive-mass round exterior using these first fronts, stationary ring centres as points, identical c6 proper standards and direct propagation. It does not exclude a different clock calibration, finite apertures, dispersion, a common long-wave geometry, different propagation paths or a nonspherical source. The count margin concerns timing order alone. Finite uncertainty in rate equality need not constrain the radii for an arbitrarily small mass. The open physical test is to supply the proper rest and radial comparisons on one weighed preparation and predict an independent bearing, release or echo with the same assignments.

From RER with the sibling Collider checkout present run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.experiments.static_exterior
for reader in ports order ball; do python -B -m "$p.$reader" --verify; done
d=model/candidate_laws/reciprocal_seam/openwave/experiments/static_exterior
python -B -m pytest -q "$d" "$d/../../row_27/conditioned_echo"
(cd Lean && for file in Exterior Order; do lake env lean -DwarningAsError=true "../$d/$file.lean"; done)
~~~
