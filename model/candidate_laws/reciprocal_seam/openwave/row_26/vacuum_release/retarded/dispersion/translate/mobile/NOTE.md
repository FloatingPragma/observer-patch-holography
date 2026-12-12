# Can the light reading predict which way a neutral group starts moving?

**Yes, for two specified ways of assembling it.** On a separate disk pulse the light prediction is inward for one group and outward for the other. The direct material calculation agrees within 4.3% and 2.4%, respectively. Both groups have the same inventory, mean isolated exchange work and initial recoil curve. Knowing that work and recoil alone would give no way to distinguish their directions. This is a prediction for two instruments exposed to radiation. It does not establish a gravitational coupling.

[Design and sequence](DESIGN.md) · [Stationary source](motion.json) · [Free pulse](radiation.json) · [Joint comparison](joint.json) · [Separate prediction](held.json) · [Checks](test_placement_motion.py) · [Finite algebra](Mobile.lean)

## Give the whole group a way to move

A prepares a source at the origin. B's neighbours report charges and stock locations on the [five tracks](../NOTE.md). They compare the mean axial position $X$ of the 16 non-background stocks in a release with a blank release. Take the axial projection of a site at tripled coordinates $(x,y)$ to be $(x+2y)/6$. The positive direction is away from A. Use the same regular honeycomb, upper background, c5 transverse reference, c4 unit $\kappa=18$ and zero extra sector phase. Pair records by c3, with c6 counts local to each station. Expose every contact simultaneously to $H=\sum_e(I-S_e)/2$ with field advance parked during the opening. Its exposure parameter and the preceding field count are distinct. These are simulations of commissioned preparations and comparisons on a periodic chart. Neither a proper clock conversion nor a three-dimensional range calibration is implicit.

The two whole placements one pitch apart had zero initial mobility. Every single exchange increases total axial position by at most half a pitch. Thus a connected chain carrying initial position current all the way between them needs at least 33 distinct heights. This bound concerns such chains only. [Construct one](motion.py) by advancing each stock twice, front first within each track. Try all 120 orders of the track blocks. Mix each equally with its reflection about the midpoint in reverse order. No report identifies the branch before release.

Index the successive placements by $n=0,\ldots,32$. Then $X_n=X_0+n/32$. Write $F_i>0$ for the real blank visibility of one advance of stock $i$. Use unnormalized amplitudes 1 at the 17 even positions and $1/F_i$ halfway through each stock's move. Every adjacent pair then has the same real coherence including visibility, $w=(17+\sum_i F_i^{-2})^{-1}$. Let $D_n$ be half the number of incident edges with unequal labels, $\pi_n$ the normalized placement probabilities and $\Delta_n$ the residual phase in the forward convention. A common kick $k$ conjugate to $X$ gives

$$
 W(k)=\sum_n\pi_n D_n-w\sum_{n<32}\cos(\Delta_n+k/32),\qquad
 V(0)=\mu\sum_{n<32}\sin\Delta_n,\qquad \mu=w/32 .
$$

On the blank, the derivative of velocity with respect to kick is $\mu$. In fact every adjacent probability current has derivative $\mu$. The intermediate inflows and outflows cancel. For any position report the mixed derivative in kick and exposure is $\mu$ times its endpoint difference. Thus the distribution translates without a first-order change of relative positions in this comparison. The decomposition by individual stock follows the chosen paths. Identical stocks carry no independent identification. The diagonal work varies with order, so a work match requires a separate check.

## Opening every contact

The initial axial acceleration relative to the blank is

$$
 a=\mu\sum_{n<32} d_n(1-\cos\Delta_n),\qquad d_n=D_{n+1}-D_n .
$$

Expand $2HXH-H^2X-XH^2$. For a single initial word the contributions from its exits cancel. The three displacement vectors at a site sum to zero and the two contributions of an internal edge cancel. For two distinct prepared words, a common landing can span at most two advances. At two advances its position is their midpoint and its coefficient vanishes. Adjacent words differ by one transposition. Two other nontrivial swaps producing the same change would require a triangle, absent on this graph. This leaves just the terms with one diagonal factor. They give $-\mu\sum d_n\cos\Delta_n$ and $D_{32}=D_0$. This is a full opening, including exits from the prepared chain. An independent check enumerates all first landings with arbitrary electric translation phases. [Lean](Mobile.lean) checks the telescoping, subtraction, harmonic identities and coefficient algebra. The argument for the generator and the limits below is separate.

## Stationary source at A

On period 1536 use the [four source orders](../static.py), with both longitudinal minima and the isolated phase compensation fixed by a blank before each wait. The one-step overlap is $\exp(q_i^2G_{10})$ with the origin-subtracted kernel of the [mesh](../../../release/mesh.py). At placement $n$ the cross price is $P_n=q_A^\top L^+ q_n/54$. For an individual edge restore the staggered component of the zero Bloch block, eigenvalue six, to the owner inverse. Its kernel is $\epsilon_x\epsilon_y/(12N^2)$ for opposite sublattice signs and period $N$. It cancels between complete translations. A separate pinned graph solve checks individual increments.

With $\Delta_n=T(P_n-P_{n+1})$ the phase of the two whole placements predicts

$$
 |V(0)-\mu T(P_0-P_{32})|\le \mu\sum_n|\Delta_n|^3/6 .
$$

Over five distances and four orders the worst relative departures at waits 1, 16 and 256 are $1.75\,10^{-8}$, $4.47\,10^{-6}$ and $0.00115$ or less. At 32 pitches the inverted pair gives velocity slopes $-4.861\,10^{-10}$ and $+3.337\,10^{-10}$ at equal isolated source energy. The prepared recoil inertia $1/\mu=1063.87$ describes the initial kick. The source drives contributions of both signs within the same group. Binding and continued free motion do not follow.

## One freely spreading source and two receiver preparations

Use the [optical pulse, clocks and aperture](../../../../../../row_27/phase_source/stationary/radiation/NOTE.md). Write $H_f=C^\top C$ for the face Laplacian, $h=1/3$ and $c=1/\sqrt6$. A launches the stream $z_0=\pm\sqrt\kappa(1-(i^2+ij+j^2)/s^2)_+^{7/2}$, electric displacement $Cz_0$ and magnetic displacement zero. At widths 9 and 15 the independently computed work $E_*$ is 1.043893 and 1.052923. Compare fresh copies at ages $0,\ldots,4R$ with $R=96,128$ and stations at $r=R,5R/4$. The material axis is rotated by one chart symmetry from the optical axis. Report $\mathcal A=\sum_m a_m$, a **sum of initial accelerations on separate copies**. For uniform random age the mean per trial is $\mathcal A/(4R+1)$. Neither quantity is a trajectory.

**Assembled before launch.** [Use the minimum on every arm](radiation.py) with its own predetermined blank compensation. The angle up to sign is $q_i$ times the difference of $\chi=H_f^+B$ across the two adjacent faces divided by $\kappa$. The recurrence for $\chi$ starts at zero and $-hz_0$ modulo a constant. All 120 reflected pairs give inward sums at both widths and all four ranges. Individual unpaired orders give both signs.

For a diagnostic of the range dependence write $A_c=\sqrt3/2$, $\gamma=3/2$, $N$ for the radial unit vector, $b$ for the dual bond, $m$ for its midpoint offset and $p=b\cdot N$. In the outgoing radial approximation $\partial_r\chi\simeq-\partial_t\chi/c$, with initial speed $-hz_0$. Equating the integrated outward energy flux of this scalar wave across a circle to its initial kinetic energy gives the leading half squared angle sum $A_c\sum z_0^2\,q_i^2p^2/(8\pi c\gamma\kappa^2 r)$. Its common part cancels after reflection. The first spatial variation replaces $p^2/r$ by $[2p(m\cdot b-p\,m\cdot N)-p^2m\cdot N]/r^2$. The largest discrepancy across orders divided by the largest absolute prediction is below 1.4% at each setting. This approximation samples the squared stream. Widening the disk multiplies a representative response by about 2.76 with very little change in the light tilt.

**Assembled in the arriving field.** Take the initial placement's minimum and build each arm by cumulative exchange writes with no path flag. For each step take the other five sides of one adjacent hexagon. Four full swaps, the fifth, then the first four in reverse restore the intermediate stocks and transport the charge along all five edges. Choose one side consistently on each copy and average the two sides equally. The direct advance in the opening closes a loop, with angle $\pm q_i B/\kappa$ and visibility $F_i=V^{q_i^2}$, $V=0.9641479853$. Using direct writes throughout instead closes no loop and is blind to the pulse. The coherent preparation is supplied.

On independent copies at each face and age, read the real one-turn characteristic divided by blank visibility. Its deficit $u=1-\cos(B/\kappa)$ determines the charge-three contrast $u(3-2u)^2$ and the two-turn light contrast $2u(2-u)$. These are identities pointwise before averaging. [Replay both readings](joint.py). Widening the source at $R=128$ multiplies the uniform material sum by 0.992174 and the optical tilt by 0.992182. The width dependence distinguishes the two preparations.

## Why both sums contain the same inverse square

Here the derivative requires more than the leading inverse-radius limit of the [light calculation](../../../../../../row_27/phase_source/stationary/radiation/NOTE.md#why-the-age-sum-falls-as-inverse-radius). First let $s$ increase at fixed $\rho=R/s$ on charts without images. Put $\sigma=r/s$, $b(\sigma,\tau)=\lim sB_{\lfloor s\tau\rfloor}(rN)$ and $I_\rho(\sigma)=\int_0^{4\rho} b^2\,d\tau$. For a bounded face offset $m$,

$$
 s^2\sum_{t=0}^{4R}\big[B_t(rN+m)^2-B_t(rN)^2\big]
 \longrightarrow (m\cdot N)\,\partial_\sigma I_\rho(\sigma).
$$

In the scaled Fourier representation the difference gives $s(e^{ip\cdot m/s}-1)$, bounded by $|p||m|$. The extra radial power leaves $p^3 |F(p)|$ integrable for the disk transform $F=O((1+p)^{-5})$. This controls the alias tails too, by folding into the nearest reciprocal cell. The product and Riemann sum give the displayed limit. Higher cosine terms vanish after the same scaling.

Now increase $\rho$ with $\sigma=\rho$ or $\beta\rho$, $\beta=5/4$. For $\tau>4\rho$ and sufficiently large $\rho$, the entire disk lies strictly inside the past cone with a uniform margin since $\beta<4c$. The two-dimensional wave kernel $(c^2\tau^2-|x-y|^2)^{-1/2}$ differentiated twice in space and integrated against the initial disk gives $b=O(\tau^{-3})$, with spatial derivative $O(\tau^{-4})$. Thus the omitted tail in $\sigma^2\partial_\sigma I_\rho$ vanishes. For the integral to infinity sine Parseval gives $I_\infty=C_0\int_0^\infty p^4|F|^2 J_0(p\sigma)^2 dp$, $C_0=\kappa\gamma/(8\pi c)$. Use $\sigma\partial_\sigma=p\partial_p$ on the Bessel square and integrate by parts:

$$
 \sigma I'_\infty=-C_0\int_0^\infty(5p^4|F|^2+p^5(|F|^2)')J_0(p\sigma)^2 dp .
$$

Multiply by $\sigma$ and apply the same Bessel averaging as for light. The disk transform and its derivative both decay at least as $p^{-5}$. Another integration by parts gives $\lim \sigma^2 I'_\infty=-C_0\int p^3|F|^2dp/\pi=-L E_{*,\infty}$, $L=\kappa A_c/(2\pi c h)$.

Index $d_i$ by the edge advanced, averaging over reflections and the chosen track orders. The finite check gives $\sum_i d_i q_i^2=0$. Let $m_i$ be the mean of the two face offsets and $M=-\sum_i d_i q_i^2(m_i\cdot N)$. With $g=1/(2\sqrt2 h^2)$ and two light turns $\ell=2$, the leading terms at the near station and for the optical secant are

$$
 \mathcal A \sim \frac{\mu M L E_*}{2\kappa^2 R^2},\qquad
 \theta \sim -\frac{c g\ell^4 V^{\ell^2}L E_*}{4\kappa^3\beta R^2},
 \qquad
 \frac{\mathcal A}{\theta}\ \longrightarrow\
 -\frac{2\kappa\beta\mu M}{c g\ell^4 V^{\ell^2}} .
$$

Use nonzero moments and the optical weak-pilot, low-frequency limit in the order given in the light calculation. The tilt is the derivative in encounter probability per face and count at zero, summed over ages. The finite test uses a unit pilot with the 96-count filter. A single random encounter has a much smaller signal. At width 15 and $R=128$ the finite mean delay and tilt are $1.38\,10^{-11}$ counts and $-3.48\,10^{-14}$ radians. No single-shot sensitivity is claimed.

## Prediction on a separate pulse

The uniform mixture has $M=-3.25$. Nine of 120 reflected pairs have positive moment. Mix track orders $(-2,2,1,0,-1)$ and $(2,1,0,-1,-2)$ with first fraction 0.92748142. The mean isolated opening work 17.04933425 and the entire common kick curve agree with the uniform mixture, $\mu=0.0008305321$, but $M=+0.9131668$. The two-order control does not match the extra electric work.

After the width 9 and 15 comparisons, [fix the test](DESIGN.md#held-prediction) at width 12 and $R=112$. This is a within-study check. The [optical calculation and separate first-order field evolution](held.py) give $\theta=-9.580889\,10^{-7}$ and a positive delay slope. No coefficient is adjusted to the material result.

| Preparation | Predicted sum | Direct sum, 449 ages | Difference relative to prediction |
|---|---:|---:|---:|
| All orders equally | −6.47950 × 10⁻⁹ | −6.20252 × 10⁻⁹ | −4.27% |
| Two orders matched for opening work | +1.82057 × 10⁻⁹ | +1.86262 × 10⁻⁹ | +2.31% |

A [subsequent three-order control](MATCHED.md) also matches mean extra field work 2.24819567. It still points outward. These matches concern the specified means and kick, leaving internal correlations distinguishable.

## What remains for gravity

There is a definite observer prediction without fitting a strength. It depends on the receiver's preparation, and the inverse square concerns the passage of radiation. One fixed age can reverse the sign. This is no evidence of a persistent inverse-square acceleration between freely moving masses. The [separate two-carrier bound](../../recoil/pair/NOTE.md) constrains parked-field exchange. The [two-boundary survey](../../../cold/region/disk/held/survey/NOTE.md) tests a necessary optical consequence of interpreting regional entropy as fixed-volume area. Neither can silently substitute for the missing common response.

From RER, with the model dependencies installed, run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate.mobile
for m in motion radiation joint held matched
do
  python3 -B -W error -m "$p.$m" --verify || exit 1
done
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
f="$PWD/$d/Mobile.lean"
(cd Lean && lake env lean -DwarningAsError=true "$f")
~~~
