# What a changing spherical exterior predicts for an echo

**A positive exterior mass coefficient throughout passage gives a longer echo and a bend toward the centre.** This implication needs no time-independent interior. The two legs generally have different delays. Even the two ends of one leg can measure different angles.

This is a **supplied metric test**. It checks the optical implication of a geometric premise. It does not measure that premise, identify the Reciprocal Seam pilot with a null geodesic, or calibrate a proper clock on that law.

[Kernel and independent shooting](light.py) · [Results](light.json) · [Checks](test_dynamic_ray.py) · [Area and curvature comparison](METRIC.md) · [Earlier supplied dust example](../../../../../../../four_routes/README.md)

## Which exterior suffices

Use $c=1$ and take the first variation in $\epsilon$ about flat spacetime. A round sphere has area $4\pi r^2$. On a spherical exterior choose areal coordinates with no radial shift. Write the lapse and radial length per unit coordinate as $1+\epsilon\phi$ and $1+\epsilon h$. In this gauge the linearized Einstein components are
$$
 K=\delta G_{00}=2\partial_r(rh)/r^2,\qquad
 P_{nn}=\delta G_{rr}=2\partial_r\phi/r-2h/r^2 .
$$
With a regular centre the integrated constraint gives $rh=\int_{B_r}K\,dV_0/(8\pi)$. Equivalently use this equality at one inner shell as the integration datum. Take a connected exterior containing the whole experiment, with $K=P_{nn}=0$ there throughout flight. Then $h=\mu(T)/r$ and $\phi=-\mu(T)/r$ up to a function of $T$ removed by changing the time coordinate. The same coefficient gives the initial areal acceleration $-\mu(T)/r^2$ of a released body at rest.

In the [survey normalization](METRIC.md), the integrated energy is $E=2\mu$ and $F=(2\delta V-r\delta A)/(4\pi)$. In areal coordinates $\delta A=0$ and $\partial_r F=2r^2 h$. Two simultaneous surveys in this exterior therefore give
$$
 \mu(T)=\frac{F(r_2,T)-F(r_1,T)}{r_2^2-r_1^2}.
$$
They eliminate the unknown interior volume. In the changing case this comparison must cover the time range sampled by the light, or supply bounds on the coefficient there.

These two vanishing components allow radial energy flux. The linear conservation identity gives $8\pi\dot\mu=\int_{S_r}\delta G_{0i}n^i\,dA_0$. If no net flux crosses the shell, $\mu$ is constant even while the interior evolves. A changing $\mu$ generally also needs tangential stress. No claim of a changing spherical vacuum mass is made.

A direction-averaged version is conditional on a complete observer survey. Rotate the whole blank experiment uniformly about the centre, including the two endpoint worldlines, emission protocol and bearing references. Assume smooth first variations on the same direct ray branch, covariant apparatus, a cut held at the same areal radius at each time, and bearings against its local normals. The mean of a scalar first variation equals that variation on the rotation-averaged metric **and** apparatus perturbations by linearity. In the average, tangential displacements vanish by rotations about the station axis. The fixed-area condition removes the mean radial displacement in areal gauge. Shifts in launch time alone have no effect on the time-independent blank comparison. Under these conditions the formulas apply to the mean with the spherical parts of $K,P_{nn}$. A single ray on an anisotropic sky need not give that mean. A planar survey does not establish the angular coverage.

## One named clock and two local bearings

Hold A and B at radius $R$ with central angular separation $\Delta=2\alpha$, $0<\alpha<\pi/2$. A emits a marked pulse. B immediately redirects it back to A on the direct branch. A counts its own proper time from launch to return. For each leg, the emitter measures the acute angle to the inward radius and the receiver measures the acute angle of propagation to the outward radius. Write these as $\psi_-,\psi_+$. The finite-distance bend is $\beta=\psi_-+\psi_++\Delta-\pi$, zero in the blank.

The blank impact parameter is $b=R\cos\alpha$, half length $\ell=R\sin\alpha$. Require the chord and its weak perturbations to stay in the exterior with a margin. Label points along each blank chord by $-\ell\le u\le\ell$, with $r^2=b^2+u^2$ and $m(u)=\mu(T_e+\ell+u)$ for that leg's blank departure time $T_e$.

**Clock.** In the line element the radial component of the unperturbed unit direction is $u/r$. The null equation therefore gives the variation of coordinate flight time
$$
 I=\int_{-\ell}^{\ell}m(u)\,w(u)\,du,\qquad
 w(u)=1/r+u^2/r^3 .
$$
The first variation from changing the spatial path vanishes on the straight chord at fixed endpoints. Evaluating the perturbation at the perturbed time would change only higher orders. A's proper clock runs at $1-\epsilon\mu(T)/R$. Its contribution for this leg is
$$
 D(T_e)=\int_{-\ell}^{\ell}m(u)\,[w(u)-1/R]\,du .
$$
The measured round-trip excess to first order is $D(0)+D(2\ell)$. The shifted retransmission time contributes through the first flight itself. The blank duration of the second leg is independent of its departure time. The separate entries for each leg partition A's clock using the chosen exterior time coordinate. Only the sum needs no synchronization with B. Since $r\le R$, the kernel is positive for these nondegenerate chords.

**Local directions.** At an endpoint let $E=-p_T$ and $j$ be the positive angular momentum in the direction of travel. The local sine equals $(1-\epsilon\mu/R)j/(RE)$ to first order. Varying the endpoints of a null ray gives $p_{\rm rec}\cdot\delta X_{\rm rec}=p_{\rm em}\cdot\delta X_{\rm em}$. Thus $j/E$ at reception is the derivative of arrival time in $\Delta$ with launch fixed. At emission it is minus the derivative of launch time with arrival fixed. This uses no conservation of $E$ along the path.

For reception use $\ell'=b/2$, $b'=-\ell/2$, with primes here denoting angular derivatives. Differentiating $I$ and integrating the term containing $\dot\mu$ by parts gives
$$
 I'=b\,m(\ell)w(\ell)+\int_{-\ell}^{\ell}
 m(u)\,[b'\partial_b w-\ell'\partial_u w]\,du .
$$
Include the endpoint lapse in the sine and divide by the blank cosine $\ell/R$. The emitter follows by reversing the time profile. For $s=+1$ at reception and $s=-1$ at emission,
$$
 \delta\psi_s=\frac{b\ell}{R^3}m(s\ell)
 +\frac b{2\ell}\int_{-\ell}^{\ell}
 m(u)\frac{\ell(b^2+4u^2)-s\,u(b^2-2u^2)}{r^5}\,du .
$$
Both kernels are nonnegative since $|u|\le\ell$. Adding cancels the odd term and gives
$$
 \delta\beta=\frac{b\ell}{R^3}[m(-\ell)+m(\ell)]
 +b\int_{-\ell}^{\ell}m(u)\frac{b^2+4u^2}{r^5}\,du .
$$

**Successive marks.** Differentiating the arrival time with respect to launch time and including the two endpoint lapses gives
$$
 \delta\log(\nu_{\rm rec}/\nu_{\rm em})=
 -\int_{-\ell}^{\ell}\dot\mu(T_e+\ell+u)\,[w(u)-1/R]\,du .
$$
Its sign can change even for positive mass. For a constant coefficient the equal-radius frequency ratio is one, and
$$
 \delta\tau_{\rm round}=8\mu[\operatorname{atanh}(\sin\alpha)-\sin\alpha],
 \qquad
 \delta\beta=4\mu\tan\alpha/R .
$$
Replacing $\mu$ in these two formulas by lower and upper bounds over the flight bounds the corresponding time-dependent readings. For constant $\mu$, eliminating it gives an additional check using the same clock and the two bearings, independent of the coupling.

**A pressure control.** For the separate static exterior variations in [the metric test](METRIC.md#an-evolving-interior-with-the-same-spatial-surveys), the isotropic spatial coefficient is $2/r$ while the temporal coefficient is $2q/r$ (that note names the constant $b$). Conversion to areal coordinates gives $h=1/r$, $\phi=-q/r$. In the clock integral replace $w-1/R$ by $q(1/r-1/R)+u^2/r^3$. The two integrals multiplying $q$ and $1$ each equal $2[\operatorname{atanh}(\sin\alpha)-\sin\alpha]$. Differentiating the static proper leg time in $\Delta$ gives $R\sin\psi$ at either end, so the bend is $2(q+1)\tan\alpha/R$. At $q=-1$ both optical shifts vanish while the spatial surveys are unchanged and the release is outward. This analytic control illustrates why zero radial stress matters.

## Independent finite shooting

Choose the exact family
$$
 ds^2=-f\,dT^2+dr^2/f+r^2d\Omega^2,\qquad f=1-2\epsilon\mu(T)/r.
$$
The higher orders are a choice for checking derivatives. The numerical integrator follows Hamilton's equations for
$2\mathcal H=-p_T^2/f+fp_r^2+j^2/r^2=0$.
Each leg starts with $p_T=-1$ to set the affine scale. The solver adjusts $j$ until the next outward crossing of $R$ hits the requested angle. The return starts at the actual arrival event with a fresh shooting solution. A's elapsed time is integrated alongside the ray using $d\tau_A=\sqrt{f(T,R)}\,dT$. At each endpoint the measured frequency is $-p_T/\sqrt{f(T,R)}$ and the local sine is $j/(R\nu)$. Neither shooting nor the clock integration uses the kernels.

Take $R=12$, $b=6$, $\Delta=120^\circ$. The blank echo takes 41.56921938 and the two acute angles are $30^\circ$. Use $\mu=1$, $\mu=1+0.6\sin(0.65T+0.4)$ and the negative of the latter as a sign control. The table gives derivatives at zero, with angles in radians and the last four columns on the outward leg.

| Coefficient | A's round clock | A's bearing | B's bearing | Bend | Log frequency ratio |
|---|---:|---:|---:|---:|---:|
| Constant | 3.607460 | 0.288675 | 0.288675 | 0.577350 | 0 |
| Changing | 3.601424 | 0.299189 | 0.298349 | 0.597539 | 0.00145445 |
| Negative control | −3.601424 | −0.299189 | −0.298349 | −0.597539 | −0.00145445 |

For the changing coefficient the return bend is 0.602938. Doubling the outbound clock contribution would give 3.602136. Central differences at steps $2^{-10},2^{-12}$ and fourth-order extrapolation check the linear formulas. The maximum extrapolated discrepancy among all recorded slopes is below $3\times10^{-9}$ in the replay. The tests also reverse the time history to exchange endpoint bearings and use two neighbouring emission marks to check the frequency ratio.

Transferring this implication to an actual source requires the same exterior coefficient over the flight, the stated stress conditions, a common null channel and proper clocks, and the held-radius and angle calibrations. A source confined for a few early comparisons does not by itself establish those conditions over an echo.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell
python3 -B -W error -m "$m.light" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/region/disk/causal/shell/test_dynamic_ray.py
~~~
