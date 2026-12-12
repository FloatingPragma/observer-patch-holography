# A stationary comparison for a charged optical screen

**The pilot arrives later and turns inward without averaging over launch ages.** Standing radiation changes the current of an exterior charged loop. We can predict the delay and bearing from the central magnetic variance and the specified angular preparation. A control shows why the angular information matters. Three preparations have identical total work and identical records at the centre and its six neighbours. Their delays at the same receiver differ by a factor of about 203.

[Modes](modes.py) · [Work](work.py) · [Pilot](compare.py) · [Readings](readings.json) · [Checks](test_standing.py) · [Passing-pulse comparison](../NOTE.md) · [Loop gate](../../held/NOTE.md#what-the-charged-tag-does)

## The observations

Keep the [passing-pulse apparatus](../NOTE.md#what-the-observers-compare), including the triangular chart of period 1024. Replace the passing disk with the standing preparation below. Observer A at the centre measures excess magnetic variance and work on calibration copies. In the pilot comparison, S at axial row $j=-24$ emits one unit of electric circulation per face. Repeat with opposite sign. Once per copy, choose a charged loop encounter uniformly over the 237 sites $(x,0)$, $20\le x\le256$, and the 173 paired counts starting at launch. The same rule applies on the blank. Use both exits. The rest of the exterior propagates freely. Each trial has one actual encounter.

B and D at Cartesian $(R,\sqrt3)$ and $(5R/4,\sqrt3)$ each read their face and six neighbours. Follow the pilot by half the difference of the two signed magnetic means. Use c3 to pair the launch record and c6 to count each receiver's records, with one c2 step per paired comparison. All 173 records enter the same causal filter $[1-(2n/d-1)^2]^6$ on $0\le n\le d$, zero elsewhere, with $d=96$. The check uses $d=64$. For the filtered central trace $y$ and the six local traces $y_i$ along the unit directions $e_i$ take
$$
 T=\sum n y_n^2/\sum y_n^2,\qquad
 V=-\sum_n\dot y_n\sum_i e_i y_{i,n}/3,\qquad
 \theta=\operatorname{atan2}(V_x,V_y).
$$
Use centred temporal differences with one-sided endpoints. A tilted pilot on this aperture calibrates the sign. Negative angle turns toward the centre on the right. An independent timing slope uses the wider B–D baseline.

| Horizontal position | Delay in paired counts | Bearing change in radians |
|---:|---:|---:|
| 96 | $+3.21903\,10^{-10}$ | $-1.34006\,10^{-12}$ |
| 120 | $+2.56793\,10^{-10}$ | $-8.59311\,10^{-13}$ |
| 128 | $+2.40607\,10^{-10}$ | $-7.55596\,10^{-13}$ |
| 160 | $+1.92214\,10^{-10}$ | $-4.84179\,10^{-13}$ |

These are finite differences of simulated ensemble signals against the identical screen on blank. The code expands the centroid numerator and the two-vector cross product before subtracting nearly equal quantities. It makes no claim of single-shot resolution. Moving launch from the first comparison to any of the following 16 comparisons preserves the entire reading by the stationarity argument below.

## How observers can prepare and weigh this comparison

Let $H=C^\top C$ be the triangular face Laplacian, $h=1/3$, $\kappa=18$, $c=1/\sqrt6$. In raw units the free displacement is electric $Cz$ and magnetic $B$, with
$$
 B'=B-hHz,\qquad z'=z+hB',\qquad q=z-hB/2.
$$
Add a centred classical Gaussian displacement to the c5 blank. Its real amplitudes and angular correlations are supplied. There is no source feedback, no holding current and no renewing the field during passage.

1. Use 192 Gauss–Legendre nodes on $1/8\le p\le7/8$ with weights multiplied by $[(p-1/8)(7/8-p)]^6$ and normalized to sum to one. Call these weights $w_p$. Set $\lambda_p=3p^2/2$ and $\omega_p=2\arcsin(\sqrt{\lambda_p}/6)$.
2. At each of 768 equally spaced Cartesian angles $\alpha$, take the first positive wavevector length for which $4\sum_{j=1}^3\sin^2(k\cdot e_j/2)=\lambda_p$, using three consecutive neighbour directions. Average $\cos(k\cdot X)$ over those angles to get $\phi_p(X)$. Every summand has exactly the same lattice frequency for that $p$. No inverse-radius factor enters this construction.
3. Use independent unit normal $a_p,b_p$. At comparison $t$, the free continuation has
$$
\begin{aligned}
 B_t&=\sum_p \sqrt{w_p}\phi_p\,(a_p\cos(\omega_p t)+b_p\sin(\omega_p t)),\\
 q_t&=\sum_p\sqrt{w_p}\phi_p\frac{\sin\omega_p}{h\lambda_p}
 (a_p\sin(\omega_p t)-b_p\cos(\omega_p t)).
\end{aligned}
$$
Substitution using $H\phi_p=\lambda_p\phi_p$ proves both free updates. Shifting every observation by one count rotates each Gaussian pair and preserves its law. Any joint history with its shifted history inside the domain has the same distribution. Equal incoming and outgoing amplitudes are part of the preparation.
4. On the finite chart set these initial values inside the hexagon $\max(|i|,|j|,|i+j|)\le448$. Outside set $q=0$ and $B$ to the constant cancelling total flux on each draw. This completion allows an ordinary free c2 advance. At most one layer enters per step. Since $256+188<448$, none of the encounters or receiving apertures sees the completion through count 188. The pilot and its perturbation superpose with this background before the first and only encounter. The stationarity assertion concerns the comparison region up to this horizon.

In particular A measures excess variance one in $B$. The [conserved work calibration](../../../../../row_26/vacuum_release/retarded/cold/region/disk/NOTE.md#what-the-neighbours-measure), in action units per paired count, reads
$$
 W=\frac h{2\kappa}\left[\sum_{\langle ij\rangle}(q_i-q_j)^2+
 \frac23\sum_i B_i^2+\frac1{36}\sum_{\langle ij\rangle}(B_i+B_j)^2\right].
$$
This equals $h[q^\top Hq+B^\top(I-H/36)B]/(2\kappa)$ by counting seams. Use excess second moments against blank on calibration copies. Half each edge belongs to each endpoint for the local reading. At A this gives 0.009359326775. The radial total including the exterior completion is 35.92372397. Scaling the initial amplitudes by $A$ multiplies both work and excess variance by $A^2$.

[The complete sum](work.py) uses sixfold orbits. For an eigenprofile cut to zero, its gradient sum equals $\lambda$ times its interior squared norm plus the sum of products of the original endpoint values over all boundary-crossing edges. This follows by expanding the interior Laplacian. For the magnetic correction outside, add the squared constant per exterior site to the norm and replace the outer zero by that constant in each crossing difference. The two variances of $B$ and $q$ have respective mode weights $w_p$ and $w_p(1/\lambda_p-1/36)$. A full smaller torus independently checks both this sum and equality of the control work matrices on every draw.

## From the local magnetic excess to both optical readings

Let $v(x)=\sum_p w_p\phi_p(x,0)^2$. The charge gate with $w=2$ turns sees the free c5 visibility $L=0.9641479853$ multiplied by $\exp[-w^2 v(x)/(2\kappa^2)]$ from the added Gaussian. Thus at count $n$, with free signed pilot $u_n$ at the screen, the pilot current difference from blank is exactly
$$
 \frac{w L^{w^2}}2 \sin(w u_n/\kappa)
 \left[\exp(-w^2 v(x)/(2\kappa^2))-1\right].
$$
Propagate that current by the free c2 response and divide the sum by $N=41001$ draw slots. Include the blank loop response when forming $T,\theta$. No perturbative expansion is needed for the table. Removing the screen or setting the source variance to zero removes both contrasts. One turn at $x=128$ reduces the delay to $1.678\,10^{-11}$.

For an independent scaling prediction first refine the angular and spectral quadratures at fixed distance. The contour is smooth and strictly convex in this band. Indeed the three projections are less than one in magnitude at the first root, since the stiffness at unit radius is at least $(3/2)[\sin(1/2)/(1/2)]^2>3(7/8)^2/2$. Its Hessian is positive there. For horizontal $x$ the two stationary directions are $0,\pi$. The positive horizontal intercept $K$ and the magnitude $b$ of the second derivative of horizontal wave number with respect to polar angle follow by implicit differentiation,
$$
 K=2\arccos[(\sqrt{9-\lambda}-1)/2],\qquad
 b=\frac{3K^2\cos(K/2)}{2\sin K+2\sin(K/2)} .
$$
Stationary phase gives $\phi_p(x,0)=\sqrt{2/(\pi bx)}\cos(Kx-\pi/4)+O(x^{-3/2})$ uniformly over the band. Integration in $p$ removes the doubled frequency since $K$ is increasing and the spectral weight vanishes at the endpoints. Thus
$$
 v(x)\sim D/x,\qquad D=\int\frac{w(p)}{\pi b(p)}\,dp=0.65840434\ldots .
$$
This is a limit with the chart, cutoff and screen endpoints receding. A fixed finite set of angles has no such unlimited range. The tests refine the quadratures independently near the farthest aperture.

Use the [free row transfer](../NOTE.md#a-delay-prediction-with-no-fitted-profile) on the leading slowly varying term, then take the weak, low-frequency pilot response. With $P=w^4 L^{w^2}D/(8\sqrt2 h^2\kappa^3)$ the delay prediction is $P/(Nx)$ and the local tilt prediction $-cP/(Nx^2)$ to first order in encounter density. Here the smooth derivative follows by the stationary expansion one further order. The next oscillatory terms also average away by integration by parts. At the four positions the finite unit-pilot delay differs by at most 2.1% and the bearing by at most 0.3% from these leading predictions. The one-draw normalization $N$ must be retained when changing the exposed region.

## What an equally expensive preparation can change

For each spectral node define
$$
 d_p=\frac{\langle\cos4\alpha\cos k_x\rangle}{\langle\cos2\alpha\cos k_x\rangle},\qquad
 r_p=\frac{e^{4i\alpha}-d_p e^{-2i\alpha}}{1-d_p}.
$$
The average is over the same directions. Use angular weights $1-\Re r_p$, $1+\Re r_p$, or $1+\Im r_p$ in the profile. The arrays labelled $-1,1,2$ are these three controls, respectively. Label 0 is the radial experiment.

* Under rotation by $\pi/3$, both complex terms acquire $e^{-2\pi i/3}$. Their mean is zero. At the first neighbour the real correction vanishes by the choice of $d_p$ and the imaginary one by reflection. Rotation gives the other five. **Every central and first-ring displacement history agrees** on the same Gaussian draws in the comparison domain.
* The cutoff and total work are rotation invariant. The two correction profiles transform as a pair rotated by $2\pi/3$. Their cross terms with the radial profile vanish, their mutual work pairing vanishes and their two squared norms agree. This follows by averaging the quadratic form over the rotations. The magnetic compensation is common. The three controls therefore cost exactly the same on each draw. Their mean total is 53.70484166. The radial total is smaller.
* At both horizontal stationary points the three weights are 0, 2 and 1. Their leading variance coefficients are therefore $0,4D,D$. The first profile starts at order $x^{-3/2}$ in amplitude, giving order $x^{-3}$ variance. The third control agrees with radial on the entire horizontal screen by reflection.

| Equal-work control | Delay at 128 | Bearing change at 128 |
|---|---:|---:|
| $-1$ | $+4.72424\,10^{-12}$ | $-4.32411\,10^{-14}$ |
| $1$ | $+9.58816\,10^{-10}$ | $-2.98950\,10^{-12}$ |
| $2$ | $+2.40607\,10^{-10}$ | $-7.55596\,10^{-13}$ |

The angular preparation is distinguishable on larger regions. A centre record plus total cost does not select it. Stationarity removes the age dependence of the freely passing pulse, but this construction supplies an extended bath of incoming and outgoing radiation, a charged encounter, and a paired record calibration. The positive magnetic work alone grows without bound in the refined angular and spectral limit at fixed centre amplitude. Its variance falls only as inverse radius, with the same stationary-phase argument in each direction by strict convexity. These are predictions for the specified material screen. They leave open the identification of a compact gravitating mass, the proper-clock correspondence and a common vacuum optical geometry.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.standing
python3 -B -W error -m "$m.compare" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/radiation/standing
~~~
