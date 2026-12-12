# A passing disk pulse changes an exterior loop's response to light

**The receiver sees the same signed pilot later and tilted toward the source when averaged over launch ages.** A second launch at a fixed age can reverse both changes. This comparison detects radiation crossing a charged instrument. The distinction matters because summing over the passage gives a clean inverse radius law even without a static lens.

[Replay](flight.py) · [Readings](readings.json) · [Tests](test_flight.py) · [Independent disk calibration](../../../../row_26/vacuum_release/retarded/cold/region/disk/NOTE.md) · [Loop operations](../held/NOTE.md)

## What the observers compare

On a regular triangular chart of period 1024, A at the origin releases the electric disk
$f=(1-(i^2+ij+j^2)/s^2)_+^{7/2}$, $s=9,15$, in either sign equally, or leaves a blank. Write $C$ for oriented incidence, $H=C^\top C$, $h=1/3$, $\kappa=18$. In raw units the electric shift is $\pm\sqrt\kappa C f$, the initial magnetic shift zero. The independently weighed work $E_*=h f^\top H f/2$ is 1.043893 or 1.052923. This is the real preparation of the OW-26 disk, with a common static charge gradient for the apparatus. No holding current follows.

* S on axial row $j=-24$ emits one signed unit circulation per face at launch. Repeat with opposite pilot sign. A's age at launch ranges uniformly over $m=0,\ldots,4R$. The source sign and age are hidden from the receiver. Copies with a fixed age serve as controls.
* At exactly one uniformly chosen face $(x,0)$, $20\le x\le256$, and one paired count $0\le n\le172$ after launch, run the charged two-turn instrument of the [held experiment](../held/NOTE.md#what-the-charged-tag-does). Use both exits. The colour can travel along upper singles and retrace with c2 paused, with its compensators clear of both rows. Only the residual loop current matters. Identical bookings on the blank. The encounter is always outside the initial disk.
* B and D at Cartesian $(R,\sqrt3)$ and $(\beta R,\sqrt3)$, $R=96,128$, $\beta=5/4$, record the half difference of the two pilot signs in magnetic means. B also reads both horizontal neighbours. Use c3 to pair launch and c6 to count the same 173 local records. The first basis vector is horizontal, the second $(1/2,\sqrt3/2)$. The free pilot travels toward increasing height. No periodic image reaches these comparisons.

Convolve each received trace causally with $[1-(2n/d-1)^2]^6$ on $0\le n\le d$, zero otherwise, $d=64,96$. Let $y$ denote the filtered free trace and $v$ its variation. Use intensity centroid $T=\sum n y_n^2/\sum y_n^2$, and the calibrated displacement $u=-\dot y\cdot v/\|\dot y\|^2$ with centred differences and one-sided endpoints. Report
$$
 \delta T=2\sum(n-T)y_nv_n/\|y\|^2,\quad
 \theta=c(u_D-u_B)/[(\beta-1)R],\quad
 \theta_{\rm local}=c(u_{B+1}-u_{B-1})/2,\quad c=1/\sqrt6 .
$$
A rigid small tilt of a plane pulse returns its signed angle in radians. A negative angle points inward. This measures the timing slope of a received waveform, with possible distortion. The tests inject a delay and both tilts.

## One exact encounter

Write $B_t(x)$ for A's freely propagated magnetic mean in one sign and $b_n$ for S's signed incident mean on the encounter row. The [two-exit gate](../held/NOTE.md#what-the-charged-tag-does) adds the conditional mean circulation $(w/2)V^{w^2}\sin(w\bar B/\kappa)$ on a displaced c5 blank, with one-turn visibility $V=0.9641479853$. Take $w=2$. Subtract the pilot signs and compare A against blank. The resulting current summed over ages is exactly
$$
 J_n(x)=-\frac{w V^{w^2}}{2}\sin(w b_n/\kappa)
 \sum_{m=0}^{4R}\bigl[1-\cos(w B_{m+n}(x)/\kappa)\bigr].
$$
Both source signs agree. There is no contrast without the loop. For a unit circulation at a face the first magnetic response is $-hH$ applied to its indicator. Propagate each contribution by the free recurrence and sum. This is exact for one draw because there are no earlier hits. The test independently advances both field arrays.

The main table gives the derivative at zero probability per face per count, summed over ages. Equivalently allocate probability $\epsilon$ to each of the 41,001 possible encounters and leave the rest untouched, then multiply the age-averaged slope by $4R+1$. For **one actual draw per copy**, divide the trace change by $41001(4R+1)$ and include the blank's own encounter before taking centroids. At $s=15,R=128,d=96$ the finite mean differences are $+1.37957\times10^{-11}$ and $+1.10214\times10^{-11}$ paired counts, with $\theta=-3.48181\times10^{-14}$ radians. These are simulated ensemble signals. They imply no such single-shot resolution.

## Why the age sum falls as inverse radius

Put $a=\sqrt3/2$, $\gamma=3/2$ so $c=h\sqrt\gamma$. Let $q=1,\beta$. On expanding charts without images take $s\to\infty$ first at fixed $\rho=R/s$, then $\rho\to\infty$. At bounded offsets from $qR$ and bounded $n$,
$$
 qR\sum_{m=0}^{4R} B_{m+n}^2/E_* \longrightarrow
 L=\frac{\kappa a}{2\pi c h}=18.2314054 .
$$
To see the coefficient, let $F(p)$ be the ordinary two-dimensional Fourier transform of the unit-radius disk. Its Bessel transform is proportional to $p^{-9/2}J_{9/2}(p)$, hence $O((1+p)^{-5})$. For stiffness $\lambda$ the lattice multiplier on the initial stream is $-h\sqrt\kappa\lambda\sin(t\omega)/\sin\omega$, $\omega=2\arcsin(\sqrt\lambda/6)$. Since $\lambda\sim\gamma |k|^2$ and $\lambda/\sin\omega\le C_0|k|$ on the reciprocal cell, Poisson summation and the integrable first moment of $F$ give, at $\sigma=q\rho$,
$$
 s B_{\lfloor s\tau\rfloor}(qR)\to
 -\frac{\sqrt{\kappa\gamma}}{2\pi}
 \int_0^\infty p^2 F(p)J_0(p\sigma)\sin(cp\tau)\,dp .
$$
Indeed after scaling $p=sk$, the alias cells contribute at most a constant times the tail of that first moment. The bounds are uniform over the finite time interval at fixed $\rho$. The work tends to $h\gamma\int p^3|F|^2dp/(4\pi a)$ by the gradient integral.

Sine Parseval gives the squared time integral on the positive half-line as $\kappa\gamma\int p^4 |F|^2 J_0^2(p\sigma)dp/(8\pi c)$. After multiplying by $\sigma$, the Bessel square averages to $1/(\pi p)$. More explicitly, replace $\sqrt\sigma J_0(p\sigma)$ by $\sqrt{2/(\pi p)}\cos(p\sigma-\pi/4)$ in the weighted spectral norm. The error vanishes by domination using $|J_0(z)|\le C_1/\sqrt z$. The oscillating cross term vanishes by Fourier decay. The two translated square-integrable profiles have centres at $\pm\sigma/c$, so the tail after $4\rho$ vanishes as $q/c<4$. This proves the stated coefficient. Higher cosine terms vanish in the first limit.

## A delay prediction with no fitted profile

In the weak pilot derivative the summed current therefore approaches $-\alpha b_n/x$, $\alpha=w^4 V^{w^2} L E_*/(4\kappa^3)$. First take the spatial limits above with fixed observation duration and receding row endpoints. Within each finite receiving cone the leading coefficient is uniform at $x=qR$. Then consider the low-frequency transfer of this limiting row. For vertical row index wave number $k$, $4\sin^2(\omega/2)=4h^2(1-\cos k)$. The forced recurrence is $\Delta_t^2B=-h^2 HB-hHJ$. With time convention $e^{-i\omega t}$ its outgoing scalar resolvent is $i e^{ik|j|}/(4h^2\sin k)$. Downstream the relative perturbation is $i\alpha\tan(k/2)/(hx)$, giving the low-frequency delay $P/x$ with $P=\alpha/(2\sqrt2h^2)$. Thus the secant tilt is $-cP/(\beta R^2)$. The local gradient $-cP/R^2$ is a further finite check of the smooth prediction. The leading spatial limit alone controls the secant.

| $s$ | $R$ | $d$ | Delay B divided by $P/R$ | Delay D divided by $P/(\beta R)$ | Secant tilt ratio | Local tilt ratio |
|---:|---:|---:|---:|---:|---:|---:|
|9|96|64|1.060|1.059|1.044|1.044|
|9|128|96|1.043|1.041|1.032|1.031|
|15|96|64|1.043|1.042|1.027|1.026|
|15|128|96|1.026|1.025|1.015|1.014|

All eight settings in [the record](readings.json) use the full unit pilot sine. At fixed age 280 the near delay slope is positive and the angle inward. At 300 both reverse. Age zero gives negligible overlap. One turn changes the strength. The passing pulse, detector, appointment distribution, chart and paired clocks matter. The **sum** is a fluence response. Uniform averaging divides by $4R+1$, and the pulse leaves. Neither stationary gravitational delay nor a common source-dependent vacuum cone follows.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation
python3 -B -W error -m "$m.flight" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/radiation
~~~
