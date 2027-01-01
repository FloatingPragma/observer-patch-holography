# What can two outgoing particles tell the clocks?

**2a and 2b · conditional calibration.** Two outgoing tracks with equal masses and balanced transverse momentum predict a light bearing from their bearings alone. A local elastic collision of identical masses with a target at rest also predicts a clock ratio. Both claims can be tested within a single source preparation. No launch speed needs to repeat after the source changes.

The [three work directions at 18](RECOIL.md) fail the spatial balance required for the proposed free collision. The following construction gives a detector target on a different or independently calibrated instrument. Its numerical example uses supplied tracks.

## What the stations compare

Keep the [static spherical assumptions and bearing conventions](OBLIQUE.md#available-comparisons). At A choose a radial incident path. Two massive products leave in opposite transverse directions with acute angles $\alpha,\beta$ to the outward radial line, $\alpha<\beta$. Match them at a common outer ring B using stationary readers at their respective azimuths. Let $s_1=\sin^2\alpha,s_2=\sin^2\beta$ and $Y_i=s_i/\sin^2\theta_{i,B}$ for the two arrival bearings. Use positive angular magnitudes, reversing the azimuth coordinate on one path. Require free propagation, no radial turn, and the same stationary frame at launch for both bearings. The paths must give the same $\int\cot\theta\,|d\phi|$ between matched rings.

Write $r=R_B/R_A$, $n=N_B/N_A$ and $c=r/n$ with local light speed one. The [static geodesic integrals](https://arxiv.org/abs/1508.06755) give local energy at B equal to launch energy divided by $n$ and transverse momentum divided by $r$. If the common outgoing mass is $m$ and the transverse momentum magnitudes at A both equal $p_\perp>0$, then the squared launch momentum on path $i$ is $p_\perp^2/s_i$. Thus
$$
 Y_i=c^2+K s_i(c^2-r^2),\qquad K=m^2/p_\perp^2.
$$
Take the slope $L=(Y_2-Y_1)/(s_2-s_1)$. **The intercept $c^2=Y_1-s_1L$ needs no value of $K$.** A withheld light ray predicts $\sin^2\theta_{L,B}=\sin^2\theta_{L,A}/c^2$. Check positive radii and outward passage. A small difference of the launch angles can make the inference unresolved.

## Where the mass comparison enters

For an elastic collision of four identical rest masses (one incident, one resting, two outgoing), use units of that mass. Write $a=\tan\alpha,b=\tan\beta$, incoming energy $\gamma>1$ and momentum $p=\sqrt{\gamma^2-1}$. Radial momentum balance gives $p_\perp=pab/(a+b)$. With [local energy and momentum conservation](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-kinematics.pdf), the outgoing energies sum to $\gamma+1$ and the difference of their squares is $p^2(b-a)/(a+b)$. Hence
$$
 E_1=1+(\gamma-1)b/(a+b),\qquad E_2=1+(\gamma-1)a/(a+b).
$$
Setting $E_1^2-p_\perp^2(1+a^{-2})=1$ gives $(\gamma+1)ab=2$. Require $0<ab<1$. Now
$$
 K=\frac{(a+b)^2}{4(1-ab)},\qquad
 r^2=c^2-L/K,\qquad n^2=r^2/c^2 .
$$
Withhold the frequency ratio of a stationary pilot, measured on independently calibrated clocks at A and B. B must see $1/n$ times the emitted frequency. Measuring $n$ first instead recovers $K=L/[c^2(1-n^2)]$ when the denominator is nonzero. A discrepancy then tests the local assignment. At $L=0$ the common mass assumption already gives $r=c,n=1$ for finite positive $K$.

## An inelastic alternative with identical light bearings

Take $a=1/2,b=1$. In units of the incoming rest mass the two local collisions below conserve four-momentum. The second uses some kinetic energy to increase both product masses.

| Incoming $\gamma$ | Squared outgoing mass | $p_\perp^2$ | $K$ |
|---:|---:|---:|---:|
| 3 | 1 | $8/9$ | $9/8$ |
| 2 | $10/9$ | $1/3$ | $10/3$ |

Choose a common radial variable $x=\int_A ds/R$ from zero to one. In each case take $c^2=1+3x$, $L=63x/32$ and $r^2=c^2-L/K$. These define positive increasing radii with the same launch radius and $ds=R\,dx$. Both predict the same two massive bearing profiles and all light bearings. Therefore the paths also have the same azimuths as functions of $x$. At B the two squared sines are $32/703$ and $32/319$. The clock ratios are **$3/4$ and $\sqrt{1091/1280}>0.92$** respectively.

The [replay](collision.py) computes the forward bearings from energies and momenta at 101 rings and checks the analytic identity with rational arithmetic. Allow independent absolute errors up to $10^{-6}$ on both launch tangents and both squared arrival sines. Under the elastic assignment the outward-rounded interval calculation gives $0.74984<n<0.75016$. That controls numerical input error within the supplied branch. Only an independent measurement can decide the mass and clock assignments in the physical experiment.

Run `python3 -IBS collision.py` in this directory.
