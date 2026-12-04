# What the sender can infer from six reflected signals

A stationary beacon sends light to six reflectors on the same spherical ring.
The reflectors return each signal immediately. The sender reads six elapsed
times on its own clock and sights one calibration reflector against its
inward radial marker. These observations predict the bearing to a different
reflector. On the ten-frame spherical-dust construction they also predict
the frequency ratio that two observers at smaller surveyed radii record.
The ring, angular separations, static optical action and clock calibration
belong to that construction. [Source and independent clocks](../../../../interval_echo_published_records/spherical_dust/exterior_reader.py)

## From echo counts to a bearing

Let $\theta$ be the surveyed central angle between sender and reflector,
$R$ the common areal radius, $\psi$ the acute local angle to the radial
marker, and $T(\theta)$ the sender's proper time from launch to return.
Use signal-speed units for length. Assume spherical and time-translation
symmetry, a reversible direct ray on a smooth single branch, and equal
static clock rates $N_R$ at both ends. In optical arclength coordinates the
equatorial metric is $d\sigma^2+u^2d\phi^2$ with $u_R=R/N_R$ at the ring.
The stationary path has conserved angular momentum $b=u_R\sin\psi$.
Moving one endpoint by $d\theta$ changes the one-way optical length by
$b\,d\theta$. This follows by varying the length integral. Its interior
variation vanishes on the stationary path and the angular endpoint momentum
multiplies $d\theta$. Reciprocity and the sender's clock rate give

$$T'(\theta)=2N_R b=2R\sin\psi.$$

Where $b$ decreases with $\theta$, the forward and backward secants of
$T$ bound its derivative. Let the three return counts be $n_-,n_0,n_+$
at central angles $\theta-h,\theta,\theta+h$, and let $\delta$ be the
sender's tick. Each reading allows one count for clock phase and one for
the acquisition's numerical timing allowance. Then

$$\frac{(n_+-n_0-4)\delta}{2h}\ \leq\ R\sin\psi\
\leq\ \frac{(n_0-n_-+4)\delta}{2h}.$$

At $90^\circ$ the sender also reads $\psi$ to one sight bin, with an extra
bin reserved for acquisition error. Dividing the secant interval by the
sine interval calibrates $R$. At $120^\circ$ the sender uses the other
three counts and this radius to predict $\psi$. The two endpoint observers
read equal angles by symmetry. Their finite-distance bend is
$\theta+2\psi-\pi$. A fixed additive echo delay cancels in the secants,
so absolute delay has its own comparison with the empty preparation.

## Which mass and clock ratio fit the readings?

For the dust exterior write $f=1-2\mu/r$, $u=r/\sqrt f$ and
$A=d\sigma/du=\sqrt f/(1-3\mu/r)$. For the direct exterior branch,
put $y=\sin\psi$ and substitute $u=y u_R\sec\chi$ in the angular integral.
The full separation is

$$\Theta(y,q)=2\int_0^{\arccos y} A(yu_R\sec\chi)\,d\chi,\qquad q=\mu/R.$$

$A$ decreases with $u$ outside $r=3\mu$ for positive $\mu$, and is
constant for the blank. Increasing $y$ shortens the interval and decreases
or preserves the integrand, proving the concavity used by the detector.
For fixed $y,\chi$, set $z=\mu/r$. The identity
$z\sqrt{1-2z}=q\sqrt{1-2q}/(y\sec\chi)$ shows that $z$ increases with
$q$ on the outer branch. Here $\sqrt{1-2z}/(1-3z)$ increases with $z$.
Thus $\Theta$ increases with $q$ at fixed $y$. This identifies an interval
for $q$ by bracketing the booked separation at the two measured limits on
$y$. The inference assumes this exterior action. [Hamiltonian and independent ray quadrature](../../row_26/four_routes/dust_light.py)

The inverse reader assumes the prior range $0\leq q\leq 1/32$ and encloses the outer root
$x=r_{\min}/R$ of $(1-2q)x^3=y^2(x-2q)$ by rational bisection. The angular
integral in $w=\sqrt{1-r_{\min}/r}$ has integrand proportional to
$[1+v-(2q/x)(1+v+v^2)]^{-1/2}$ with $v=1-w^2$. The enrolled rays satisfy
$x>6q$, so the integrand increases with $w$. Left and right sums on 384
panels, evaluated with outward interval arithmetic, bracket the separation.
This keeps ambiguous compactness grid points inside the reported interval.

| Spherical preparation | Bend inferred from echoes (rad) | Proper-time excess at $120^\circ$ |
| --- | --- | --- |
| Empty | $[-0.000807,0.000810]$ | Reference |
| Held matter, coupling blind to collar stock | $[0.046520,0.048089]$ | $[0.29727268,0.29727316]$ |
| Held matter, ordinary and collar stock coupled | $[0.080040,0.081574]$ | $[0.50946938,0.50946987]$ |

On the held source $h=1/1024$ rad and $\delta=2^{-24}$ in the simulator's
proper-time unit. The $90^\circ$ calibration gives $11.99715<R<12.00285$.
The held sight lies in its predicted bearing interval. The inferred
$12/1024\leq\mu/R\leq13/1024$ gives $0.14059<\mu<0.15238$ in length
units. Using the independently specified areal radii 2 and 4, stationary
emitters and receivers should read
$\nu_{\rm out}/\nu_{\rm in}=\sqrt{(1-2\mu/2)/(1-2\mu/4)}$
between 0.957875 and 0.961452. Their archived pulse counts give
0.96044207508. The held target sight, input mass, ring radius and
two-radius clock counts all stay outside the ring inversion. Both the
archive and these ring acquisitions are simulation-generated. At each
target the Hamiltonian integration and static quadrature share a shooting
radius. Their return times must agree within $10^{-8}$ time units and their
finite-distance bends within $10^{-10}$ radians. This checks agreement
between numerical solvers. The bounds on bearing and mass assume the
acquisition error lies within the allocated tick and sight bin.
[Counts and predictions](angular-radar.json) · [Executable inverse reader](angular_radar.py)

On Reciprocal Seam the fifth station of the seventeen-face clock survey
distinguishes the chosen flat ruler from its measured replies.
The survey gives five named contact addresses and local counts. Applying
this inference to them requires a shared angular survey with known increments,
an identified common-radius ring, a sight against a calibrated radial
marker and a direct reciprocal propagation branch with the stated concavity.
Inferring a clock ratio from its optical mass also requires the same source
and effective exterior action for light and clocks. The two lapse functions
on the six-owner chart give different bearings inside a region without
surveyed beacons. A ring forecast there cannot supply the measurements.
[Reciprocal Seam clock survey](../../row_26/instrumented_survey/README.md) · [Two admissible clock maps](../LIGHT_AND_CLOCKS.md)

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer.angular_radar
~~~
