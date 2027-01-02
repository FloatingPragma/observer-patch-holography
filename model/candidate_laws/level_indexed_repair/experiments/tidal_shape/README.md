# Can three observers test gravity with drifting rulers?

**2a and 2b · Conditional implication and exact controls.**
O, B and C compare how three initially comoving separations
change shape as two pilot waves pass them. Each observer can
use a different clock. The length scale of each instrument
can drift independently, provided the change multiplies all
three lengths at that instrument equally. A forward beam
gives a prediction for C from O and B. A reversed beam can
agree at O and fail at C.

The [six-range version](OBLIQUE.md) also allows oblique probes
and unknown uniform expansion at release. It gives a rotation
control and a worked example of the two work calibrations at 18.

[Five free probes](FIVE.md) separate rotation and shear from
a tide. [Three perspectives](OPTICS.md) predict local light
focusing and distortion. With [one controlled echo](ECHO.md)
a moving fourth tip calibrates duration ratios on O's clock.

[Three final returns](THREE.md) use two free tips without
alignment. [Five local encounters](three/README.md) test the
common signal calibration with a mass ratio and a prediction
for one more track. The [fixed link at 2035](three/PAYER.md)
shows why the identity of those tracks matters even when the
same inferred ratio repeats on larger spheres.

[One direct ray](ONE_RAY.md) can replace three turns and give an interval for the fall at the middle station. [Six moments](MOMENTS.md) constrain how the responses to a compact source can vary across regions.

[Three turns](RIGIDITY.md) test the exterior profile under radial and tangential null convergence. [Two equal balls](DISPLACED.md) test the strength and predict a tangential ray’s first hit. The record replay shows why the order of two receipts matters.

This is a proposed measurement in an effective Lorentzian account.
The [four-clock experiment](../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/sky/joint/CLOCKS.md)
establishes receipt offsets. It supplies neither the two null
pilots nor a freely falling detector. The controls below use
constructed curvatures.

[One tangential visitor](VISITOR.md) and a spatial turn predict the
initial release, clock ratio and oblique track in a static spherical
account. [Weak effects](WEAK.md) gives resolution bounds.
[Gravity comparisons](COMPARISONS.md) records the evidence and the
remaining premises for OW-26 and OW-27.

## What the observers write down

At one event compare the same forward and backward null pilot
phases. Take units with local light speed one and signature
$(-+++)$. Check that the two directions are opposite in each
frame. This checks longitudinal motion. The sum of the two
future null vectors, each divided by its frequency in a given
frame, is twice the observer velocity exactly when the measured
directions are opposite. All three velocities therefore lie in
one timelike plane. An arbitrary transverse boost fails this test.

At each observer release infinitesimally close free probes
without relative velocity along an orthonormal triad, with
axis 1 pointing along the forward pilot. Use a nonrotating frame.
Let $L_j$ be the separations and let $\phi$ be the forward phase
in radians, increasing on that observer's clock. Form

$$
 F=\log\frac{L_1^2}{L_2L_3},\qquad
 Y=\left.\frac{d^2F}{d\phi^2}\right|_{\rm release},\qquad
 x_i=\frac{(\omega_-/\omega_+)_i}{(\omega_-/\omega_+)_O}.
$$

Each frequency ratio compares phase slopes on **one** observer's
clock. With velocity $v_i$ relative to O along axis 1 the two
Doppler factors are $\gamma_i(1\mp v_i)$. Hence
$x_i=(1+v_i)/(1-v_i)=(\omega_O/\omega_i)^2$, where both $\omega_O$ and $\omega_i$
refer to the forward pilot’s proper angular frequency.
A common length gain cancels inside $F$. Initial rest gives
$F'=0$, so the chain rule eliminates the phase acceleration
even for a chirping pilot. The required alignment is local at
release. A new wave launched at another event needs a separate
correspondence.

## The comparison that cancels the unknown tide

Use geodesic deviation with the
[tidal trace hypothesis](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/FiveFrameTidalTrace.lean#L5-L22).
For the fractional acceleration matrix $K$ at release,
$\operatorname{tr}K=-\operatorname{Ric}(u,u)$. The longitudinal
component $K_{11}=-R(u,e_1,u,e_1)$ is unchanged under every
boost in this plane since $u\wedge e_1$ is unchanged. Thus

$$
 Y_i=\frac{3K_{11}+\operatorname{Ric}(u_i,u_i)}{\omega_i^2},
 \qquad
 \boxed{\frac{Y_i}{x_i}-Y_O=
 \frac{\operatorname{Ric}(u_i,u_i)-\operatorname{Ric}(O,O)}
      {\omega_O^2}} .
$$

An unknown Weyl contribution to the longitudinal tide cancels.
So does any term proportional to the metric in Ricci. This is
why the comparison can work without knowing the cosmological
constant and also why it cannot measure that constant.

## Withhold C

Change the intensity of a beam parallel to the forward pilot,
keeping the pilot covector $k$, reference frames and other
stress fixed on matched preparations. Require the independent
source comparison $\Delta T=\rho\, k\otimes k$ and the
[Einstein response](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1884-L1902)
on those same records. Write $\kappa=2\pi/\eta=8\pi G_N$.
Then $\Delta Y_i=\kappa\rho+\beta x_i$. The nuisance coefficient
$\beta$ includes the change of longitudinal tide. With $x_B\ne1$,

$$
 \Delta Y_C=\Delta Y_O+
 \frac{x_C-1}{x_B-1}(\Delta Y_B-\Delta Y_O).
$$

For $x_B=9$ and $x_C=1/9$, test
$\Delta Y_B+9\Delta Y_C=10\Delta Y_O$.
The intercept $(9\Delta Y_O-\Delta Y_B)/8$ tests the
**independently** measured $\kappa\rho$. If it is fitted here,
the reserved result tests transfer alone. A reverse beam of
unit normalized strength contributes $x_i^2$ instead of one
to $\Delta Y_i$, giving a residual of $640/9$. A zero residual
alone does not establish the source or its quantum statistics.
In particular, a metric-proportional change is invisible in the
boxed comparison.

## Ten perspectives and the part of the source they can distinguish

Use the [ten specified velocities and inverse](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L31-L85).
For each boost choose its pilot line and have O measure the
corresponding shape and the local forward frequency relative
to one reference frequency $\omega_*$. Use the same event.
Multiply each boxed difference by $(\omega_O/\omega_*)^2$
on that line. The nine resulting numbers $q_i$, with $q_0=0$,
are exactly the ten contractions of

$$
 B=(\operatorname{Ric}+\operatorname{Ric}(O,O)g)/\omega_*^2.
$$

Indeed $g(u_i,u_i)=-1$. The inverse recovers all nine
independent entries of $B$, whose 00 component vanishes.
Thus equality of these comparisons is equivalent to equality
of Ricci up to a multiple of the metric in matched units and
frames. This result is restricted to the nine differences.
Other measurements can distinguish descriptions that pass it.

The [finite entropy implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L131-L154)
uses the same entropy and fixed-volume area readings, a positive
area gain $\eta$ and $C_\ell=4\pi\ell^4/15$. If the first law,
area response and stationarity errors in frame $i$ are bounded
by $e_{b,i},e_{a,i},e_{s,i}$, put
$E_i=(e_{b,i}+\eta e_{a,i}+e_{s,i})/(\eta C_\ell)$.
Subtract the O equation, since the scalar terms agree at one
event. Then

$$
 \left|q_i-\frac{\kappa}{\omega_*^2}
  [T(u_i,u_i)-T(O,O)]\right|
 \le (E_i+E_O)/\omega_*^2 .
$$

For a proposed excess source at rest with O and negligible
pressure the right prediction for the **change** in $q_i$ is
$\kappa\Delta\rho(\gamma_i^2-1)/\omega_*^2$.
A perfect fluid instead measures the enthalpy density change
$\Delta(\rho+p)$ in that expression. An isotropic vacuum term
has zero contrast. This comparison cannot identify a particle,
fix the source profile, or replace motion and lensing tests.

## Resolution and controls

* For a later phase mark $h>0$, estimate $Y$ by
  $2[F(h)-F(0)]/h^2$. A bound $|F'''|\le M$ in phase, reading
  errors at most $d$ on each $F$ and residual initial slope at
  most $b$ give error at most $Mh/3+4d/h^2+2b/h$.
  Add the two treatment bounds for a change. Bound probe size,
  phase uncertainty and relative axis drift separately.
* Use the measured frequency intervals in the positive ratios
  before applying the inverse. If the interval for $x_B$ contains
  one, the interpolation may be unresolved. If opposition or the
  target frames are approximate, also bound the longitudinal
  curvature mismatch. An unrestricted Weyl tide could magnify
  even a small alignment error.
* If every **converted** $q_i$ has error at most $e$, the largest
  coordinate error in $B$ is at most $4e/5$ for the specified
  velocities. In the linked inverse the largest absolute row
  sum with column zero omitted is
  $1/8+2(99+9)/320=4/5$. Independent signed errors can attain
  it. Include the finite entropy errors when testing a source.

Run **python3 -IBS replay.py**. The [exact replay](replay.py)
tests the three-observer prediction and reversal, forms tides
on 45 algebraic curvature examples, reconstructs the nine
components, checks constant curvature and a pressureless
source, and tests all 512 error corners. The new shape
derivation is given here. The linked Lean results supply the
inverse and error implication under their stated hypotheses.
