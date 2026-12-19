# Can the angular readings predict depth?

**Neither settlement favours the tested ball model.** On L3-717002,
the surface wave and exponential memory each predict the held angular
band better than the ball on **both detectors at both horizons**.
The kick detector also favours a zero forecast over every fitted
model. On L3-818010 every gain interval includes zero.

[Plan](RADIAL_PLAN.md) · [Receiver 0](radial.py) · [All fits, coefficients and 72 comparisons](radial.json)
· [Receiver 1279](audit_radial.py) · [Calibration tests](test_radial.py)

## 1 · Which records are held out?

Use the [two ordinary L3 settlements](../circulation/L3.md) separately,
after each receiver has its seal. These are the actual delivered
measurements used for the [memory comparison](ORDER.md). This is a
follow-up on known records. The forecasts respect the order of the
original readings. They do not establish that the receiver could have
seen the whole survey during repair.

One step is one active label at each origin, with reference interval
$\pi/(6\log 3)$. Use the graph of the delivered corners, the projections
and the magnetic kick $H_t$ from the [propagation test](PLAN.md).
Remove the constant graph mode. The next four distinct graph eigenvalues
are approximately 0.06749, 0.20064, 0.36856 and 0.42279, with
multiplicities 3, 5, 3 and 4. The next eigenvalue is 0.62962.
The gaps fix the subspaces. The identification with spherical harmonics
$\ell=1,2,3,3$ is supplied. In particular we assign the same angular
number to the last two distinct graph eigenspaces. Each component is
divided by its kick detector standard deviation $\sigma_i$, which is
constant within each eigenspace. The comparisons are invariant under
orthogonal basis changes inside each of these spaces.

Fit only components 1–8 on labels 1–128. Score only components 9–15.
The first forecast uses that component's own labels 113–128. Each
subsequent forecast uses its 16 most recent kick readings. Predict
the next kick or the sum of the next eight, advancing by the whole
horizon $h$. A later prediction can use earlier outcomes. The filter
coefficients remain fixed. There is no gap between the end of a
history window and the first target.

| L3 start | Active labels | One-step blocks | Eight-step blocks |
|---|---:|---:|---:|
| 717002 | 4,388 | 4,259 | 532 |
| 818010 | 514 | 385 | 48 |

The following opening must be present to score the second detector.
The final write is never a target. No future transfer or electric
reading enters a forecast.

## 2a · What the ball model assumes

The model reads the angular kick as a boundary measurement of a
scalar wave on a unit Euclidean ball. For a unit-norm angular
harmonic, the regular radial function is the spherical Bessel function
$j_\ell(\alpha r)$. A reflecting Neumann boundary imposes
$j_\ell'(\alpha)=0$. Use the first **eight positive roots** per
angular number. No constant radial mode is included. The first roots
are about 2.082, 3.342 and 4.514 for $\ell=1,2,3$.

The radial normalization matters because the instrument samples
the boundary. The Bessel recurrences give the derivative of
$x^3(j_\ell^2-j_{\ell-1}j_{\ell+1})/2$ as $x^2j_\ell^2$,
with all functions evaluated at $x$. Integrating up to
$x=\alpha$ gives

$$
\int_0^1 r^2 j_\ell(\alpha r)^2\,dr
=\frac{j_\ell(\alpha)^2-j_{\ell-1}(\alpha)j_{\ell+1}(\alpha)}2
=\frac{j_\ell(\alpha)^2}2
 \left(1-\frac{\ell(\ell+1)}{\alpha^2}\right).
$$

The last equality uses the Neumann condition in both recurrences.
Divide the squared boundary value by this volume norm and multiply
by the assumed mode power $\alpha^{-q}$ for $q=0$ or $2$.
Normalize the resulting positive weights $w_n$ to sum to one within
each angular group. The factor two cancels. The assumed covariance
at integer lag $s$ in kick error units is

$$
C(s)= A e^{-\gamma |s|}\sum_n w_n\cos(c\alpha_n s)
+\mathbf 1_{s=0}.
$$

The last term is detector noise. The frequency scale $c$ uses a
radius of one and counts phase per reference interval. It cannot
separate wave speed from radius. Integer sampling also identifies
frequencies related by reflection and multiples of $2\pi$.
At the upper end of the search grid some modes exceed $\pi$ per
step. No physical frequency gap follows from the fitted scale.

The surface model uses the single frequency factor
$\sqrt{\ell(\ell+1)}$. The fixed angular control uses the ball's
$\ell=1$ roots for every component. Exponential memory sets $c=0$.
For all four families, select the [grid parameters](RADIAL_PLAN.md)
by minimum one-step training loss. Use the same parameters for
eight steps. For past labels $i=-15,\ldots,0$ solve
$\sum_j C(i-j)\beta_j=\sum_{k=1}^h C(k-i)$ for the linear predictor.
The ridge control fits 16 coefficients directly to each horizon
with a squared coefficient penalty added to the mean squared error.
The final control predicts zero.

### Gain over the alternatives

Each entry is the interval for the alternative's total squared error
minus the ball's, rounded outwards. Positive favours the ball.
Totals scale with the number of blocks and the horizon.

| L3 start | Alternative | Kick, 1 | Electric, 1 | Kick, 8 | Electric, 8 |
|---|---|---:|---:|---:|---:|
| 717002 | Surface | [−503, −330] | [−615, −165] | [−2342, −1081] | [−3381, −78] |
| 717002 | Fixed angular | [53, 186] | [−5, 275] | [1564, 2837] | [847, 3442] |
| 717002 | Exponential | [−502, −329] | [−615, −164] | [−2330, −1069] | [−3365, −70] |
| 717002 | Ridge | [−828, −358] | [−1551, 828] | [−1937, 73] | [−4249, 1526] |
| 717002 | Zero | [−1392, −554] | [−2637, 608] | [−5672, −2283] | [−8558, 555] |
| 818010 | Surface | [−14, 41] | [−58, 135] | [−47, 133] | [−185, 279] |
| 818010 | Fixed angular | [−65, 59] | [−88, 144] | [−589, 333] | [−1899, 757] |
| 818010 | Exponential | [−70, 85] | [−92, 132] | [−606, 667] | [−1714, 1368] |
| 818010 | Ridge | [−88, 60] | [−293, 295] | [−685, 369] | [−2100, 919] |
| 818010 | Zero | [−47, 181] | [−388, 582] | [−432, 350] | [−954, 1169] |

The long run resolves one advantage on both instruments. At eight
steps the ball beats the fixed angular control. The surface and
exponential losses prevent that comparison from identifying depth.
On that run, a zero forecast beating the fitted filters on the kick
detector does not imply that the true kick vanishes.

### Two readings of the same target

For a block starting at $t$, sum the measured kicks. Separately,
the [electric balance](../circulation/SOURCES.md) gives an estimate
of the same sum from the projected opening meters and the recorded
transfers, $Y_{t+h}-Y_t-\sum_{s=t}^{t+h-1}J_s$. Divide both readings
componentwise by $\sigma_i$. The second comparison requires that
balance. Condition on the route and true signals. The calibrated
meter errors left over in the opening means and imaginary channels
are independent. Receiver 1279 gets another copy of the shared data.
It provides a check of delivery and calculation only.

For two predictions whose difference is $\delta_b$ in block $b$,
the error in the squared loss difference is linear in the detector
error with coefficient $2\delta_b$. Put $\eta=0.01/72$. Each
prediction is fixed before seeing its kick target. Conditional
Gaussian errors give the exponential moment bound for the cumulative
error $M$ with predictable variance $V=4h\sum_b\|\delta_b\|^2$,
$\mathbb E\exp(\lambda M-\lambda^2 V/2)\le1$. Use both signs and
take the least of $\log(42/\eta)/\lambda+\lambda V/2$ over the
21 fixed positive values $\lambda=2^{-j}$, $j=0,\ldots,20$.

For the electric detector one may condition on all kick readings.
An opening shared by adjacent blocks has opposite signs. With
$g_{bi}=\delta_{bi}/\sigma_i$ padded with a zero row on each end,
the error variance is $12\sum_b\|g_{b+1}-g_b\|^2$. Use the
two-sided Gaussian interval of error probability $\eta$.
The simultaneous allowance covers the specified gain comparisons
on these histories. It gives no prediction interval for a new run.

## 2b · Which geometry can the observers distinguish?

The fitted ball is a stationary scalar covariance, with supplied
boundary condition, radial cutoff, angular identification and
mode weights. Even a successful filter here could be implemented
as exactly the same 16 coefficients on a surface with memory.
These records leave that alternative intact. A geometric claim
would need another measurement, such as a calibrated return between
identified depths predicted using the same parameters. This test
does not measure a radius, a particle mass, expansion or gravity.

The [independent check](audit_radial.py) rebuilds the last receiver's
projections and roots, refits the prefix and verifies all rules,
losses and widths. The [algebraic controls](test_radial.py) use
synthetic arrays only for testing. From the repository root run

~~~sh
python -m model.candidate_laws.unison_shuttle.propagation.radial ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010
python -m model.candidate_laws.unison_shuttle.propagation.audit_radial ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010
python -m pytest -q model/candidate_laws/unison_shuttle/propagation/test_radial.py
~~~
