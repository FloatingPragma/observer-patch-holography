# Which part of the small-ball calculation can observer 0 measure?

**The three lowest angular modes change in strength.** On two
individual L3 spheres the calibrated measurements distinguish two
amounts of electrical cost. On the longest history even an
[arbitrary static meter zero](FREE_ZERO.md) cannot explain away
all the variation. On a specified harmonic continuation this is
the leading electrical term in a small-ball integral. The test
does not establish a gravitational response.

[Early plan](DIAMOND_PLAN.md) · [Early readings](diamond.json)
· [Later plan](LATE_PLAN.md) · [Later readings](late.json) ·
[Independent check](late_check.py) · [Finite proof](Diamond.lean)
· [Reproduction](REPLAY.md)

## 2a · What the instrument resolves

Use [Thread's eleven verified deliveries](README.md). At seal 0
has the same active reports as the last home. Each origin uses
$\pi/(6\log3)$ per active write. We align its close $t$ with its
own next opening. A projection at equal labels across origins is a
protocol comparison. Its use as one spacelike time slice is extra.

Let $D$ be signed home-edge incidence. Project the opening averages
onto the three orthonormal gradients $D^\top v_i/\sqrt{\lambda_i}$
of the first nonconstant eigenvectors of $DD^\top$. Their
multiplicity is three on both meshes. For the prediction $x_t$ use
the change of load from opening projected on $v_i/\sqrt{\lambda_i}$.
The predicted sign convention follows the [transfer
comparison](../passage/PHASE.md). Given the measured trajectories
the projected meter $Y_t$ has mean $\mu_t$ and independent
$N(0,3I_3)$ errors in the stated instrument. The offer contrast
chooses the move and the closing meter sets priorities. Neither
uses that Gaussian average error. In these units the contribution
to the electric cost is $e_t=\|\mu_t\|^2/12$ with calibrated zero.

### Early exposures, retrospective

[Use closes 1–21](diamond.py). The stacked projection onto the
load prediction exceeds five errors on L3-1573003 and on L2
starts ending 002, 003, 005, 006 and 007. Only L2-1572006 does
so after removing static offsets, at 6.24 errors. The single
largest predicted reading, the pair with largest predicted
difference and the direction-independent centred test all miss
their thresholds on every history. This motivates keeping many
more comparisons inside each individual history.

### Later exposures, planned before measuring this contrast

The [plan](LATE_PLAN.md) at `65edc0d58` uses **all three** L3
starts and openings 23 through consent. The full histories already
existed. We reserved the later measurements for this analysis
after verifying both deliveries. They are distinct from the
earlier openings. Rank the eligible closes by $\|x_t\|^2$ using
the recorded transfers alone. Take the bottom and top quarters,
rounding down. The [reader](late.py) stores every selected label.
For $n$ closes in one group and zero calibrated separately,

$$
 V=\sum_t \|Y_t\|^2/3\ \sim\ \chi^2_{3n}(4n\bar e),
 \qquad \widehat{\bar e}=(V-3n)/(4n).
$$

The signal can differ arbitrarily across the closes. This
comparison does not assume unit gain, a proportional response or
the predicted directions. Use the same inversion on the
orthogonal complement of dimension 1,917. On the full window
remove its temporal mean from each dipole component, with three
degrees of freedom lost. This last control detects change of
vector, including mere rotation.

| L3 start | Closes | Each quarter | Low mean | High mean | Predicted difference | Interval for difference |
|---|---|---:|---:|---:|---:|---:|
| 1573001 | 22–621 | 150 | 0.264 | 1.599 | 1.355 | [0.706, 1.960] |
| 1573002 | 22–74 | 13 | 0.232 | 1.318 | 0.674 | [−0.943, 2.843] |
| 1573003 | 22–1,399 | 344 | 1.847 | 3.446 | 1.654 | [0.952, 2.246] |

The shorter run is inconclusive. For the whole varying part,
the mean cost floors are 0.0759, 0 and 0.1660. The smaller
unit-response residual tails are 0.365, 0.464 and 0.344.
For each start count four dipole endpoints, **two upper**
complement endpoints, two varying endpoints and two unit-response
tails at 0.00025 each. The combined conditional error allowance
is 0.0075. The two extra complement lower endpoints in the file
are descriptive. Including them gives 0.009. A separate calculation
checks both deliveries by divergence and verifies the quantiles
with a Poisson mixture. These bounds concern the frozen comparisons
on this instrument. They omit model error and other experiments.

The [closing measurements](SECOND.md) reproduce a positive
difference on the two longer histories using only edges whose
readings cannot affect the next priority. The [entropy test](ENTROPY.md)
exhibits a positive distinguishability bound with no change in
conditional meter entropy.

## 2b · From the three readings to one term in a proposed ball

Use the [fixed harmonic extension and cost](ACTION.md). Supply
the identification of the measured longitudinal amplitudes with
the flux inputs of that model. For each mode $i$ let $e_i$ be its
squared gradient coefficient divided by twelve. The integrated
energy per radial increment from that mode is
$e_i(\nu_i+1)(2\nu_i+1)r^{2\nu_i}$. The radius of the outer ball
is one by convention. On a concentric ball of radius $\rho$,
integrating this density against the conformal weight gives

$$
 K(\rho)=\sum_i e_i\int_0^\rho
 \frac{\rho^2-r^2}{2\rho}
 (\nu_i+1)(2\nu_i+1)r^{2\nu_i}\,dr
 =\frac25\rho^4\sum_i e_i
 \frac{5(\nu_i+1)}{2(2\nu_i+3)}\,\rho^{2\nu_i-2}.
$$

The dipole coefficient of $5K/(2\rho^4)$ is exactly one.
Every higher coefficient is at most
$(5/4)\rho^{2\nu_{\rm next}-2}$. [Lean](Diamond.lean)
checks the moment algebra, transfer bounds and sum after the
integrals and exponents have been supplied. The second degree
on L3 is 1.9940622. This is a finite spectral calculation.
There is no limit of graph refinements in the measurement.

In each group the total higher longitudinal cost cannot exceed
the measured complement cost, which also allows circulation.
Use only nonnegativity for the high group's remainder. For the
low group debit the entire complement upper bound. Thus for the
high-minus-low contrast

$$
 \Delta\!\left[\frac{5K}{2\rho^4}\right]
 \ \ge\ d-p\,\rho^{1.9881244\ldots}.
$$

| L3 start | Lower difference $d$ | Penalty $p$ | Sufficient positive range |
|---|---:|---:|---|
| 1573001 | 0.70657 | 78.786 | $0<\rho<0.09337$ |
| 1573002 | −0.94299 | 101.541 | None established |
| 1573003 | 0.95223 | 81.707 | $0<\rho<0.10652$ |

The numbers use the unrounded exponent in [the file](late.json).
At $\rho=0.05$ the two lower bounds exceed 0.50 and 0.74.
These are fractions of an **assigned** outer radius. They are
not estimates of where a hand travelled. The ordinary surface
model produces the same readings. Physical radial scale, a
common centre and a real inner aperture remain to be identified.

## Which implication is still missing?

The [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
requires a bulk entropy variation, a geometric area expansion
and stationarity at fixed proper volume on the same comparison.
[SmallBall](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean)
computes the integral of the diamond weight for constant density.
The [quantitative chain](../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean)
also states the two-preparation area interval and ten-frame
tensor test. Our measurements compare weighted sets of records.
They have yet to identify an entropy variation or a family of
equal proper volumes.

In detail, let $L$ be a lower bound above. If the **identified
total** source contrast is at least $L$ in those units, the
first-law error satisfies $|\Delta S-k\,\Delta{\rm source}|\le e_b$
and $|\Delta S+\eta\Delta A|\le e_s$ at fixed volume, then
$-\Delta A\ge(kL-e_b-e_s)/\eta$ for $k\ge0,\eta>0$.
[The finite implication](Diamond.lean) carries a further
geometric residual through to one curvature contraction.
A separate response could then be inferred below direct detector
resolution. The calibrated electrical component alone leaves
the other contributions to the **difference** unconstrained.
Nonnegative energies can have differences of either sign.
First-law normalization, state preparation, entropy, the area
response and the geometry estimates remain open. A direct
[local entropy shortcut](../entropy/README.md) already failed.

### Changing the meter zero

The calibrated differences above need the stated zero.
[An affine-response check](BALANCE.md) answers a different
question with a contrast independent of the zero. A further
[check allowing arbitrary responses](FREE_ZERO.md) excludes
nearly constant cost on the longest history. Neither control
by itself preserves the quoted radius intervals.
