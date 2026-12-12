# A return measured on one clock

**One reflecting row changes the strength of its echo and gives zero first-order change of its arrival time.** A second row at a different depth makes a later composite echo with an inward phase tilt. Swapping which response comes first reverses both signs. The effect comes from the changing mixture of two paths. Doubling the [one-way delay](../NOTE.md) would give an incorrect prediction.

[Replay](return_wave.py) · [Traces](traces.json) · [Checks](test_return.py) · [Independent material hand](../../clock/NOTE.md)

## Local comparison

Observer O records both the outgoing magnetic pilot and the coherent return in the same face neighbourhood. Use the two analytic pilot bands and the [iterated limits of the flight](../LIMIT.md). O compares the centroids of the intensities of the two signed ensemble means. A matched no-row copy removes the incident wave from the return. This does not require a remote timestamp. A second observer on the launch line at horizontal position $\beta R$ with $\beta=5/4$ compares its return against its own copy of the incident record. O is at $R$. Comparing these local transfer phases removes independent clock offsets. It measures a transverse tilt relative to the incident wave. The launch must still be a calibrated plane pilot over the two patches.

On separate local calibration copies O uses the [cold component hand](../../clock/NOTE.md). Reconstruct the signed charge impulse $u(t)$ from the four measured phase settings. In the isolated ground calibration $u(t)=2a\sin(Xt)$, hence $X=\arccos[u(2)/(2u(1))]$ on the measured branch in $(0,\pi)$. The recorded bins give **0.213805937 cycles per exchange time unit**. Use the resolved $X$ line, whose frequency has zero leading source change in that calibration. The additional $Y$ line would confound a single mixed phase. Each local field comparison counts $gX/(2\pi)$ cycles on this hand under the common exposure calendar. The calibration is on copies. The experiment does not establish a co-resident clock unaffected by a finite density of other material.

## Two finite paths

Rotate horizontal to the direction halfway between triangular axes 0 and 1, with positive vertical along axis 2. The source is at the origin. Use the same passive 90-word receivers, stationary opening and constant positive rate throughout. Two rows of equal dilute coverage have scaled distances $g y_i=cT_i/2$ above the sender, $T_1=4096$ and $T_2=4106$. Round to available rows before taking the weak limit. These distances separate the echo from the launch while allowing the two returns to overlap. Their separation is fixed before changing the source. Take the large horizontal ranges first. The first row's dual contact direction is vertical. The second is axis 1, inclined by 60 degrees. Thus their $(b_y^2,b_x^2)$ are $(1,0)$ and $(1/4,3/4)$.

There is no imposed mirror. At first order in probability of placement the backward fields of the individual receivers add. Keep this coefficient in the coherent amplitude **before** forming the normalized centroid. Repeated scattering between rows is higher order in placement. The experiment uses a classical comparison of means over placements, without attributing the two paths to one microscopic particle.

In these coordinates successive rows have spacing $1/2$. For row wave number $q$ the free symbol is $\lambda=4(2\sin^2(q/2)+\sin^2 q)$, $2\sin(g\nu/2)=h\sqrt\lambda$. A seam crosses $d=2b_y$ rows. The incident integrated flux on it is proportional to $(1-e^{iqd})/\lambda$. In the backward outgoing Green function the same difference occurs again, with the factor $i/(h\lambda'(q))$. This follows by taking the pole of $[h^2(\lambda(k)-\lambda(q))]^{-1}$ in the outgoing half-plane. The other spatial root is evanescent, since $\lambda=(1-\cos k)(8+4\cos k)$ and the unused zero has $\cos k=-2$. Its contribution vanishes over a nonzero scaled path. At small $q$, $\lambda\sim6q^2$, $g\nu\sim2cq$. The propagation phase from the sender to row $i$ and back tends to $e^{i\nu T_i}$. The [same weak testing argument](../LIMIT.md#the-row-propagator) applies. Away from the low-frequency interval the damped reciprocal integral is polynomially bounded in $1/g$ by taking absolute values of its denominator.

Write $C(\nu)$ for the [source response](../../NOTE.md#the-second-line-matters), $\Pi_0=2aX/(X^2-\nu^2)$ and $P=4^2/(4\kappa\gamma^{3/2})$. For an incident spectrum $w$ the return per unit placement is, through first order in the source comparison,
$$
 -i\nu P w(\nu)\sum_i b_{iy}^2 e^{i\nu T_i}
 \left[\Pi_0(\nu)+\frac{\epsilon}{x}\eta b_{ix}^2 C(\nu)\right].
$$
The second term denotes high minus reference at zero drive. Use the band-selected signal as in the [single passage](../LIMIT.md#one-band-selects-the-stationary-contribution). The first row is blind at this order to the radial change. The second row's return grows. For either row alone the ratio of changed to blank amplitude is real. Its arrival and tilt do not shift.

## What O sees

Put $m$ equal to the blank return, $v$ its derivative times $x$ and $t$ the exchange time relative to the first return. The derivative of the centroid times $R$ is $2\operatorname{Re}\langle(t-\bar t)m,v\rangle/\|m\|^2$. Multiply by the local cycles per unit above. Use the [calibrated two-site projection](../NOTE.md#what-survives-passage) with the blank echo as the angular template.

| Band centre | Blank elapsed exchange time | $R$ times change in local cycles | $gR^2$ times angular change in radians |
|---:|---:|---:|---:|
| 0.10 | 4097.46451 | +0.00257688 | −0.00339887 |
| 0.17 | 4096.26833 | +0.00329816 | −0.00385730 |

Both changes are per unit weak source rate. A common dilution cancels. Halving the second coverage reduces the first timing coefficient to 0.00131212. Equal orientations or equal depths give zero. The [tests](test_return.py) independently differentiate the frequency moment, vary the clock origins and check the backward residue. The extra delay and tilt require the chosen relative coverage, depths and orientations. These are measurable changes of a composite echo. They establish neither a propagation delay on an individual reflected path nor a gravitational change of proper time. The leading single-row null remains the direct test of that proposed echo.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.flight.echo
python3 -B -m "$m.return_wave" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${m//.//}"
~~~
