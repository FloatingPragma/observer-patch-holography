# Can a moving field pattern carry a proper clock?

**2a · A clock with a moving axis.** On three rings of Unison Arc,
homes 0 and 1279 can follow an oscillating pattern after the drive
ends. Two stations predict the later readings at all five stations on
their ring to within 0.14% in relative norm. The axis turns both
ways in separate preparations.

**2b · Test against independent travel times.** The oscillation
runs at about 80% of the standing rate on every ring. The pulse
travel times change by more than a factor of three. No single
conversion between the two preparations makes this frequency ratio
agree with kinematic time dilation on the round paths tested below.
Two interfering waves account for the moving axis. These records
leave a transported proper clock open. Arc is the reference law.
The final law has not been found.

[Preparation and replay](turn_replay.py) · [Manifest](turns.json) ·
[Delivered extracts](turns.npz) · [Reader](turns.py) ·
[Measurements](clock_comparison.json) · [Tests](test_turns.py)

## What the two observers compare

Twelve level 3 settlements use the
[Collider Arc kernel](https://github.com/muellerberndt/large-defect-collider/tree/1510d6f5e11f963990f80451bf813f30eab4ccac).
All settled by repair. The two homes check the same active commitment.
The manifest binds each seed, input hashes, receipts, drive list
digest and extracted rate digest. Take the first 224 active reports
or all if fewer. A time index below counts matched active intervals.
It carries no prior assignment to seconds.

Use the fivefold [rotation of the contact list](../../ANGULAR.md).
Along each of the five shortest chains from corner 0 to a neighbouring
degree-five corner take the second, fourth and eighth steps. Each
orbit has five sites. Their order defines the angles
$\phi_j=2\pi j/5$. The chain counts select sites. Signal travel
times are measured separately.

| Orbit | Sites in order | Forward | Reverse | Standing | Pulse |
| --- | --- | ---: | ---: | ---: | ---: |
| Inner | 42, 44, 45, 46, 43 | 62031 | 63021 | 63022 | 63023 |
| Middle | 12, 14, 15, 16, 13 | 62033 | 63041 | 63042 | 63043 |
| Outer | 1, 7, 10, 11, 5 | 41004 | 63081 | 63082 | 63083 |

Forward runs use bookings of known long duration with new launches.
The nine other bookings are fresh. Each test uses distinct seeds.
The design is exploratory. The two receivers share the reports.
Their agreement checks delivery.

## Preparing the two patterns

Calibrate the symmetric [response](SINGLE.md) from the original
level 3 launch of seed 1804 delivered to homes 0 and 1279.
The run manifest SHA-256 is
`6ab1bb7427de80cc02afb685a51916252eeb505e809931b1df8eaef32314a904`
in the [pulse release](FLIGHT.md#replay). Use no quiet twin or
supplied round chart. The launch assumes the fitted contact classes.

For each of the first two bands above the lowest, project the five
complex values $\exp(i\phi_j)$, zero elsewhere, onto that band.
Normalize the first site's value to one. The preparation checks all
five values. Write the resulting profile as $C+iS$, its fitted
eigenvalue as $\lambda$ and $2\sin(\omega/2)=\sqrt\lambda$.
Use two momentum impulses

$$
 D_1=-C/2-\sigma\sqrt{1/\lambda-1/4}\,S,\qquad
 D_2=C-(1-\lambda)D_1.
$$

In the [linear response](IMPULSE.md), the rate at opening two
is $C$. At opening three it is $(1-\lambda)C-\lambda D_1$.
Thus at lag $t$ from opening two the predicted rate is
$C\cos(\omega t)+\sigma S\sin(\omega t)$. This calculation sets
the launch. The subsequent oscillations are tested on actual reports.

For forward motion take $\sigma=-1$ on the first band and $+1$ on
the second. Reverse both signs for the return test. For a standing
wave take both signs in the second band. Sum the impulses, scale
by $2^{14}$ and round to integers. Verify every drive on delivery,
including the absence of all later drives. The launch is distributed
over the sphere. The standing and moving preparations differ in
their band content even though their initial rate profiles agree
on the selected ring to leading order.

The two waves predict a rate proportional to

$$
 \cos(\phi_j-\Omega t)\cos(\nu t),\qquad
 \Omega=(\omega_2-\omega_1)/2,\quad \nu=(\omega_2+\omega_1)/2.
$$

Reversal changes the sign of $\Omega$. The standing rate is
$\omega_2$. A check using the recorded settings and the calibrated
recurrence predicts the rates at the ten sites **outside** the
prepared ring without fitting the new records. The relative norm
error stays below 0.21% on all nine histories. This checks an
extended field explanation of the motion.

## Reading the moving clock without the launch settings

From sites 0 and 1 solve for the complex first harmonic $z_t$
such that each rate is $\Re(z_t e^{-i\phi_j})$. Test the family

$$
 z_t=A e^{i(\alpha+\Omega t)}\cos(\psi+\nu t).
$$

The axis has two opposite ends. A half turn can be absorbed in
a sign change. Use $|\Omega|\le\pi/2$ and $0\le\nu\le\pi$ in
radians per active interval. Simultaneously shifting both angles
by $\pi$ gives identical samples. The test claims no resolution
of other winding branches.

The axis can be read even as the amplitude changes sign. Expanding
the cosine product gives

$$
 z_t^2-z_{t-d}z_{t+d}=A^2e^{2i(\alpha+\Omega t)}\sin^2(d\nu).
$$

Use $d=4$ and the first 64 samples starting at opening two. Fit
a line to half the unwrapped argument, undo the rotation and fit
one real sinusoid to the aligned signal. Freeze the fit. Compare
all five sites on the remaining writes. On moving trials the best
fixed spatial profile, even given a separate amplitude on every held
write, has over 53% relative error. Its least possible error is the
norm of all singular values after the first divided by the norm of
all singular values.

| Orbit | Forward turn | Reverse turn | Forward clock | Reverse clock | Standing clock |
| --- | ---: | ---: | ---: | ---: | ---: |
| Inner | 0.030587 | −0.030582 | 0.122821 | 0.122821 | 0.153405 |
| Middle | 0.030581 | −0.030580 | 0.122822 | 0.122825 | 0.153406 |
| Outer | 0.030586 | −0.030587 | 0.122825 | 0.122822 | 0.153405 |

## How much can the phase readings vary?

Independently reconstruct $z$ with sites 2 and 3. Allow any exact
member of the family within $\epsilon=0.01\max_t|z_t|$ of every
complex reading in a pair. This is a declared resolution, with no
assumption about the distribution of disturbances. The explicit
forecast fits both pairs throughout each record within 0.32% of
their respective maxima.

At any reading above $\epsilon$ the direction differs by at most
$\arcsin(\epsilon/|z_t|)$. Compare with the first reading, adding
the two bounds. Intersect the periodic constraints on $t\Omega$
modulo $\pi$, retaining the hull when aliases survive. Let $u,w$
be the centre and half width of the result. For each lag $d$ pick
the strongest available middle reading $z_t$. The exact recurrence
after undoing the rotation implies

$$
 \left|\cos(d\nu)-
 \Re\frac{e^{idu}z_{t-d}+e^{-idu}z_{t+d}}{2z_t}\right|
 \le \frac{2\epsilon + dw(|z_{t-d}|+|z_{t+d}|)/2}{|z_t|}.
$$

The three measurement errors contribute at most $4\epsilon$
before division by $2|z_t|$. The rotation error uses
$|e^{ix}-1|\le |x|$. Intersect the inverse cosine intervals over
all lags, keeping aliases as above. Use the hull across both pairs.
The reader uses floating point with a numerical allowance of
$10^{-10}$ in the interval comparisons.

## Testing the clock against the signal

On each pulse booking emit $2^{18}$ at the first site on opening
one. Read the [first completed rate crest](../../transit.py) in
both directions at separations $\phi=2\pi/5$ and $4\pi/5$.
Use thresholds 256, 512 and 1024. Take the range of interpolated
ages and extend each end by one interval. The two adjacent ages
are near 5.40, 11.00 and 18.43 on the three rings.

Test a stationary flat or round optical geometry with the sites
equally spaced on a circle of circumferential radius $r$. Assume
the pulse marks the shortest travel at the limiting speed $c$ plus
a nonnegative delay common across rings at each separation. For
travel time $T$,

$$
 2r\sin(\phi/2)\le cT\le r\phi.
$$

The chord is a lower bound and the circular arc is an upper bound.
Use the smallest upper marker age across the rings as the maximum
common delay. Thus a marker interval $[l,h]$ and delay limit $D$
give

$$
 \frac{\max(0,l-D)}{\phi}\le r/c\le\frac{h}{2\sin(\phi/2)}.
$$

If the observed axis were a transported clock obeying the usual
speed dependence, put $\beta=|\Omega|r/c$ and require a common
conversion $K$ between the moving and standing preparations,

$$
 K=\frac{\nu_{\rm moving}}{\nu_{\rm standing}}
 \sqrt{\frac{1-\beta_{\rm standing}^2}{1-\beta_{\rm moving}^2}} .
$$

Even the small allowed standing motion enters the bounds. Allow
separate tests for each direction and separation. The following
outer limits already disagree.

| Separation | Direction | Inner $K$ at most | Outer $K$ at least |
| --- | --- | ---: | ---: |
| 72° | Forward | 0.818 | 0.828 |
| 72° | Reverse | 0.820 | 0.828 |
| 144° | Forward | 0.815 | 0.832 |
| 144° | Reverse | 0.817 | 0.832 |

Allowing unequal nonnegative delays, the outer delay must exceed
the inner one by over 1.7 intervals at 72° and 6 at 144°.
To obtain the bound use the inner upper $K$ to maximize the outer
speed allowed by the frequency ratio. The arc inequality then
bounds the outer flight time above. Subtract that time and the
inner upper marker age from the outer lower marker age.

The exclusion concerns this interference pattern and these signal,
geometry and clock assumptions. Dispersion, unequal detector delays,
a different limiting speed and a preparation-dependent clock law
remain alternatives. The test gives no evidence against time
dilation for a material clock. The moving axis is extended and
its preparation is controlled. An independently transported
standard, depth, stable particle identity and rest mass remain open.

## Replay

Run from the repository root. The first command uses the deposited
extracts. The next two regenerate all twelve complete replays in a
fresh directory using a clean checkout of the linked Collider commit
and verify the extracted records. Use the [matching compressor](LOCAL_CLOCK.md#replay)
for the file hashes in the manifest.

~~~sh
p=model.candidate_laws.unison.round_screen.spectra.identification
python -B -m "$p.turns" clock_comparison.json
python -B -m "$p.turn_replay" OUTPUT --collider LDC
python -B -c "from $p.turns import records; from pathlib import Path; print(len(records(Path('OUTPUT'))))"
~~~
