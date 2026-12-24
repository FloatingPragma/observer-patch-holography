# Can an observer predict the reading at zero spatial response?

[Hinge Pairs](README.md) · [Plan and correction](BALANCE_PLAN.md) · [External measurements](panels.py) · [Inference](balance.py) · [Checks](test_balance.py)

**On three prepared spheres, the nonzero spatial responses of the corner differences predict a squared gap of 3 in units of the measured spatial operator.** A separate group observes the predicted temporal cosine $43/49$ at zero spatial response. A sum of corner readings with nonzero spatial response has exactly the same frequency. These two types of motion are distinguishable by comparing neighbours. No species, proper clock or physical mass is identified. The final law remains open.

## 2a · What the measurement means

Write $L$ for the signed one-contact comparison with the shared endpoint convention, and $H=-L^2$. Two comparisons measure $H$ using the initial signs and the reported triples. A spatial setting $x$ means that the comparison gives $x$ times the reported profile. Zero here means a vanishing signed spatial response. It need not mean a constant value across the screen or zero physical momentum.

The frequency variable is the squared centered difference $\nu^2=(1-\cos\phi)/2$ for phase $\phi$ **per pair** of arrivals. Test whether

$$
\nu^2=\alpha x+\beta
$$

predicts later readings on a different region. Measure $\alpha$ and $\beta$ freely for each channel. If both channels have a positive common slope and the sum has zero intercept, the ratio $\beta/\alpha$ for the differences gives a squared gap in spatial units. This interpretation depends on the specified two-contact and two-arrival comparisons.

## First failure and correction

[The initial prediction](BALANCE_PLAN.md) took two nonzero spatial settings from the first half of a regular patch and extended them to all 31 scoring homes. It failed. Already on the launch, $H^3-9H^2+18H$ gave a nonzero result at six homes on the sum and twelve on the active differences. The boundary of this failure is reproducible. It follows the parity of contact distance from the centre.

The [signed chart](../hinge/packet_clock/FIELD.md) explains why. Transport the corners in a regular disk to one common frame as in the [corner comparison](../hinge_corners/FREQUENCY.md). In this frame each component has the same signed spatial operation. On **both** halves the square of $3I-H$ on each parity of the chart coordinates is $6I-T$ after multiplying by $(-1)^{a+b}$ on doubled coordinates. For the other half one uses $(I+X+Y)^*(I+X+Y)$ instead of $(I+X+Y)(I+X+Y)^*$. The diagonal-shift pair changes sign, so its square and the cancellation of cross terms are unchanged.

The controller modulates the first half only. After the alternating multiplication, its pattern is constant or of period three in $a-b$. The second half still has the alternating factor. For the sum its triangular symbol is $-2$. For the active differences it is $1$. Indeed the incident tree side has one chart colour in each prepared disk. Carrying a corner label by one horizontal or vertical chart step changes it by opposite cyclic shifts. Thus the active difference of launch counts cycles with $a-b$ at fixed parity and sums to zero over the three residues. Multiplying by the alternating factor shifts the two wave numbers by $\pi$. The three cosines of the triangular sum then give $2(1/2+1/2-1/2)=1$. This argument concerns the preparation. The actual settings below are recovered by solving from the reports.

| Homes in the scoring panel | Channel | Relation fitted on positive powers at launch | Nonzero settings |
|---|---|---|---|
| 19 at even contact distance | Both active channels | $H^3=9H^2-18H$ | $3,6$ |
| 12 at odd contact distance | Sum | $H^3=6H^2-H$ | $3-\sqrt8,3+\sqrt8$ |
| 12 at odd contact distance | Differences | $H^3=6H^2-4H$ | $3-\sqrt5,3+\sqrt5$ |

The fits have rank two on each listed input. Applying the corresponding quadratic after removing a factor of $H$ gives zero on every measured odd profile. In particular these odd records carry **no** zero component in this comparison. On the first half the same operation isolates the zero component.

## 2b · From the other half of one disk to every home on a second

The six Level 5 disk centres, in order, are 832, 1856, 2880 and 3840, 8000, 10048. Each series of three uses the first disk for the fit, the second for the forecast and the third for the frequency coincidence. The [clock preparation](CLOCK.md) sets the contact correspondence and supplies the same grouping of arrivals. The first disk calibrates the integer gain from differential returns. The other disks check that gain. Initial counts and frame signs come from the first returns. The initial comparison reaches 25 contacts from the centre, all subsequent ones at most eleven. Complete external reports in disjoint regions supply all the means. No internal memory enters the fit.

Only the twelve odd homes of the training region enter the temporal fit. With $f_n$ a channel at normalized arrival $2n$, solve for the two coefficients in

$$
H f_1=(1-2\beta) H f_0 -2\alpha H^2 f_0.
$$

This removes any component annihilated by $H$ before solving. The [reader](balance.py) has no input count, reversal count, temporal cosine, spatial fit on the first half or expected slope. It requires a unique solution, checked in every component. The [test](test_balance.py) also changes a zero component by an arbitrary large amount in an independent algebra check.

On the second disk put $R=(1-2\beta)I-2\alpha H$. Predict $f_1=R f_0$ and $f_{n+1}=2R f_n-f_{n-1}$, using only the actual launch in this disk and the fitted numbers. This predicts **all 31 triples of corner differences and all 31 sums at each of ten later even arrivals** on every active disk. The calculation of $H^{10}$ needs at most twenty contacts beyond the innermost four. The comparisons of $H^3$ through arrival 20 require at most $4+6+20=30$ contacts of the preparation. The final return at 21 reads the preceding mean.

Independently isolate the zero profile on that disk. Apply $H^2-uH-vI$ using the measured $u,v$ in $H^3=uH^2+vH$ on each half. The first two readings give a cosine by division on a nonzero component. Check every other component and the entire continuation. The twenty-one deliveries include ten even readings beyond launch. All nineteen even-distance homes give nonzero initial projected differences on the active disk.

| Release | Active fit, forecast, comparison | Residue retained | Measured slope, both channels | Difference intercept | Direct cosine at zero |
|---|---|---:|---:|---:|---:|
| [14130254](pair_balance_14130254.json) | 832, 1856, 2880 | 0 | $1/49$ | $3/49$ | $43/49$ |
| [14130255](pair_balance_14130255.json) | 3840, 8000, 10048 | 1 | $1/49$ | $3/49$ | $43/49$ |
| [14130256](pair_balance_14130256.json) | 832, 1856, 2880 | 2 | $1/49$ | $3/49$ | $43/49$ |
| [Hinge Corners control](../hinge_corners/pair_balance_14130254.json) | 832, 1856, 2880 | 0 | $1/25$ | $3/25$ | $19/25$ |

Only 14130256 was fresh after the correction. The other results are replays. The opposite three disks have a sum slope of $1/25$ and no corner contrast. No frequency is assigned to the silence. The [tests](test_balance.py) perturb the last raw comparison to check that an error is detected. These exact integer forecasts assume the specified launch, gain and alignment. The [noise calculation for the single-home clock](CLOCK.md#resolution-and-controls) does not bound errors of the spatial fit.

**Frequency alone fails.** On the third disk apply $H(H-6I)$ to the sum on even-distance homes, isolating setting 3. Its measured temporal cosine predicts all ten comparisons of the zero setting of the differences. Both give $43/49$ on Hinge Pairs and $19/25$ on the control. Their spatial responses are respectively three times the signal and zero. The same frequency is consistent with two different physical interpretations even on one law.

## What changes with the energy and length convention?

The squared gap is 3 on these records in the stated difference convention. There is also a direct proof. At uniform $d$ the [one-step operator](README.md) gives $\nu^2=x/d^2$ on the sum and $\nu^2=(x+3)/d^2$ on differences. The relation between the two stems from the internal three-corner exchange. This is a measurement of its consequence. The memory mechanism is a design input.

Fit a straight line in **squared principal phase** instead on the two nonzero difference settings $3\pm\sqrt5$. That line predicts a value at zero strictly below the observed one. Indeed $4\arcsin^2(\sqrt{x+3}/d)$ is strictly convex there and down to zero. Its derivative is proportional to $t/\sin t$ with $t=2\arcsin(\sqrt{x+3}/d)$ in $(0,\pi)$. This increases since the derivative of $\sin t-t\cos t$ is $t\sin t>0$. Thus the difference convention matters even with exact data. A common conversion to seconds or an identification with inertial mass is open.

## A bound for every repair pattern on every level

The measured angular gap cannot become arbitrarily small merely by enlarging this sphere. For the **corner differences of the mean field**, keep the actual diagonal $D$ with entries between five and nine. Write $J=D^{-1/2}(L+K)D^{-1/2}$. The normalized variable $D^{1/2}m$ has centered derivative $J$ and $J$ is skew symmetric. On the contrast space $-(L+K)^2=-L^2+3I$, with $\|L\|\le3$ by the three signed contacts. Consequently for every vector in that space

$$
\frac{\sqrt3}{9}\|v\|\le\|Jv\|\le\frac{\sqrt{12}}5\|v\|.
$$

Each diagonal factor has singular values between $1/3$ and $1/\sqrt5$. The middle factor has singular values between $\sqrt3$ and $\sqrt{12}$. For a temporal phase per single arrival $\omega$, the centered derivative has magnitude $|\sin\omega|$, so the same bounds apply. This statement includes nonuniform repairs, does not rely on a global spatial chart and gives no bound on beat frequencies, nonlinear observables or other sectors. It neither supplies a physical scale nor excludes a lighter particle in a different channel.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge_pairs.balance 14130254
python -B -m model.candidate_laws.hinge_pairs.balance 14130255
python -B -m model.candidate_laws.hinge_pairs.balance 14130256
python -B -m model.candidate_laws.hinge_pairs.balance 14130254 --control
python -B -m pytest -q model/candidate_laws/hinge_pairs/test_balance.py
~~~

Each receipt uses the [same digest and independent replay](README.md#replay) as the corresponding law's clock test.
