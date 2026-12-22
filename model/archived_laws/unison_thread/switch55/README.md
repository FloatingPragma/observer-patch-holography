# Could every hand have stopped for write 55?

**2a · 2b.** At seal 894 observer 397 has 512 first sign readings sensitive to the free turn on write 55. Their log likelihood favours the calibrated turn over a common stop by **26.41**. With all other turns fixed, the conditional 99% confidence set for the common rate on the first triplet revolution is contained in **[0.44761, 1.17724]** times nominal.

The comparison uses the messages that reached 397. Only two of those 512 readings were made at 397 itself. They do not resolve the difference. The carried vacancy that visits 440 on this write gives no reading in the tested window. This measurement alone gives no proper time for the traveller.

[Plan and prior knowledge](PLAN.md) · [Sign receipts](receipts.json) · [Numerical results](results.json) · [Checks](test_switch.py)

## One ordinary delivery

Use [L3-1643001](../one_write/LARGE.md), all 850 active writes and consent. At seal, 397 and 440 have matching active reports. The [reader](read.py) checks the [manifest](../one_write/large.json) and each archived file, audits the commitments and verifies the named deliveries using the [return reader](../route_hand/collect.py). Use the common records through active write 75, the numerical horizon of the [earlier return study](../route_hand/README.md). No final owner signs enter. The active label is the origin's reference tick of $\pi/(6\log 3)$. The sign releases took place on the individual local clocks. Their contents are available jointly at delivery.

At the start of write 55, tag each of the 1,280 incoming hands. Apply the free turn before contacts. At every contact apply both oriented pulses. Exchange the tags and transport the hands through the link exactly at the odd splits that changed the loads. Keep track through cancellations and further exchanges within a write. A [changed home ending at one](../law.py) records a sign and resets its hand to the same preparation for both outcomes. Consequently only the **first** such sign on each tagged lineage can depend on that turn. The reverse reader starts at each recorded sign and undoes every swap, stopping at any previous read. The two lists agree exactly. A later sign at the same home can come from another incoming hand.

| First signs included | Number | Positive | Expected at nominal | Expected if stopped | Padded log advantage |
|---|---:|---:|---:|---:|---:|
| On 55 | 51 | 11 | 11.28 | 9.22 | 6.21 |
| Through 60 | 199 | 38 | 41.26 | 37.22 | 18.62 |
| Through 75, primary sample | 512 | 107 | 108.26 | 103.53 | 26.41 |
| At 397 through 75 | 2 | 0 | 0.53 | 0.47 | −0.12 |

The rows overlap. The score compares the sign at each named measurement with its own predicted probability. A total count by itself would miss much of this distinction. At 397 the two informative signs on 56 and 72 came from hands at 389 and 399 at the start of 55. Even the best equal-prior classifier using only these two signs would succeed about 57.0% of the time, calculated by summing the greater of the two probabilities for each of four outcome pairs and halving the sum. The **incoming** hand at 397 on 55 is read at 394 on that same write. The vacancy at 441 follows a different path and has a [much later release](../route_hand/README.md#the-return-to-397).

## Which hand profile is being tested?

Preserve the registered [preparation and analyser](../../unison_weave/law.py), [port pulses](../../chime/ports.py), measured openings and split words, appointment order, link evolution and every other free turn. Allow the **same** unknown free phases $(\alpha,\beta)$ for every hand entering write 55. The stationary axis stays fixed. The triplet tangent plane and doublet acquire $e^{-i\alpha}$ and $e^{-i\beta}$. For the [calibrated hand](../../unison_spindle/law.py), the nominal pair is

$$
 \theta_0=(\omega,\rho\omega),\qquad
 \omega=\pi/6,\quad \rho=(3+\sqrt5)/2.
$$

There is no sign-dependent feedback into the contact schedule. Conditioning on these recorded settings leaves independent sign draws under the specified instrument. A changed physical process could change both settings and phases. This test isolates the phase dependence of the readings conditional on the settings.

For a selected sign there is no intervening reset since the tested turn. The turn occurs exactly once. Linearity of the later operations gives its predicted positive probability

$$
 p_i(\alpha,\beta)=|a_i+b_i e^{-i\alpha}+c_i e^{-i\beta}|^2 .
$$

One reader propagates the three eigenspace projections separately using the [Mesh update](../../unison_loom/connection.py) and a latest legal order. The other applies three roots-of-unity settings to the geometric projectors, recovers coefficients by a discrete Fourier transform and uses the [series exponential and independent ring derivative](../../unison_loom/reader.py) with an earliest legal order. Both use the measured contact words and opening contrasts. The signs are withheld until the coefficient calculations finish.

The sum of absolute differences of the probability Fourier coefficients bounds the discrepancy at **all** phase pairs. Compute it as the absolute trace difference of the two coefficient outer products plus twice the sum of absolute differences above the diagonal. Its maximum is below $6.94\times10^{-8}$. Require agreement within $10^{-6}$ and allow $\epsilon=1.01\times10^{-6}$ per probability in the inference including stored rounding. This is a numerical accuracy assumption. The readers share the instrument calibration and cannot exclude a shared modelling error.

## A confidence set on the phase torus

![The retained cells cross the triplet wrap at zero and contain the nominal pair.](phases.svg)

The [plot](plot.py) unwraps the triplet phase about zero and shows all retained cells. The line shows the initial segment of the common-rate curve.

For sign $s_i=\pm1$ let $q_i=(1-s_i)/2+s_i p_i$ be the probability of the actual observation. For candidate $\theta$ use the log likelihood $\ell(\theta)=\sum_i\log q_i(\theta)$. [Subtract the allowance](score.py) in the nominal numerator and add it in the denominator. Exclude a candidate only if the lower nominal log likelihood exceeds or equals its upper log likelihood plus $\log 100$. The measured nominal versus stop log ratio is 26.41063, or 26.40664 with padding.

Under any fixed candidate the expected likelihood ratio with the prespecified nominal numerator is at most one. Hence the chance of excluding the true pair is at most 1% by Markov's inequality, conditional on the settings and assumptions. This is one test inverted at each potential truth. The numerator is never selected by optimizing over phases. The 99% statement describes this procedure on the stated model. This is a retrospective analysis of previously used records. It does not account for exploratory selection across the project.

As a sensitivity check, the nominal expectation of the unpadded log ratio against a common stop is 42.51 with standard deviation 10.00. Write $u_i(s),v_i(s)$ for the two calculated probabilities of outcome $s$ at the nominal and stopped settings. The nominal chance of failing the padded stop test is below 0.000415. Apply Markov's inequality to the square root of the reciprocal padded ratio. Independence gives the bound

$$
 10 e^\delta \prod_i \sum_{s=\pm1}
   [u_i(s)+\epsilon]\sqrt{\frac{v_i(s)+\epsilon}{u_i(s)-\epsilon}},
$$

where $\delta=10^{-7}$ is the extra log allowance on each total.

### Why the cover includes the spaces between grid points

The [region calculation](region.py) writes each observed probability as a constant plus

$$
 2\Re\left(X_i e^{-i\alpha}+Y_i e^{-i\beta}+Z_i e^{-i(\alpha-\beta)}\right),
$$

where $(X_i,Y_i,Z_i)=s_i(b_i\overline a_i,c_i\overline a_i,b_i\overline c_i)$. On a square with centre $m$ and half-width $h$ each coordinate varies by at most $h$, and the difference of the two varies by at most $2h$. The complex exponential has unit second-derivative magnitude. Its Taylor remainder gives an upper error of $h^2 C_i$ beyond the linear term in $q_i$, with $C_i=|X_i|+|Y_i|+4|Z_i|$.

Let $d_i=q_i(m)+\epsilon$. Use the tangent upper bound for the logarithm at $d_i$, summing derivatives **before** bounding the common displacement in the two phases. Throughout that square the padded candidate log likelihood is at most

$$
 \sum_i\log d_i
 + h \left\|\sum_i\frac{\nabla q_i(m)}{d_i}\right\|_1
 + h^2\sum_i\frac{C_i}{d_i}.
$$

The calculation adds $\delta$ to this upper bound and subtracts $\delta$ from the nominal numerator. It discards only fully excluded squares. Refining to side $2\pi/1024$ leaves 23,055 of 1,048,576 cells. In units of that side the triplet projection lies in $[985,1024]\cup[0,214]$, the doublet in $[78,303]$. [Results](results.json) store the joint cover as strips. Each row gives the triplet cell index and the lower and upper **boundary** indices of the retained doublet runs. Projections alone lose the phase correlation. This is an outer cover. Retained cells may include excluded points.

## A rate bound requires a range

For a single multiplier $r$, intersect each retained square with $(\omega r,\rho\omega r)$ modulo $2\pi$. On $0\le r\le12$ the doublet can wrap zero, one or two times. Intersecting the corresponding intervals gives the stated enclosure $[0.44761,1.17724]$ rounded outwards. This restriction to the first triplet turn is supplied.

No finite upper bound on elapsed time follows without further input. Let $F_n$ denote Fibonacci numbers and $\varphi=(1+\sqrt5)/2$. The recurrence gives $\rho F_n-F_{n+2}=(-1)^{n+1}\varphi^{-n}$. Thus $r=1+12F_{50}=151035228301$ has exactly the same triplet phase as nominal and a doublet phase differing by less than $2.24\times10^{-10}$ radians. This candidate survives. Arbitrarily close aliases occur at still greater durations. The observed turn is also compatible with a change in the hand frequency instead of a change in the elapsed interval.

In particular, using this test to interpret the [angular action interval](../ring_scale/GRAVITY.md) requires a relation between this common hand rate and a physical proper clock at the shell. A local slowdown on one route, a change on 54, and a jointly varying frequency or detector calibration remain separate questions. There is no inferred travel time, radius, gravitational redshift or particle mass here.

## Replay

Rows in [receipts.json](receipts.json) contain the release write, release home, incoming home on 55, observed sign, real and imaginary parts of $a_i,b_i,c_i$ and the uniform probability discrepancy. From the repository root the compact checks use the checkout. The last comparison uses the [existing full archive](../one_write/REPLAY.md). It settles no new sphere.

```sh
p=model.candidate_laws.unison_thread.switch55
d=model/candidate_laws/unison_thread/switch55
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.score" | cmp - "$d/results.json"
python -m "$p.plot" | cmp - "$d/phases.svg"
python -m pytest -q "$d"
python -m "$p.read" ../runs/thread-one-write-162-large | cmp - "$d/receipts.json"
```

Byte equality assumes the original numerical environment. Elsewhere compare provenance, releases and signs exactly and check the numerical bounds separately.
