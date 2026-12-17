# Can one sharp activation account for the receiver's fluctuations?

**2a · Observable.** R (1600534550) scores each complete public
transcript by its reference surprise $K=-\log_2 P_0$ in bits. The comparison
uses simulated follow-ups on [v5 fork 204](../sky/METRIC.md), Level 202
job 20261216-v5-r13952-02, shot 0, seed 2026120202,
[manifest](../../../../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a.
[Receipt](result.json) checks the six homes, input hashes and preparation.
Use ready trials only, with no timing side channel. The five-answer and
nineteen-answer detectors act on separate copies at $q=1-p=1/2$, $R_0=3/4$.
Here $R_0$ is the dimensionless rim coordinate. Score the public register
alone. Adding the log of each bin's hidden multiplicity gives constant total
surprise in both experiments.

| Register | Reference masses with common denominator | Exact variance | Sample variance |
|---|---|---:|---:|
| BD blank and two letters | $(2,1,1)/4$ | $1/4$ | |
| [Five answers](../sky/report.json) | $(4,1,1,1,1)/8$ | 1 | 0.99999998 |
| [Nineteen answers](../sky/tangent.json) | six 8, three 2 and ten 1, divided by 64 | $1383/1024$ | 1.35036529 |

Each receiver bank has $2^{25}$ trials. Infer $q$ from the AC
[paired clock](../skytime/README.md) rate $\nu$ per primary and separate
[return count](../sky/balls.json) of frequency $b$. The positive root of
$q^2-bq-8\nu^2=0$ gives .500204 versus .499957 by held primary tally.
Dividing the two sample variances by $q(1-q)$ gives 4.000001 and 5.401462.
The exclusion needs no fitted clock. Rescale each surprise to $Y\in[0,1]$.
Under independent prepared repetitions each of the four sample moments
of $Y,Y^2$ errs by at most $\sqrt{\log(8\cdot10^6)/(2n)}$ simultaneously
except with probability $10^{-6}$ by Hoeffding's bound. The resulting
variance lower bounds are .99610 and 1.34406.

## 2b · An exclusion with explicit support

Grant the [central normalization](../skystress/README.md) and static
[diamond weight](../sky/STATIONARITY.md). Suppose each trial contributes
at most one sharp BD activation of Killing energy $k/\tau$, allocated
nonnegatively, with $2\pi a k/\tau=\ln2$. In bits the local weight per unit
of this activation at coordinate $s\le R_0$ is
$$
w(s)=\frac{1-\sqrt{1-R_0^2}/\sqrt{1-s^2}}{R_0}
\le w(0)=\frac{R_0}{1+\sqrt{1-R_0^2}}=0.451416\ldots .
$$
Set it to zero outside. Even an arbitrary division of the activation
gives $0\le X\le w(0)$. Thus $E X^2\le w(0) E X$ and
$\operatorname{Var}X\le w(0)^2/4=0.0509442\ldots$.
Both registers exclude $K=c+X$ for any fixed shift, even in distribution.
Conditional averaging also preserves this support. This excludes one
nonnegative activation with no other fluctuating contribution. The test
places no such bound on signed perturbations or additional stress terms.

**Independent conditional check.** On the [single-live implementation](../skycontrol/README.md)
the measured blank probabilities conditional on BD and AC are $23/64$
and $41/64$. The mean surprise contrast is $2(41-23)/64=9/16>w(0)$.
Marking every control visit gives $43/64$ on both and zero contrast.
This comparison holds the setting fixed. Along the moving fixed-volume
family the aperture changes too. The resulting derivative in bits
$\Phi=0.0968693\ldots$ lies within the bound. Indeed a uniform allocation
of one activation has $\int_0^{R_0}3s^2w(s)\,ds=\Phi$.
Equality of a first derivative is compatible with different fluctuations.

## Why changing the private routing cannot erase this test

For any fixed channel on blank, A and C write $b_*,a_*,c_*$ for conditional
means of the public reference surprise. With $x=P(A), y=P(C)$ the polar
area coefficient is $(x-y)^2/(x+y)$. Stationarity in both independent
directions means that the entropy derivative in bits cancels this
coefficient's derivative. Since the entropy derivative is the derivative
of mean reference surprise, at $(x,y)=(7,1)/16$ this forces
$$
a_*-b_*=-15/16,\qquad c_*-b_*=33/16.
$$
Consequently the span is at least three bits,
$b_*-(7a_*+c_*)/8=9/16$, and conditional means alone contribute
$585/1024$ to the variance by weights $(8,7,1)/16$.
[Lean](Variance.lean) checks the inequalities. This argument applies to
the [fixed polar channel](../sky/Tangent.lean). The five-answer echo
uses a matched setting instead.

As a control, restrict to exactly three bits of span, 64 equiprobable
completions and power-of-two bin sizes. A and C must occupy only opposite
extrema. In units of $1/64$ let $d_j$ be the blank mass at surprise $h+j$.
Then $\sum d_j=32$, $\sum j d_j=30$. The four total masses
$(d_0+28,d_1,d_2,d_3+4)$ must be divisible by $64/2^{h+j}$ respectively.
[Two enumerations](test_variance.py) give only $h=3$ and masses
$(40,12,6,6)$ or $(48,0,6,10)$. The [17-bin arithmetic control](variance.py)
realizes the former with 32 private choices per input. Its variance
$999/1024$ differs from the 19-bin value at identical conditional means.
The receiver's fluctuations therefore distinguish routings that agree on
every local first derivative.

From the RER root run

    d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skyvariance
    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyvariance.variance
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
    (cd Lean && lake env lean -DwarningAsError=true "../$d/Variance.lean")
