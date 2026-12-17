# One local charge reading at a time predicts the whole moving profile

**OW-04 · 2a.** A holder can join the observation arbitrarily late.
On each of eleven three-home paths ask that holder alone about charge
at eight successive stops. On the five-home path use 25. In **every**
such window, at **each** of the 38 holders, the probability changes
by more than **6.5 percentage points**. A single ignored record at the
first exchange leaves a difference of over **1.25 points** at some stop
in every window. These are bounds on comparison frequencies across
fresh copies of the release.

The same short local record predicts where the contrast goes next
without knowing the absolute start count. Across the 38 tests, the
largest error in **688 withheld frequencies at other homes** was
below **.0007**. The comparison resolved the most likely position
in **296 of 304** later profiles. On 207 of those it was away from
the reader. Eight close calls are left undecided.

[Design](LOCAL_PLAN.md) · [Reader](local_memory.py) ·
[Simulated counts](local_memory.json) · [Interval checks](test_local_memory.py) ·
[Finite inequalities](LocalMemory.lean) · [Independent review](LOCAL_REVIEW.md)

## One example

Holder 1512738930 sees the only charge +1 in thirds, beside two
neutrals. After release the same holder supplies eight frequencies.
On fresh copies the two other holders check the forecast. Below are
the probabilities of finding that charge at 1512738943. The stops
count the receiving holder's active visits from the start of the
bank, taking the first observed list end as relative zero.

| Further visits | Predicted | Measured in simulation |
|---:|---:|---:|
| 8 | .377593 | .377738 |
| 9 | .468178 | .468322 |
| 11 | .381259 | .381289 |
| 15 | .734421 | .734440 |

Only after prediction do we unmask that the first local record was
taken at list 3209. The forecast uses a local sequence, the known
launch position and the calibrated release. No reading by a second
holder enters the forecast.

## Which records enter?

**2b · Same reconstructed field.** Use the [twelve resolved paths](FIELD_SITES.md)
on the [Level 202 opening](../../cloud/receipts/level202-r13952/manifest.json)
`20261216-v5-r13952-02`, shot zero, SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
All seven receivers identify all 38 active homes and 40 double
barriers in their four charts. The archive supplies openings, sharp
terminal readings and contact order. Later banks are simulated
follow-ups. This is the complete previously selected set of twelve
examples. There is no estimate of how often these conditions arise.

**2a · Matched stops.** Use the sharp start with one measured charge
different from the common background and zero internal flux. The
[registered release](../../SPEC.md#release-and-detection) includes every
eligible contact of the component, in its own repeated priority
order. Keep the exterior fixed. After activation apply no support or
steering. Each holder counts its continuing records, including waits.
One list advances the holder by the number of layers, or by its
degree if counting only active contacts. Match the same end of
the list by these known local appointments. No clock synchronization
in seconds is assumed. The spatial coordinates register which reading
is being predicted. The [limitations of those projections](FIELD_PLANES.md)
still apply.

At a chosen stop measure the local charge. Score one for the initial
distinctive value and zero for the background, keeping every trial.
The [field reduction](FIELD_RELEASE.md) follows each possible charge
along with its forced links. Every terminal profile contains exactly
one such reading. Unobserved tag colours give identical charge
statistics. The test below asks whether alternatives at different
positions continue to interfere. A stationary inventory alone would
fail it.

**Copy control.** Immediately after the first layer that moves the
tag, copy its position and give nobody in the later apparatus access
to that result. Before the observed window allow any common
trace-preserving, positive unital map of the reduced position process,
even a different sequence of exchanges and unread measurements.
This means the map preserves the uniform mixture. Use the same
protocol and age distribution at every stop in a bank. Within the
window require the registered free release in both arms. A reset,
feedback from the copy or sorting by its answer violates the test.
For the counts here the copied arm simply proceeds freely.

## Why one location suffices

Write $U$ for one list on the $d$ possible tag positions. Its columns
come from the [measured path and the law](field_forecast.py).
Use eigenvalues $z_i$ and orthonormal modes $V_i$. The observer $x$
chooses the phase of each so that $V_i(x)>0$. Denote by $\rho$ the
matrix of input comparisons in this basis at the first observed stop.
For a common preparation and start the measured frequencies are
$$
 p_x(t)=\sum_{ij}V_i(x)V_j(x)\rho_{ij}(z_i\bar z_j)^t,\qquad
 0\le t<L .
$$
Here $\rho$ is just a way to calculate the probabilities, with
unseen alternatives retained. There is no need to measure any
matrix element directly.

Form the matrix with columns $(1)_t$ and $((z_i\bar z_j)^t)_t$
for each ordered unequal pair. Its Gram matrix is invertible for
these paths. From the least-squares left inverse keep only rows
$(i,b)$, $i\ne b$, and divide by $V_i(x)V_b(x)$. Call the resulting
linear filter $A$. The reference mode $b$ has the largest overlap
probability $w=|V_b(h)|^2$ with the launch home $h$ on the short paths
and the third largest on the long one. Selecting only this column
avoids badly conditioned comparisons of nearly equal frequencies.

For the observed window set
$$
 u=A p_x=(\rho_{ib})_{i\ne b},\qquad S=2\|u\|_2 .
$$
The [checks](test_local_memory.py) independently assemble the
registered generators with integer fluxes, enclose their matrix
exponentials at 192 bits, order the spectral projections and
verify every detector overlap and inverse. For real inputs, stack
the real and imaginary parts of $A$ as $T$. All leading principal
minors of $2.503^2 I-TT^\top$ are strictly positive by interval
arithmetic. Thus $\|T\|<2.503$ across all 38 instruments.

**Free signal.** After any common number of complete lists, the
sharp launch has $S=2\sqrt{w(1-w)}$. The phases of the off-diagonal
comparisons change, while their magnitudes stay fixed.
Here $.2096<w<.556$, so $S>.814$. A distribution of different
untracked ages among the free copies can wash out their relative
phases. This guarantee requires the same start per bank.

**Any allowed history after the copy.** Just after the first moving
contact each of the two positions has weight below .501 by the
[exchange bound](TREE_RETURN.md). Recording the position removes
their interference. Thus $\rho\le\mu I$, $\mu=.501$, and a positive
unital map preserves this ceiling. With $a=\rho_{bb}$,
$$
 S^2/4=(\rho^2)_{bb}-a^2\le \mu a-a^2\le\mu^2/4 .
$$
This includes mixtures of the allowed pre-window controls. It is a
bound on what the single detector can report after those histories.

**Consequences for raw charge readings.** For the maximum discrepancy
$D$ over $L$ stops, the score discrepancy is at most
$2\|T\|\sqrt L\,D$. Since $\sqrt L\le5$, the two arms must differ
by over .0125 at some stop. The filter kills a constant sequence.
Subtracting the free midrange gives
$S\le\|T\|\sqrt L(\max p_x-\min p_x)$, so the free range exceeds .065.
[Lean](LocalMemory.lean) verifies the spectral moment bound and both
implications from the stated calibration. No iteration to the age
of the first observation occurs in this proof.

## Forecast without dating the first record

Under the sharp free hypothesis, set the $b$ component to $\sqrt w$
and the other components to $u/\sqrt w$. This is the current wave
up to a common phase, since the off-diagonal column is the wave
times its conjugate reference component. Normalize the estimate,
multiply the modes by $z_i^t$ and ask for the probability at each
home for $t=L,\ldots,L+7$. The frequencies from a different home
are read only after this prediction.

**A control for overinterpretation.** Remove the sharp launch
assumption. On the first path two different mixtures of stationary
modes give the first site exactly the same constant reading forever,
yet another site's rate changes by over .01. Perturb the three equal
weights along the cross product of the first site's overlap weights
with $(1,1,1)$. Scale to maximum change .3. The [control](test_local_memory.py)
preserves both the first reading and normalization. A late local
record alone need not determine every launch. The score bound does
not rely on reconstructing such mixtures.

## Error budget and checks

At $N=2^{24}$ independent copies per setting, put
$\epsilon=\sqrt{\log(2M/10^{-6})/(2N)}$, $M=1336$. Include two
arms times $2(d-1)$ real filter coordinates and $8d$ held rates
per reader. There are 33 readers with $d=3$ and five with $d=5$.
Weighted Hoeffding per coordinate and the union bound give error
$e=\epsilon\|A\|_F+10^{-8}$ on the column norm of the error, using
the actual implemented weights. The extra allowance covers numerical
calibration. Each response coefficient differs from its ideal value
by less than $10^{-11}$ across all $d^2$ matrix entries,
$\|A\|_F<4.02$, and the [checks](test_local_memory.py)
bound the reference amplitude and each forecast gate as well.

The score allowance is $2e$. The free forecast differs from the
true pure wave before normalization by at most $e/\sqrt w$ up to
the calibration rounding. The sine of the angle to the normalized
estimate is at most that error by projection onto its orthogonal
complement. It bounds every difference in single-position
probability. Add $\epsilon$ for each held measurement and $10^{-8}$
for numerical propagation. Every combined allowance is below .008.
Report a most likely position only if the gap to second place exceeds
twice the allowance.

All free lower limits exceed .807. The copied results agree with
the .501 ceiling, with the largest upper limit reaching .50384.
The observations are retrospective numerical trials with the
[design](LOCAL_PLAN.md) fixed before the draws. The registration,
activation, repeated sharp preparations, fixed exterior and terminal
meters define the scope. Mobile surroundings, identity through
arbitrary replacements, binding and proper duration remain separate.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
.venv/bin/python -B -m "$p.local_memory"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_local_memory" "$p.test_field_release"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/openwave/row_04/LocalMemory.lean)
~~~
