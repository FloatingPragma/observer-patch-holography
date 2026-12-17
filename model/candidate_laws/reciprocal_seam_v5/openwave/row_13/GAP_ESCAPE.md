# Can both neutral singles separate the two quartets?

**OW-13 · 2a.** The [N and P lines](../row_14/BRIDGE.md) cannot evolve
entirely into two neutral quartets separated by both upper singles,
even at **one** late stop and even allowing entanglement. Two holders
can test a larger channel containing that split. On either line its
probability stays below **.9832** at every count. One extra parked
sweep extends the comparison to arbitrary preparations.

[Replay](gap_escape.py) · [Rates in billionths](gap_escape.json) ·
[Checks](test_gap_escape.py)

## Two reports and a control

**2b.** Use the [ten homes in the seven receivers' World](../baryons/GUIDE.md),
v5 job 20261216-v5-r13952-02, shot zero. The receipt pins the manifest,
homes and layers. These are simulated follow-ups with supplied
preparation, isolation and activation. Keep the [outward setup](OUTWARD.md)
with two singles of each name, common load tape, coherent cumulative
links in thirds, blank exterior, faces and shortcut held. Count
A (6,2), B (7,1,5), C (4,8,0), D (3) by left seat on the matched
local clocks including waits.

On a fresh copy at any chosen count $t$ of the **full** release ask
1557804352 and 1557806464 whether both report charge zero. Only two
uppers 44 at seats 4,5 can do so. Call this event $M$. Adding a zero
report on the cut after seat 3 requires a neutral quartet on each
side, each containing three positives and one lower. Count all trials.
Never read a trajectory.

| Chance of $M$ | Launch | Count 4 | Count 8 | Count 32 |
|---|---:|---:|---:|---:|
| N line | 0 | 0 | 0 | .01356 |
| P line | .06568 | .06568 | .06568 | .02555 |
| Split P | 1 | .25008 | .00528 | .01728 |

The [split P control](RANK_MEETING.md) has two alternating colour triples
on $+++544+++5$. In the first sweep link 2 replaces the lower at 3 with
a positive with probability $h_8$ from the [two-order turn](OUTWARD.md#the-two-visits-establish),
where the index is the absolute squared cut change. Returning to $M$
requires both flanks to stay. The prediction is
$(1-h_1)[(1-h_8)(1-h_9)+h_8(1-h_1)]=.25007831$.
Withhold exchanges 3 and 5, keeping electric waits, and the answer
stays **one**. Absolute errors of .01 distinguish the controls.

## An all-age obstruction from the same interaction

Let $p$ be the probability of $M$ at $t$. On another bank, first add
one sweep $V$ with only exchange 8 withheld, then run the identical
$t$ full counts to obtain $q$. The extra sweep has four actual records.
For **any** common input,

$$
\arccos\sqrt p+\arccos\sqrt q
\ \ge\ \arccos(.501)-\pi/4 .
$$

Thus $(p+q)/2<.9832$, and $p=1$ predicts $q<.934$. Split P at
$t=0$ shows why dropping the second bank fails for general inputs.
Any preparation stationary under $V$ has $p=q$. For arbitrary coherent
combinations of the two specified lines, even $p$ alone is below .984.

**First bound the return from the middle.** Let $U_t$ be the four
full visits starting at offset $t$. Each cut is used once. Between
two endpoints in $M$ the net number of uppers crossing each cut must
vanish. On every contributing amplitude both boundary links 3 and 5
must therefore stay, whatever the other turns do. At these visits
each sees an upper and a charged neighbour. Over all 28 charge
layouts in $M$, both absolute squared cut changes are in
$\{1,7,9,15\}$. The hop probability exceeds .499 as checked with a
rational lower bound on $\sin x/x$. On the subspace retained at
each flank the stay amplitudes have modulus at most $\sqrt{.501}$.
All other turns preserve that subspace. Thus
$\|M U_t M\|\le .501$ with $M$ also denoting the projector.
This argument sums amplitudes without inserting measurements.
In particular any one preparation has mean $M$ rate at most .7505
at two stops a sweep apart, since the sum of the two projectors
has norm at most $1+.501$.

**Next compare the two preparations.** Write $U$ for a full sweep
from A, $T$ for the first $t$ full visits. Then $U_t T=T U$.
The only generator difference between $U$ and $V$ is
$g(I-S_8)$ at C, with $g=\pi/4$ and $S_8$ the dressed swap.
For any unit input $x$ the angle $d(Ux,Vx)$ is at most $g$,
where $d(y,z)=\arccos|\langle y,z\rangle|$. Interpolate the
two C exponentials in the interaction picture. Removing the scalar
$gI$ leaves a conjugate of $-gS_8$, so the path length is at most
$g$ over the unit interval. This uses the [registered turn](../../SPEC.md#release-and-detection)
including the electric term. No fractional exposure is read.

Project $Tx$ and $TVx$ onto $M$ and normalize. The angle between
the first projected ray advanced by $U_t$ and the second projected
ray is at least $\arccos(.501)$. The triangle inequality through
$U_tTx$ and $TVx$ gives the result. Zero probabilities are immediate.
Purification allows mixtures. For angles summing to at least a required
$\delta<\pi/2$, the largest mean squared cosine is
$\cos^2(\delta/2)$. On the two-line span the [parked phases](../row_14/profile.json)
differ by less than .0128 radians with the line calibration.
Therefore $d(x,Vx)<.0064$ and the single-bank bound follows by
replacing the middle angle by $\pi/4+.0064$.

**Calibration control.** Transfer the short branch of the separate
[waiting-clock test](../row_04/WAIT_CLOCK.md) with $10^{-7}$ input-rate
errors. The [test](test_gap_escape.py) keeps the hop floor and .9832
two-bank ceiling throughout its error box. With wait ratio $\lambda$
the C difference gains $(1-\lambda)\chi E_8^2$. Its range is at most
$9|(1-\lambda)\chi|$, so centring adds at most half that to the angle,
giving less than .78543. The timing, coefficients and common release
must transfer to these ten. The one-bank results require stationarity
or the two calibrated phases for the actual parked motion.

## Independent energy check at D

On separate copies at count 3 ask for the dressed odd sign on link 3,
or all nine squared cuts. With the [matched-clock coefficients](../row_04/WAIT_CLOCK.md)
the D generator mean is $H=\sum\langle E_j^2\rangle/108+\pi a/2$,
where $a$ is the odd frequency. Every sharp layout has squared sum
at least 12. On $M$, swapping 3,4 takes an upper out, so
$M S_3 M=0$. Full support in $M$ immediately **before or after** D
requires $a=1/2$ at that end of D and the conserved D price at
least $1/9+\pi/4>.8965$ radians. The actual first D prices are .56726 N
and .44088 P. This meter includes the electric waits.

The odd rates .22814 and .14662 alone sharpen the incoming bounds.
The even projection has norm $1/\sqrt2$ on $M$. Projecting a unit
vector in $M$ onto the two signs and applying Cauchy gives
$p\le1/2+\sqrt{a(1-a)}$. With .001 absolute odd error this gives
$p<.921$ N and $p<.856$ P. The sign analyser is supplied. The
probability table uses only ordinary terminal reports.

The .9832 ceiling is a worst-case guarantee. Resolving it against
certainty requires combined errors below .0168. No sampling accuracy
is presumed. Other separations and motion beyond the guide remain
open. The D threshold is a single generator comparison, with no
account of the switch supply. It gives neither a conserved binding
energy nor a mass order.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_13
.venv/bin/python -B -m "$p.gap_escape"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_gap_escape"
~~~
