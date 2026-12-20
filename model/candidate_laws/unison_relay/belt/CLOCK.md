# How much does a transported hand tell home 11?

**One hand gives an accurate response to controlled clock tests.
The ordinary signs alone leave even a missing turn unresolved.**
A hand from 16 crosses to 11 when the double moves the other way.
Changing the six-edge source leaves this hand's response invariant
through that read. A clock interpretation needs an independent
duration against which to compare the hand.

[Preparation](PLAN.md) · [Settlements](runs.py) ·
[Delivered records](belt.npz) · [Reader](clock.py) ·
[Results](clock.json) · [Tests](test_clock.py) ·
[Separate return-time bounds](CLOCK_BOUND.md)

## 1 · Trace the clock that actually arrives

On the [L0 belt](PLAN.md) take pulse $s=-1$ with both exits and
gate $g=5$ or $6$. The recorded words show no transfer involving
16 before the gate. On write $g$ edge 10 carries one unit from
11 to 16. Home 11 ends single, reads the hand imported from 16 and
records its only sign at this gate. All twenty receivers agree on
these comparisons after settlement. An active write at each home
uses its own reference interval $\pi/(6\ln3)$.

From these records use the opening contrasts, ordered encounters
and transfer words. The predictor sees no sign, closing meter or
random seed. On each write through $g-1$ follow all three turns at
16. On $g$ follow 16's turns through the meeting, cross by the
adjoint link and take only the remaining turns at 11. The detector
projects this hand onto the registered odd-home analyser. The
[full-history predictor](../trace.py) separately reproduces these
probabilities on 22 checks without reading any signs.

**Why the source cancels.** All first opening rotations are full
turns. Let $C$ be the signed edge by ring matrix of the delivered
diagram. The six-edge addition to the initial gain is $qw$, where
$w^\top C=0$ and $w_{10}=0$. The central drift adds $qw/3$ to the
angle increments. With no further gain before $g$, the
[loop kicks](../exchange/DEPTH.md) stay identical because the extra
angle vanishes in every loop. Hence the link on 10 is unchanged.
The remaining contact turns use opening differences, insensitive
to a common shift of both readings. One must still check local order,
resets and the actual choice of 16. The reader checks this gain
history and equality of the ordered rotation products along the
hand's path. The argument stops there. A path across a charged edge
or a hand reset on the first write needs a new calculation.

## 2a · Ordinary signs and a matched control

Keep write 1 fixed. On writes 2 through $g$ test multiplying both free
angular frequencies at 16 by $r$. Keep all measured contact operations
and the detector fixed. Compute the sign probability by multiplying
the resulting five-level rotations along the path.

There are 32 fresh negative sends in each source setting. In all 32
triples the three instrument predictions agree within $10^{-11}$
and the recorded gate signs agree. The simulations use matched
detector draws, so use only $q=+1$ for the individual likelihoods.
Two signs were positive. The numbers below are natural log likelihood
advantages of $r=1$ over each rival.

| Alternative | Log gain |
|---|---:|
| No free turns after the deposit | 1.803 |
| One fewer free turn in total, evenly distributed | 0.635 |
| One additional free turn, evenly distributed | 0.042 |
| Fair binary outcome | 11.988 |
| Constant positive probability fitted on the same signs | −2.712 |

For a fixed rival the ratio of the nominal likelihood to its likelihood
has mean one under that rival, conditional on the instrument settings.
There was no earlier read of this hand that could select a surviving
outcome. Thus a gain of $\ln 100$ gives a test of size at most 0.01
per fixed rival. Only the fair comparison clears this threshold. The
fitted bias is descriptive and uses the answers.

A separate retrospective check uses the matching itself. If the
neutral rate is nominal and only the charged arm changes, two
thresholds $p_i,p'_i$ tested with the same uniform agree with
probability $1-|p_i-p'_i|$. The products over 32 matched comparisons
are 0.000213 for a stop, 0.0558 for one turn lost and 0.0487 for one
gained. This requires the paired experiment and shared uniforms.
It gives the observer in a single trial no such sensitivity.

## 2a · Calibrating the instrument by controlled repetitions

Run full turns on every contact through $g$. Bisect the detector
uniform at 11 for 16 full settlements per setting. A positive outcome
raises the lower bound and a negative outcome lowers the upper bound.
The resulting brackets use actual recorded signs and the known
laboratory interventions, separately from the probability calculation.

| Gate | Source | Initial doublet phase at 16 | Measured probability interval, rounded out | Prediction |
|---|---|---|---|---:|
| 5 | Each of −1, 0, +1 | 0 | [0.56018066, 0.56019593] | 0.56018191 |
| 6 | Each of −1, 0, +1 | 0 | [0.50901794, 0.50903321] | 0.50902629 |
| 5 | 0 | $\pi/2$ | [0.26344299, 0.26345826] | 0.26344855 |

Each bracket has width $2^{-16}$ before rounding. These 112 runs are
a controlled threshold experiment. Changing the initial phase gives a
positive control on the analyser. Changing $g$ adds a turn and changes
the incident link, both of which enter the prediction.

Let $p_g$ denote the central link angle on edge 10 just before this
transfer. It is 0.00157446 on write 5 and 0.00923633 on write 6,
rounded. With initial angle zero and the pulse the only uncancelled
first gain, use $e=-e_0$, $u=e/3$. Repeat the updates
$v=uC$, $e\gets e-0.48[\sin(v/3)+\sin(v/2)]C^\top$,
$u\gets u+e/3$ on 2 through $g-1$. Then $p_g=u_{10}$.
Use $\rho=(3+\sqrt5)/2$, $a=(5-\sqrt5)/10$, $b=1-a$.
The projected triplet amplitude splits into the fixed component
$a$ and rotating component $b$. For initial phase $j\pi/2$, put

$$
 x=[1+(g-1)r]\pi/6,\qquad v=5p_g/6+j\pi/2-\rho x.
$$

The positive probability at 11 is

$$
 P_g(r)=\tfrac14\left|a+b e^{-ix}-i e^{iv}\right|^2.
$$

The common link phase drops out of the modulus. The relative phase
$5p_g/6$ remains. Each gate leaves a second rate interval, near
0.81254 for gate 5 and 0.56283 for gate 6. **If a single constant
post-deposit rate applies to both**, then for each polarity separately
every compatible $r$ in $[0,2]$ lies in

$$
 [0.99996590,\ 1.00000835].
$$

The [reader](clock.py) uses Arb ball arithmetic at 128-bit precision.
It subdivides $[0,2]$, discards only intervals whose predicted range
misses a measured bracket, and keeps all survivors at width $2^{-22}$.
The reported enclosure allows an additive probability error of
$10^{-9}$. That tolerance applies to the ideal full-turn formula.
The accuracy of a physical clock remains open. Granting 0.001 instead
enlarges the common cover to [0.99518, 1.00491] at width $2^{-18}$.
An unknown phase, a different turn schedule or rates outside the
search range can change the bounds.

## 2b · What is still needed for a gravitational redshift?

The fitted $r$ is phase advance **per active write at 16**, read at
11. If a stationary clock's proper duration per write is unchanged,
a gravitational redshift relative to a wall observer can leave $r$
unchanged while the wall duration between those writes varies.
A test using $r$ as a lapse ratio must first measure how many wall
periods elapse between the relevant events, and calibrate the free
turns against proper duration. Even the two gate settings are chosen
experimental opportunities. A detector uniform controlled from
outside is unavailable to an ordinary observer. The [independent
return comparison](CLOCK_BOUND.md) gives a different conditional
test of two station times. No source mass, radial placement or law
of gravitational coupling follows from the hand calibration alone.
