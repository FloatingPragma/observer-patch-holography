# Can Y tell how fast D ticks?

**2a · Yes, to a bounded resolution on this preparation.**
An oscillator between H and Y can measure the rate of the
[paired clock](../../common/settled/skytime/README.md) at D.
Let D report a tick and Y report whether a charge arrived.
On copies of that experiment, the frequencies at Y constrain
D's long-run rate to intervals narrower than .0048 ticks per
pair in all twelve settings. A further delay tests this
inference with 36 withheld frequencies. All agree. Reusing the
earlier delay fails in each setting.

The simpler experiment with only a first tick can give the
wrong answer even when it predicts every later reading.
The distinction matters for spectroscopy. A sharp running
oscillator loses contrast when sampled at these tick dates,
even with a fixed advance on every pair.

[First test](TICKS_PLAN.md) · [Extension](TICKS_EXTENSION.md)
· [Simulation](ticks.py) · [Record](ticks.json)
· [Reader](dial.py) · [Independent check](test_ticks.py)

## What the observers do

Use the [H,Y preparation](../../common/settled/raytensor/clockpath/README.md#2a--an-electric-clock-on-the-same-connected-tree)
at fork 204 on Level 202 job 20261216-v5-r13952-02,
seed 2026120202, shot zero. The manifest SHA-256 is
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a.
Add 1600534000 to DBACXZUTHY = 782,777,730,731,728,776,729,550,556,559.
Here X,Z are the helpers called H,J in the [six-home flight](README.md).
The archive supplies the opening. The later readings are
simulated on fresh copies. Include TH in the electric price
and keep its exchange off.

* H starts with the positive unit in thirds and Y with a neutral.
  Take one HY pulse. Leave HY exchange off until a stop,
  then take one more pulse and ask whether Y carries the charge.
  Retain both answers. There is no intervening charge reading.
* D sends the source neutral to A by two DB and two BA visits.
  Apply the [polar word and the sixteen visits of its analysis](../../common/settled/skyflight/shared.py).
  Ask which of DBACXZ contains the neutral. Count D,B,C as
  plus and A,X,Z as minus. This full position measurement
  replaces the successive search. Check all six probabilities
  in both search orders. Return from position $j$ counting D as
  zero, by two visits to each of the $j$ preceding links.
* Split at DB and read D or B for an independent fair bit.
  Restore D with two DB visits on B. Thus a round uses
  $4+|w|+16+2j+1+2b$ comparisons for bit $b=1$ on B.
  Either fill to 40 or 80 with visits to vacant XZ, or keep
  that variable cost. The next round starts again at D.
* In successive pairs, add the first bit and subtract the
  second from a tally initially zero. Write a tick on a polar
  disagreement or a zero tally. Reset the tally at every tick.
  Stop at tick one, two, three or five on separate copies.
  The extension also stops after one pair regardless of a tick.
* A delay uses 144 visits to vacant XZ. Add zero to three
  delays after a stop to read the oscillator. A different
  intervention adds one or two such delays to **every pair**,
  including the last, before acting on its tick. All choices of
  service and the coordination of stops are supplied. No
  duration is inferred for recording or controller operations.

The charge and neutral evolve on the same connected tree.
The [full generator](../../common/settled/raytensor/clockpath/probe.py)
checks the invariant block inside 360 words. On a neutral visit
the two HY alternatives differ only by a phase of $-1/108$
radians. The source position projector acts on the neutral
factor alone. Once D is restored, the next pair of rounds is
fresh. Products of the recorded branches therefore suffice.
The simulation uses the [Collider columns](../dimer/columns.json)
and propagates complex weights on the unfinished tally through
320 pairs. The omitted probability is at most $(113/128)^{320}$
because every pair disagrees with probability at least $15/128$.

## Recovering a phase without the service key

Write $F$ for the mean phase factor up to the stop. With $i$
terminal delays the probability at Y has the form
$p_i=a+\Re(c x^i F)$. This follows by adding the two paths
between the HY pulses. Calibrate on immediate stops with $F=1$.
Then $\Re x=(p_3-p_2+p_1-p_0)/(2(p_2-p_1))$ by the cosine
recurrence. Choose negative imaginary part for $x$ and recover
$a=(p_2+p_0-2p_1\Re x)/(2-2\Re x)$. The first two readings
give the real and imaginary parts of $c$. On each later bank
they give $cF$. The third reading checks the fit. Conjugating
everything gives the same frequencies. A charge copy just
after the first pulse removes the contrast and the reader
declines to calibrate.

Let $d$ be the chance of opposite polar reports. At an identical
phase factor $z=\exp(-i\phi)$ on every pair, the
[waiting-time series](README.md#uncertainty-and-replay) gives

$$
 F=1-\frac{1-z}{\sqrt{1-(1-d)z}},\qquad
 W=(1-F)^{-2}=\frac{z^{-1}-1+d}{z+z^{-1}-2}.
$$

Thus $\phi=2\operatorname{atan2}(1,-2\Im W)$ modulo a
turn and $d=2(1-2\Re W)/(1+4(\Im W)^2)$. At $z=1$ the
fringe is independent of $d$. Otherwise, in these preparations,
both waits of one and two pairs have positive probability,
so $|F|<1$. Substituting the mean wait into a pure phase
would instead give unit modulus. The measured upper bound
is .917. The electric advances on the fixed programs include
$80/108$ and $160/108$ radians per pair respectively across all
four polar words. Their interval radii are below .000105.

For independent successive waits the response at tick $k$
is $F^k$, even when a pair's duration depends on its answers.
All 108 frequencies at ticks two, three and five agree. Yet
on every variable program the constant-phase estimate excludes
the true $d$ and fails the first-tick test with one added delay
per pair. The eight fixed programs pass both tests.

## Bounding the rate with a variable reset

Let $U$ be the phase factor of one complete pair before the
extra delay. Write $A=\mathbb E U$. Let $b_j$ be the expectation
of $U$ times the indicator of equal polar reports and transverse
increment $j$. Swapping the two fresh rounds preserves their
total phase and reverses the increment. Hence $b_+=b_-=b$.
Put $B=b_0+2b$ and $E=b_0-2b$. The analysis below allows
correlations of the phase with the records within each pair.

With extra factor $x$ per pair, the weighted sum of paths
of equal reports ending at zero is the constant coefficient
in the Laurent series of $[1-x(b_0+b(t+t^{-1}))]^{-1}$.
Expanding in the two moving steps gives
$[(1-Bx)(1-Ex)]^{-1/2}$. Every path of equal reports has
a last visit to zero. Divide the total $1/(1-Bx)$ by the
return sum to get the sum of weights of surviving paths
$S=\sqrt{1-Ex}/\sqrt{1-Bx}$. Both series converge absolutely
since $d>0$. Append one pair to every survivor. Removing
the nonempty survivors leaves the first-tick weight
$F_x=1-(1-Ax)S$. The roots are continuous from $x=0$.

Measure $A$ by stopping unconditionally after one pair.
For $x=1$ and the calibrated delay, compute
$Q_x=[(1-Ax)/(1-F_x)]^2$. The two equations
$B-Q_x E=(1-Q_x)/x$ determine $B,E$ when the $Q_x$ differ.
Keep the unsquared equations as checks. The triangle inequality
on opposite reports gives $|A-B|\le d$. On equal reports
the probability of zero increment equals the probability of
nonzero increment, by the independent fair bits. Applying the
same inequality separately gives

$$
 |A-B|\le d\le\min(1/2,1-|B+E|,1-|B-E|).
$$

The limiting rate is $\sqrt d$ per pair. These bounds need
no sign tape, polar word, comparison count or cost model.
Predict $F_{x^2}$ with the recovered coefficients. On each
setting its three new Y probabilities have interval radii
below .003. Each triple distinguishes the added service from
both earlier settings.

| Polar word | Known $d$ for audit | First-tick estimate assuming constant phase, variable program | Bound allowing variable phase, same program |
|---|---:|---:|---:|
| 0 | .5 | .4973–.4981 | .4982–.5000 |
| 01 | .21875 | .2215–.2219 | .2176–.2211 |
| 0101001 | .32373046875 | .3341–.3346 | .3224–.3262 |
| 0001011 | .1171875 | .1173–.1176 | .1161–.1194 |

The width can be intrinsic. In the class of arbitrary phase
mixtures take $A=.7,B=.6,E=0$. Draw a sign phase of mean
$.6/(1-d)$ on equal reports and $.1/d$ on disagreements,
independently of the fair bits. Every $d$ from .1 to .4
then gives these same three coefficients and all the same
electric fringes. This example tests identification in the
larger class. It makes no claim that these phase mixtures
occur in this preparation.

## Uncertainty and scope

The 260 questions use $N=2^{44}$ independent grouped draws
each, from probabilities rounded to ten decimal places.
Use $\sqrt{\log(86000)/(2N)}+10^{-9}$ per frequency and
propagate balls through the inversion. The union bound on
sampling failures is below .0075 for up to 320 questions.
An independent calculation uses exact Gaussian integers
for the neutral populations and ball arithmetic on the
return series and HY exponential to check the numerical
allowance on every sampler input. Each inferred rate interval
overlaps all three matching [paired tapes](README.md) from
the other experiment. Those twelve tapes share a .0025
failure budget, giving at least 99% joint sampling coverage.
The same tapes are reused across services.

**2b · Physical scope.** Y reads a rate of D's writing rule
and tests whether its own phase is uniform per pair. A
phase modulo a turn leaves windings tied. Identifying either
rate with independent proper time, showing a response to
gravitational stress and identifying an intrinsic rest line
of a released particle remain open. The field, the charge
preparation and the coordination of D and Y are controlled.

Use the [same environment](README.md#uncertainty-and-replay)
and run

```sh
python -m "$m.ticks"
python -m "$m.dial"
```
