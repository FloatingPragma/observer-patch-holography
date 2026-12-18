# Can a hand test the action without a stopwatch?

**Proposed experiment for observer 0.** Give the same selected
angular mode three pulses from a reset hand. Repeat with all
three signs reversed and with the coupling off. A signed
comparison above 0.32 would challenge every fast clock in
the [specified shell timetable](SHIFTED_FLIGHT.md) under the
calibrations below. This uses the measured L2 dipole noise.
It needs no choice of source power. The three pulses and the
analyser settings require additional apparatus. The recorded
histories contain no such intervention.
The [hand paths and resets](HAND_ROUTES.md) show which
controls a sequence of native exchanges lacks.

[Design and reader](pulse_clock.py) · [Wavefunction check](test_action_clock.py)
· [Algebra](PulseClock.lean) · [Action and noise](ACTION_CLOCK.md)
· [What existing signs can see](SIGN_IMPULSE.md)

## 1 · What would the apparatus have to do?

Use the first real L2 dipole mode of the
[measured frame](../unison_loom/surface.py) and the same
central generator $Y$ as for [transports](PARTNER.md).
Its first and fourth entries are $1/3$ and $-1/2$. In
independent replicas prepare an even home, observer 0, with
its usual equal superposition in these two components.
Let 319 check the shared settings and result counts.
Use the same mode, normalization and preparation as in the
L2 comparison. A laboratory controlling a projected mode
would need access to the weighted contributions from across
the sphere. The existing detector at one seam gives no
such actuator.

In each trial use the public canonical coordinate at three
successive samples, just before the same operation in each
cycle. Couple the same hand to these samples with
$\exp(i s\lambda w_j Y X_j)$, where $s=0,+1,-1$ labels
the trial and

$$
\lambda=128,\qquad (w_0,w_1,w_2)=(1,-2g,1).
$$

Use $c=\cos\theta=0.9851221\ldots$ from the L2 dipole
step. Set $g=c$ with $|g-c|\le0.005$. Require equal outer
strengths and the same gain in both orientations. The
absolute coupling to the public coordinate needs independent
calibration. Keep the oscillator coherent, the hand unmeasured
between pulses and all intervening hand operations block
preserving. The oscillator in the absence of the pulse
coupling must have the stated linear response plus a classical
drive independent of the trial arm. In particular switching
the hand must not reassign the drive or select different
openings. The test allows a prescribed impulse. It requires
control of other interactions with this mode.

## 2b · Why reverse the pulses?

Use the [public commutator](RECIPROCAL.md) $[X,P]=6i\epsilon$
and the actual linear step $P'=P-h k^2 X+\mathrm{drive}$,
$X'=X+h P'$ with $h=1/3$. Thus $c=1-h^2 k^2/2$.
In the interaction picture the unperturbed coordinates obey

$$
X_2-2c X_1+X_0=d,\qquad
[X_0,X_1]=[X_1,X_2]=6ih\epsilon,\quad
[X_0,X_2]=12ihc\epsilon .
$$

Here $d$ is a scalar displacement. For linear quadratures
the commutators are central. The Weyl product in chronological
order, last pulse on the left, is therefore

$$
\exp\left(i s\lambda Y[d+2(c-g)X_1]
-6i s^2 h\epsilon(2g-c)\lambda^2Y^2\right).
$$

The second term is half the sum of the three pairwise
commutators of the exponents. Their coefficients are
$-2g,2c,-2g$. At exact balance the oscillator displacement
cancels for every input. The quadratic phase survives.
With a common middle error a residual displacement remains.

Let $C_s$ be twice the first to fourth coherence of the hand.
Assume a fixed prepared hand independent of the field and the
same bare hand evolution on every arm. Since the difference
of the squared entries of $Y$ is $-5/36$,

$$
C_+=C_0 e^{i\delta}z,\quad C_-=C_0 e^{i\delta}\bar z,\quad
\delta=\frac5{18}(2g-c)\lambda^2\epsilon .
$$

Here $z$ is the expectation of the residual displacement with
coefficient $5\lambda/6$. The reversed displacement gives
its conjugate even for an unknown field state. A common
distribution of independent scalar offsets is allowed.
No contrast is guaranteed. Complete loss of coherence
gives no discrimination.

## 2a · What would the observers compare?

Read the usual two-component interference at analyser phases
$0,\pi,-\pi/2,\pi/2$. With the convention
$p_s(t)=p_{\rm base}+\operatorname{Re}(e^{it}C_s)/2$,
take the first difference as the real part and the second
as the imaginary part. Project the estimate to the closed
unit disc. Record

$$
J=\operatorname{Im}(C_+C_-\overline{C_0}^{\,2})
=|C_0|^4 |z|^2\sin(2\delta).
$$

The product removes an unknown common rotation of the hand.
A classical commuting drive independent of arm gives zero.
An extra arm-dependent rotation or classical feedback can
fake a signal and needs an independent control. Use zero
strength and a deliberately unbalanced middle pulse as
controls. Check both orientations, all trigger failures,
and the order and calibration of the samples. A claim
using this comparison needs the same public action in
the quiet preparation and in the actuator.

Give each of the twelve settings 16,384 independent trials.
For $N$ trials per setting the chance that any frequency
misses its probability by more than
$\sqrt{\log(24/0.01)/(2N)}$ is at most 0.01 by Hoeffding
and a union bound. Each coherence then misses by at most
$2\sqrt2$ times that bound. Projection cannot increase the
distance to the true coherence. Telescoping the four factors
bounds the error in $J$ by $8\sqrt{\log(24/0.01)/N}<0.175$.
This budget assumes complete calibrated binary reads. It
does not account for missing trials, drift or correlated
instrument errors.

## What clock would a positive result challenge?

From the [four L2 dipole panels](ACTION_CLOCK.md), use
$6\epsilon u<0.05468$ at lower tail 0.005, allowing extra
independent displacements. This uses one positive thermal
action on the whole dipole band. The bound follows from
$v\ge 2\epsilon u/\theta$ without identifying a current
gain. Under the static conversion $\kappa=2\pi u$ a positive
$J$ then requires

$$
\kappa J \le
2\pi\,(0.05468)\frac5{54}(c+0.01)\lambda^2 .
$$

For the [23 synchronous exchanges](SHELL_FLIGHT.md), use
the actual 0 to 64 direction chord above 0.16 and $a\ge3$.
At $\kappa\le7500$ the total light delay is at least
$46\operatorname{asinh}(1800)/7500>0.05022$ periods. Only
0.05 is allowed. At larger rates $J<0.070$. A measured
value above 0.32 instead gives $\kappa<3600$, including
the stated sampling error. Thus the two predictions
separate. The 0.005 and 0.01 allowances cost at most
0.015 for this fixed comparison. The archive was explored
in choosing the design. Fresh matched noise measurements
would allow a prospective joint test.

**Power control.** Take exact balance, a fixed scalar drive
and $\epsilon=1/(6\cdot1024)$ as a supplied alternative.
For two ordinary free hand turns with no other mixing,
$|C_0|\ge\cos(\pi/6)$ since the first component is a
convex combination of phases separated by $\pi/3$.
Then $J\ge0.559$. The [numerical check](test_action_clock.py)
composes the three translations on position wavefunctions
for both components and integrates their overlap. It covers
zero action, both signs of the middle error and a smaller
action. These are control calculations. A small observed
value would leave several phases and apparatus explanations
tied. The experiment alone gives no absolute proper period,
particle identification or mass.

## Reproduce the predictions

~~~sh
python -B -m model.candidate_laws.unison_spindle.pulse_clock
python -B -m pytest -q model/candidate_laws/unison_spindle/test_action_clock.py
~~~
