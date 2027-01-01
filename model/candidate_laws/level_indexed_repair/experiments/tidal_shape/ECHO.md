# How O can compare the pace of two parts of its own history

**2a and 2b · Conditional calibration.** O watches four nearby
free probes and dates repeated returns on its own local phase.
One probe must move relative to the frame set by the other three.
This suffices to reconstruct duration ratios along O's history
without assuming a steady pilot. A fifth probe also lets O recover
the whole local tidal acceleration, including the scalar that
[shape comparisons](OPTICS.md) miss.

These conclusions assume a smooth local Lorentzian description,
common free deviation and a scale comparison for light travel.
The calculations below use constructed data. The [observed returns
at 18](loops/README.md) establish order and receipt counts. They
do not yet establish that scale comparison.

## One phase return or two different tours

At each phase mark let O compare the [local range survey](FIVE.md)
with a prompt echo to tip 1. For a shrinking array with physical
separations $\epsilon J_i$ and relative velocities of order
$\epsilon$, the round trip in local phase is
$2\epsilon\omega |J_1|+O(\epsilon^2)$ with light speed one.
Here $\omega=d\phi/d\tau$ is the phase rate in O's own proper
time in the proposed description. The leading term uses direct
null propagation. Tip motion and smooth pilot drift affect the
next order. Divide half the echo phase by the surveyed distance
to tip 1. Multiply **all** surveyed lengths by that ratio.
The new common gain is $g=\omega$ to leading order. A constant
multiplicative uncertainty is harmless.

An alternative cancels a different unknown wait at each tip.
Emit at the same event and compare two tours visiting each of
three tips once. Each tip must contribute the same leading phase
delay on either tour, independent of direction, order and traffic.
The waits may vary smoothly between launches and must be at most
of order $\epsilon$ for the shrinking-array argument. The
difference of the two phases divided by the difference of the two
surveyed perimeters again gives the required multiplier. Reversing
one tour gives equal perimeters and cannot do this.

For example place tips on orthogonal axes at lengths 44, 117 and
240 in a common small unit. At O the tours 123 and 213 have
perimeters 676 and 726. Reserve 132, of perimeter 672. O predicts
its return phase relative to 123 to be $-4/50$ of the 213
difference. Reversing any tour preserves its leading phase.
A single changed turn can fail this test. A cost proportional
to each leg's length passes **all** these tests.

## A smaller test with only two moving tips

O can compare the phase rate at two marks using only two
identified free probes if their directions coincide or are
opposite at **each** mark. Between marks allow arbitrary motion
under the same symmetric deviation equation. Write $P_i$ for
half the prompt round-trip phase at each launch in the shrinking
limit, proportional to $\omega|J_i|$. Estimate the two slopes
on O's own phase. At either alignment form

$$
 W=|P_1 P_2'-P_2 P_1'|.
$$

Here and below primes mean phase derivatives. In O's effective
proper time the quantity
$J_1\cdot\dot J_2-\dot J_1\cdot J_2$ is constant since its
derivative is $J_1\cdot KJ_2-KJ_1\cdot J_2=0$.
At alignment only radial velocities contribute. Differentiating
the two phase ranges cancels the common frequency derivative.
Thus $W$ equals $\omega$ times the absolute conserved quantity
up to constant gains. **$W_b/W_a=\omega_b/\omega_a$** if
$W_a$ is bounded away from zero. The probes need not remain
aligned between the two marks. For continuous calibration use
alignment throughout or the four-tip test below. Neither method
gives an absolute conversion to seconds.

For example, take free separations $1+t$ and $3+2t$ in zero
tide and a local phase $t+t^2/2$, with $t$ O's own proper time.
At $t=0,1/4,1,3$ the four $W$ values in one normalization are
$1,5/4,2,4$. Two separations that remain proportional give zero
and cannot time this comparison. For unit directions $n_i$ at angle
$\theta$, the signed conserved comparison times $\omega$ is
$\cos\theta$ times the signed radial comparison plus
$P_1P_2(n_1\cdot n_2'-n_1'\cdot n_2)$ in the same normalization.
Bound this last term by $P_1P_2 |\sin\theta|(|n_1'|+|n_2'|)$
in nonrotating axes. A persistent common multiplier
cancels in the ratio. A drifting common multiplier biases it by
the square of that drift, as in the control below.

## The clock from a moving fourth tip

Use the echo-scaled $G$ and the coordinates $c$ of the fourth
tip relative to the three base columns. In [the range
calculation](FIVE.md), take one column of $C$. Put $v=c'$ and
$q=v^TGv>0$. Primes refer to O's local phase throughout. Since
$g=\omega$, the coefficient $\alpha$ there equals $-\rho/2$
where $\rho=(\log\omega)'$. Multiply the motion equation by
$v^T$ to eliminate the skew term. This gives

$$
 \rho=\frac{v^T(Gv'+G'v)}{q}
      =\tfrac12(\log q)'+\frac{v^TG'v}{2q}.
$$

No curvature value or rotation measurement enters this equation.
Integrating between two phase marks gives

$$
 \frac{\omega_b}{\omega_a}
 =\sqrt{q_b/q_a}\exp\left(\frac12\int_a^b
                 \frac{v^TG'v}{q}\,d\phi\right).
$$

Only first derivatives are needed in this integral. Integrate
$d\phi/\omega$ to compare durations, leaving one arbitrary unit
for O. A second moving tip gives a separate check of the rate.
A different observer needs a matched signal comparison to relate
its unit to O's. No simultaneous start or common time origin enters.

## Recovering the last component

For two independent extra motions solve for $U$ as in the five-probe
test. Its scalar nuisance term is now $\lambda=\rho'$. Hence

$$
 J^{-1}(K/\omega^2)J =
 G^{-1}(G''/2-U^TGU-\rho G'/2)-\rho'I.
$$

The derivative $\rho'$ needs third derivatives of the range data
or a separate rate bound. The trace of this expression at O
removes the remaining constant-curvature freedom in the
[five-frame reconstruction](OPTICS.md). Adding a unit of constant
curvature adds $I$ to $K$ in every unit timelike frame.
This determines a local curvature comparison in pilot units.
Separating a cosmological term from stress still needs a source
law and its physical normalization.

## The waiting-time control

Suppose an unmeasured latency multiplies the inferred gain by
$h(\phi)>0$. Write $b=(\log h)'$. The recovered rate derivative
is $\widehat\rho=\rho+2b$, so the frequency ratio acquires
$(h_b/h_a)^2$. Substitution in the full tide gives a false term

$$
 -(\rho b+b^2+b')I .
$$

The traceless response is unchanged. Even a delay with zero
value and slope at release can fake a scalar tide. With
$h=1+\phi^2$ the shift at zero is $-2I$. A bound $|b|\le d$,
$|b'|\le D$ limits the scalar error to $|\rho|d+d^2+D$.
If the endpoint log gains differ by at most $s$, the clock ratio
is uncertain by at most a factor $\exp(2s)$ in either direction.

Require the perimeter difference and $q$ to stay away from zero.
Control the shrinking-array remainder through the derivatives
used, including the third derivative for the scalar. For example,
for a squared range with fourth derivative bounded by $M$ and
error at most $e$ per mark, the third forward difference divided
by the cubed phase step $p$ has error at most
$3Mp/2+8e/p^3$ at the initial mark. This follows by averaging
the third derivative over three steps. Also propagate phase,
geometry and relay errors. No finite bound of this kind has been
measured on the present q97 histories.

Run **python3 -IBS echo.py**. The [exact controls](echo.py) recover
32 pairs of logarithmic rate derivatives and the full tide
from constructed squared ranges through third order. Varying waits
shift the scalar in all 96 tests, a constant gain changes none,
and changing a third derivative at just one tip breaks agreement.
Of 216 paired-tour controls, 108 cancel the station waits and
108 also include an undetectable length-dependent cost.
