# A regular driven wave from opening comparisons

## 2a · Forecast before scoring

The decoder [computes the comparisons](drive.py) from the
preparation and delivered differences $lo-hi$. At each odd contact
the lower home wins exactly when this is positive. Use the latest
legal layers derived from each home's three contacts. Check all
four digits of every recovered transaction at both endpoints
before scoring. The comparison uses no generator seed, final
load, future setting, private seal, measured hand sign, opening
average, loop or closing. The number of differences sets only
the number of predictions. Actual evidence comes from the
[full repairs](REPLAY.md). This re-evaluation is the predictor.

Keep [the two angular projections](../field_transfer.py). The
first public contrast gives the initial link rotations and
the projected angles $X_0$. Signed transactions give $J$. At
each opening the [connection](../../unison_loom/connection.py)
gives the nonlinear loop correction $m$ relative to the curl
of the accumulated central angle. This is a reconstruction
using the original update. It is an essential input. The
angle is unwrapped and its zero is fixed at the first reading.
The receiver cannot substitute just the wrapped link phase.

Use $h=1/3$ and [the prior radial calibration](../dipole_clock/INTERIOR.md).
For each degree $\ell=1,2$ let $q$ be the first Robin root
$qj_\ell'(q)+\beta j_\ell(q)=0$, with $\beta=0.3626438720$,
$v=5.379604130$, $\varphi=vq$, $k=\sqrt{2-2\cos\varphi}/h$
and $B=k\sqrt{\varphi/\sin\varphi}$. Two and three whole
turns enter respectively. Other sampled continuations remain
possible. Wall time in this chart is $u=vt$ at active label
$t$. For each real angular component keep a value $Q$ and
a rate $U$ per unit $u$. Initialize the calculator at
$Q=0,\ U=-hBX_0/v$. The predicted opening is $P=BQ$ and the
loop is $kX+m$ for $X=hP/2-vU/(hB)$. Set $I=J-hkm$ and form

$$
a=Q+I/B,\quad b=U+h^2 BI/(2v),\qquad
Q'=a\cos\varphi+b\sin\varphi/q,\quad
U'=b\cos\varphi-aq\sin\varphi .
$$

The closing is $P'=BQ'$. This recurrence gives $X'=X+hP'$,
$P'=P+J-hk(kX+m)$. In the closed control set $I=0$ throughout,
retaining the same additive correction in the loop readout.
The other control sets $m=0$ in both places. Neither control
regenerates the evidence.

Conditional on the comparisons the three noise variances in
each mode are $3,3\alpha,3$ with the [layout loop factor](../../unison_loom/relativity.py)
$\alpha$. The two angular groups have diagonal error covariance
in the ideal instrument. The comparison difference is independent
of the average, and no meter error used as a target chooses a
transfer or stop. The [score](measure.py) uses the upper tail
of a chi-square with one degree per scalar reading. This
calibration assumes the law's ideal independent Gaussian errors.
Long nonlinear replays are sensitive to floating point arithmetic.

## From a cut to a smooth interior

For a real unit-normalized spherical harmonic $Y_j$ in the
[aligned basis](station.py) let
$N_j=\int_0^1 r^2 j_\ell(qr)^2\,dr$. At each closing $u_a=av$
take the proposed field and its time derivative to be the sums
of $Q_{aj}$ and $U_{aj}$ times
$j_\ell(qr)Y_j(\hat x)/\sqrt{N_j}$. There is a smooth source-free
massless wave **inside** the ball with these samples. The boundary
must do work between them.

For a direction $n$ let $s=u-n\cdot x$. For sample $a$ set

$$
F_{a,n}(s)=\mathrm{Re}\sum_j
 (Q_{aj}-iU_{aj}/q)i^\ell Y_j(n)
 e^{iq(s-u_a)}/\sqrt{N_j}.
$$

Start with $F_{0,n}=0$. Blend $F_{a,n}$ to $F_{a+1,n}$ on the
phase interval $s-u_a\in[4.22,4.30]$ with the smooth step
$1/(1+\exp(1/z-1/(1-z)))$, where $z$ runs linearly from
zero to one. Extend the step constantly at each end. Keep
the final wave after the last step. Average the resulting
$F_n(u-n\cdot x)$ over directions with $d\Omega/(4\pi)$.
Every summand solves the wave equation. The spherical expansion
of the plane wave gives $(-i)^\ell j_\ell(qr)Y_j(\hat x)$ for
the average of $e^{-iq n\cdot x}Y_j(n)$. This proves both
prescribed samples and regularity at the centre.
[Implementation](waves.py) · [Checks](test_interior.py)

This works out to radius 1.07 since $4.30+1.07<v$. The earliest
change anywhere there is $4.22-1.07=3.15$ after the opening.
That exceeds $\pi$, the longest short arc on the unit screen.
If the opening comparisons are available at the start, a
hypothetical boundary apparatus can distribute them along the
screen before launching the next wave. Allow negligible
processing time and place the screen drive on the unit sphere.
For the small extension outside it one may instead put the
apparatus at 1.07 and use straight signals across the ball.
The longest chord from a station to that surface is 2.07.
The initial loop uses $X_0$ as a preparation input. The
initial interior here is empty. Its first nonzero field sample
is the first closing. The closed control uses the old nonzero
initial velocity throughout the interior.

The incoming solution uses no later opening comparison than
the one driving that step in this ball. It does require a
distributed controller or equivalent boundary condition.
Packets are actually delivered later. There is no claim that
the law performs this faster broadcast, that the assumed
coefficient of light travel is measured, or that every sign
has been localized in this chart. Different switch shapes
preserve the samples and alter intermediate fields.
