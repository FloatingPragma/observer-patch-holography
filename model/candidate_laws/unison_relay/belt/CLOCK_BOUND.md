# Which static clocks could agree with the two returns?

**One extra response opportunity tests the clock ratio without
assigning a radius.** Suppose home 11 answers on either its fifth or
its 33rd active write. If the first changes back at home 1 fall on
writes 8 and 36, the difference is 28 sender periods. With stationary
propagation and first-arrival sampling, each period at 11 takes
strictly between $27/28$ and $29/28$ periods at 1. This comparison
concerns controlled differences across histories.

[Preparation](PLAN.md) · [Settled comparisons](README.md) ·
[Lean implications](Belt.lean)

## 1 · The source in the clock comparison

On the first 36 writes let $E$ be the central electric means in the
blank arm, restricted to edges 15, 17, 21, 22, 25 and 29. Use the
[kinetic calibration](../../unison_loom/ACTION.md) and the same exit
in each arm. On this cut $w=(1,1,-1,-1,-1,-1)$ comes from differences
of the inside indicator. A loop has zero signed sum of those
differences. Adding the gradient to the first transfer changes the
electric field by $qw$ and adds a central block phase to the link
on each drift. The phase cancels around each loop. As long as later
transfers agree, the [induction](../../unison_thread/caps/README.md)
therefore preserves this electric difference and the loop energy.

In the blank arm, the opening pulse and subsequent exit current
are off the cut. Loop kicks have zero projection on $w$. Thus
$w\cdot E=0$ throughout this comparison, including after the exit.
The additional kinetic cost is

$$
 \Delta K=\frac{\|E+qw\|^2-\|E\|^2}{12}
 =\frac{q^2}{2}+\frac{q}{6}w\cdot E.
$$

Either polarity adds $1/2$. Averaging the two signed arms also
cancels the linear term with arbitrary shared additive meter errors.
Reading that average requires matched preparations. The cost belongs
to a calibrated field term. Identifying total gravitating stress
requires independent accounts for preparation, supports, detector
work, pressure and boundary flux.

For example, if a tested timing contrast has the law
$\delta t=g\Delta K+r$ with independent bound $|r|\le\epsilon$,
then $|\delta t|\le\tau$ gives $|g|\le 2(\tau+\epsilon)$.
Allowing unrestricted $r$ leaves every $g$ possible. The timing
contrast and its uncertainty must be in the same units. Agreement
of integer return labels alone gives no zero-error time equality.

## 2a · Cancel an unknown delay

Each origin uses $\pi/(6\ln 3)$ per active write in its own modular
reference. Normalize proposed comparison time to the period of
home 1. At fixed pulse and belt setting compare the two forced exits
to identify the earliest return. Repeat at a gate $n$ writes later.
Suppose the actual arrival times $t,u$ lie in the recorded bins
$(i-1,i]$ and $(i+n-1,i+n]$. With a common relative clock rate $Z$
and a change $r$ in travel or apparatus delay,

$$
 u-t=nZ+r,\qquad |r|\le\epsilon
 \quad\Longrightarrow\quad |nZ-n|<1+\epsilon .
$$

The unknown fixed clock offset and fixed propagation time cancel.
A single arrival observed only *by* a deadline gives no lower edge
of its bin. The comparison needs a prompt first visible response,
repeatable origins of both clocks and a reproducible route for the
difference. Cancellation of the earliest signal, varying detector
latency or different discharge times within a gate can break the
inference. A changed detector alone can move a return by a whole
write in a [separate Relay experiment](../radar/RETRACE.md).

## 2b · Three conditional gravity tests

Try assigning station 1 to an outer wall of areal radius $R$ and 11
to the centre. Assume both clocks are stationary, calibrated to
equal proper periods and unchanged by the gate apparatus. With lapse
$N$ and normalized areal radius $x=r/R$, this gives $Z=N(1)/N(0)$.
Use $c=1$ and $C=2Gm(R)/R$. The following are alternatives for the
**total** mass distribution. The six channels do not themselves
locate a physical sphere. Apply the bounds separately to each arm.

| Static interpretation | Necessary bound when $n=28$ and $\epsilon=0$ |
|---|---:|
| Nonnegative radial pressure and $m(xR)\ge x^3m(R)$ | $C<92625/707281\simeq0.13096$ |
| Uniform isotropic fluid with zero pressure at the wall | $C<120/961\simeq0.12487$ |
| Hollow thin shell at $bR$, $0<b<1$ | $C<57b/(841-784b)$ |

**Pressure and mass profile.** In the static spherical
[Einstein comparison](../OPTICAL.md), write
$M(x)=2Gm(r)/r$ and $P(x)=8\pi G r^2p_r(r)$. In these variables the
[lapse equation](https://arxiv.org/pdf/astro-ph/0012265#page=4)
is $2x(1-M)N'=N(M+P)$, with the derivative in $x$.
Assume $Cx^2\le M<1$, $P\ge0$ and positive continuous lapse.
The mass inequality holds, for instance, with nonnegative
outward nonincreasing density. Define $W=N^4(1-Cx^2)$. Then

$$
 x(1-M)W'=2N^4[M-Cx^2+P(1-Cx^2)]\ge0 .
$$

Hence $N(0)^4\le N(1)^4(1-C)$. Since $28Z<29$, this requires
$C<1-(28/29)^4$. The proof needs no isotropy.

**Uniform fluid.** On the regular
[Schwarzschild interior branch](https://arxiv.org/abs/gr-qc/0306038)
put $y=\sqrt{1-C}>1/3$. The standard lapse formula gives
$Z=2y/(3y-1)$. Its clock bound requires $y>29/31$.

**Thin shell.** A hollow shell violates the mass-profile assumption.
Try a separate static model with a flat interior and Schwarzschild
exterior, including whatever surface stresses support it. At radius
$bR$ match the interior clock to the exterior lapse. These
[interior and exterior metrics](https://arxiv.org/pdf/1605.06026#page=2)
give $Z^2=(1-C)/(1-C/b)$ with $C<b$. Combining with the same rate
ceiling gives the last row. At $b=1/2$ this requires $C<57/898$.
As $b$ approaches one, the bound approaches one. Equal lapse across
a hollow interior can hide a substantial source from this instrument.

The bounds provide comparisons for the proposed placements and
clock calibration only. A physical mass determination would also
need a ruler for $R$ and a relation of the measured cost to $m(R)$.
Testing that relation from another particle's motion would let an
observer compare the inferred compactness with an independent clock.

Run the finite proofs from the repository's Lean directory.

~~~sh
lake env lean -DautoImplicit=false ../model/candidate_laws/unison_relay/belt/Belt.lean
~~~
