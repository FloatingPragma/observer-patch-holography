# Can two end counters see a change after removing single-tag motion?

**2a · Yes.** Two observers use only sharp launches and end labels.
The extra term in their inverse return response changes from **+.007319**
to **−.307410** between two stopping rules. The comparison subtracts
separately measured single-tag motion and checks the effect of exchanging
different labels. Four early readings predict both late responses without
an applied phase reference. One constant electric coefficient works.

[Replay](paired_kernel.py) · [Probabilities](paired_kernel.json) ·
[Generator and precision checks](test_paired_kernel.py) ·
[Earlier comparison with a phase standard](feedback.md)

## One inventory and two clocks

**2b · Scope.** Use the [registered World panel](../world/STRESS.md),
Level 202 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Add 1597150000 to A,B,C,D = 790,1113,1118,1119. C is observer 0.
Contact ranks 7,6,19 on the line place BC first, followed by AB and
CD together. Each end counts its own contacts after release. Match
the two ends in that order. Isolation, stock placement, holding the
exterior, work, detector access and repetition are supplied follow-ups.

Label 1 is the background. Code $xy$ means launch $x11y$.
Label 5 changes charge by −4 thirds and 2 has the same charge as 1.
All primary reports are pairs of singles. Use a fresh copy per stop,
reading only whether each end holds a label other than 1. If $H_{xy}$
is the mean number of marked ends, write $J_{xy}=H_{xy}-1$ for two
tags. Keep every trial. No intervening question or coherence between
different initial placements is required.

All eight settings permute the **same fifteen labels**. The receipt
lists held branches with labels in child order and active fields in
BC, AB, CD order. Set each held outward field to minus the charge
beyond that edge, unused links to zero. With $k$ active labels 5,
the parked charges at A through D are $(1,2k-3,2k-3,1)$. On active
links in spatial order the field is the cumulative charge including
these supplies. Thus the possible fields, with $i$ a cut and $x,y$
now the lower positions, obey
$$
 E^0=(2,0,-2),\quad E^1_i(x)=2-4[x\le i],\quad
 E^2(x,y)=E^1(x)+E^1(y)-E^0.
$$
The zero- and one-lower total squares are constant, 8 and 12.
With two lowers the square is 8 when split and 24 together on one
side of BC. After scalar removal, **only** the two hidden orders with
both on one side carry the extra diagonal $d=16\chi$ per layer in
the [release action](README.md#action-fixed-by-the-registered-contacts).
This uses additivity of the prepared fields. The parked stocks do
change between trials.

## Why the subtraction works at every visit

In both mixed trials 52 and 25 the field price is a scalar.
Split each sharp preparation equally into components symmetric and
antisymmetric under interchanging the two tag identities. Every
end-count effect preserves this split. The symmetric component
propagates exactly as two identical tags 22. The antisymmetric
component propagates by the exterior square of the one-tag unitary.
Indeed on adjacent occupied sites exchange acts there with sign −1,
so $g(I-S)$ gives $2g$, the sum of the two single-site diagonals.
On a tag beside background the hop cannot cross the other tag, hence
the ordered basis introduces no extra sign. These identities hold
separately on both layers.

For a normalized antisymmetric product of the two orthogonal end
launches the mean number of marked ends is the sum for the two
single tags. The measured trials 51 and 15 give this sum. Their full
motion also matches 21 and 12 respectively up to a scalar phase.
It follows at every stop that
$$
 R=H_{52}+H_{25}-H_{51}-H_{15}-1=J_{22}.
$$
Use the left side for prediction and reserve 22 as a control.
Ignoring the difference between two identical and two distinguishable
tags would give a false interaction even at zero electric price.
For example, at stop four $H_{22}=1.25$ and $H_{52}=H_{25}=1.375$.

## Two scales from the same terminal questions

For either $J=J_{55}$ or $J=R$ let $F(z)=\sum_{n\ge0}z^n J_n$.
Here $J_0=1,J_1=0$. Write $W$ for one list acting on densities,
$\rho$ for the launch and $o$ for the linear reading (end count minus
the trace). The algebraic projection $P X=\rho\,o(X)$ has $P^2=P$.
Inserting $P+(1-P)$ after each list and grouping by the first $P$
gives the formal return equation
$$
 F=1-z^2\Gamma F,\qquad
 -\Gamma=\sum_{l\ge2} z^{l-2}\,o\!\left(W[(1-P)W]^{l-1}\rho\right).
$$
These coefficients can be signed. No intermediate measurement is
made. At the tested scales evaluate $\Gamma$ by inverting the
convergent $F$, whose nonzero denominator is checked below.
Compare the additive correction
$\Delta\Gamma=\Gamma_{55}-\Gamma_R$ to the inverse response.

Choose continuation probability $z$ independently of the launch.
Read at visits 2, 3, 4 and on separate late copies at $5+N$, where
$\Pr(N\ge k)=z^k$ up to cap 50. If $L$ is the late mean, set
$$
 Q=(1-z)(J_2+zJ_3+z^2J_4)+z^3L,\qquad
 \Gamma=-Q/(1-z+z^2 Q).
$$
Without the cap this follows by summing $F$.
Capping changes $L$ by at most $2z^{50}$, also for $R$ by its exact
identity. These scales are temporal windows of the end clocks.

| $z$ | $\Gamma_R$ | $\Gamma_{55}$ | Late $J_{55}$ | Early forecast | Skip idle price |
|---|---:|---:|---:|---:|---:|
| .20 | .400576 | .407895 | −.105127 | −.105127 | −.263482 |
| .75 | .377225 | .069815 | −.072167 | −.072167 | −.152480 |

## Predicting the late comparison without a phase standard

For 55 let $S,D_-$ be the normalized sum and difference of the two
placements at both ends or both inner sites. The outer exchanges
multiply $D_-$ by $-i$ and interchange $S$ with the normalized sum
of placements AC and BD. The central exchange connects that sum to
the sum of placements AB and CD. The difference $D_-$ is untouched
by the centre. This uses the calibrated outer turn $g=\pi/4$.
Write the symmetric central block as
$\left(\begin{smallmatrix}a&b\\ b&c\end{smallmatrix}\right)$.
The hidden orders wait with phase $e^{-i\delta}$.
Put $M=e^{-i\delta}b^2$, $C=e^{-i\delta}c$.
Eliminating their amplitude gives the $S$ return
$$
 s_0=1,\ s_1=h_0=0,\qquad
 s_{n+2}=a s_n+h_n,\quad h_{n+1}=M s_n+C h_n,\quad
 J_n=\Re(i^n s_n).
$$
The last equality is the difference of the two end coincidences.
A sum over delays gives
$F(z)=\Re\big(1/[1+z^2 K(iz)]\big)$ with $K(t)=a+tM/(1-tC)$.

Measure $p=2\Pr(\text{exactly one marked end at visit 2})=|b|^2$.
Unitarity gives $|M|=p$ and $C=-\bar a M/p$. Put
$u=-J_2$, $v=-\sqrt{1-p-u^2}$, $m=J_3$. Since
$J_4=\Re(a^2+MC)$, the four early numbers determine
$$
 a=u+iv,\qquad
 M=\frac{p(u^2-v^2-J_4)-u(p^2-2m^2)}{2vm}+im .
$$
This requires $pvm\ne0$. The other sign of $v$ sends
$(a,M,C)$ to $(\bar a,-\bar M,\bar C)$, leaving all $J_n$ unchanged.
The recovered values are $a=.510483-.490266i$ and
$M=.145711+.477300i$ to six decimals. The replay advances this
recurrence to visit five before summing the remaining tail.

As an independent check, the [sharp and strict rates](strict_price.json)
on a different line give $g,\chi$ on the positive short branch.
Exponentiating the central generator
$\left(\begin{smallmatrix}g&-g\\-g&g+d\end{smallmatrix}\right)$
with $d=\delta=16\chi$ predicts both late means within $10^{-7}$.
Setting only $\delta=0$ preserves every one-tag trajectory and the
first two sharp 55 placement laws, but misses both late readings.

**Precision and interpretation.** At absolute error .0002 per
reported mean, including the visit-two single-end event, the
[interval check](test_paired_kernel.py) includes cutoff error and
four such errors for $R$. It gives $\Delta\Gamma>.006$ and
$\Delta\Gamma<-.30$ respectively. The early forecast differs from
the late mean by less than .016 including these errors. At $2^{30}$
independent trials per setting, Hoeffding gives simultaneous sampling
failure below $10^{-6}$ for the 41 means. The receipt gives computed
probabilities, not sampled counts. Detector and preparation systematics
require separate bounds.

This excludes a constant additive correction to this scalar inverse
response. The charge-dependent memory survives one-body subtraction,
yet $(K-a)(1-tC)/t=M$ is constant. A different source of the hidden
phase, including a holding price correlated with the parked charges,
can imitate the signal. No intrinsic running coupling, physical
momentum conversion or onset at the lightest charged excitation follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
.venv/bin/python -B -Werror -m "$p.paired_kernel"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_paired_kernel"
~~~
