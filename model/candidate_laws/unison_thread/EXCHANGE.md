# Which current could a pair of hands report?

[Design](EXCHANGE_PLAN.md) · [Calculation](exchange.py) ·
[Results](exchange.json) · [Independent tensor checks](test_exchange.py)

**The two release detectors are sensitive to the direction of a
coherent exchange.** A single yes or no about symmetry cannot
recover the signed response. A sharp measurement of that response
also changes the transfer. These distinctions constrain a future
repair rule.

## 2a · Start with the signs

Use the [157 pairs](COLLISION.md) on Thread L3-1503001 as
delivered to homes 0 and 1279. Retain all the original settings,
pulses, contacts and subsequent transports through the actual
detectors. The clock is the reference clock at the origin,
$\pi/(6\log 3)$ per active write, through label 22.

Let $u$ be the direct pair of rays at the two final detectors.
Let $w$ be the pair obtained by exchanging the hands across the
link at their meeting before the remaining operations. For each
of four joint sign effects $E$, calculate

$$
p_\pm(E)=\tfrac12(\langle u|E|u\rangle+\langle w|E|w\rangle)
 \ \pm\ \operatorname{Im}\langle u|E|w\rangle .
$$

These are predictions for $(u\mp i w)/\sqrt2$. The two
directions average to the [unread symmetry test](COLLISION.md).
They differ in total variation by more than $10^{-7}$ at all
157 settings, mean 0.1082 and maximum 0.3678. The probabilities
can differ even though a single observed sign pair cannot
identify which instrument operated.

| Alternative | Log likelihood ratio favouring direct transport | Lower bound with padding |
|---|---:|---:|
| Positive quarter turn | 7.5870 | 7.5869 |
| Negative quarter turn | 17.5909 | 17.5907 |

Both deliveries agree in the comparison to within
$3.5\times10^{-14}$. Padding allows $10^{-7}$ per joint
probability in the adverse direction. These are retrospective
scores for the original Thread law, subject to its [calibration
warning](RESULTS.md). No turn was executed on this history.
The formulas would cease to describe the same records if an
outcome changed the later field or appointments.

## 1 · One comparison gives a continuity equation

Express both incoming hands in the sender frame after the local
pulses, $x$ and $v=U^\dagger y$. Use the sender's actual
[port](../chime/ports.py) $H=P-Q$. Let $W$ exchange the hands,
$A=H\otimes I$, $B=I\otimes H$ and $\Delta=A-B$. The derivative
of the expectation of $W$ when the sender is turned by
$\exp(itH)$ is the expectation of

$$
 D=i[W,A]=iW\Delta .
$$

Reversing the endpoints with the same transported port sends
$D$ to $-D$. Interchanging the input rays preserves the
symmetry probabilities and flips the derivative. For example
use $x=(p+q)/\sqrt2$ and $v=(p+iq)/\sqrt2$ for unit rays in
$P$ and $Q$. The overlap squared is $1/2$ in both orders and
the slopes have opposite unit magnitude.

Under exchange $V_t=\exp(-itW)$ the sum $A+B$ is conserved
and the finite change is

$$
 V_t^\dagger A V_t-A=-\sin^2(t)\Delta+\tfrac12\sin(2t)D.
$$

This follows by expanding $V_t=\cos(t)I-i\sin(t)W$.
Thus the same operator gives the instantaneous port current.
At $t=\pi/4$, $V_t^\dagger\Delta V_t=D$. Here $t$ is an
interaction angle. It does not specify an elapsed observer time
or a coupling strength. The full swap at $t=\pi/2$ loses the
slope term.

## How small can a sharp current meter be?

On a pair of port eigenvectors $D|a,b\rangle=i(h_a-h_b)|b,a\rangle$.
The eigenvalues of $H$ are $1,0,0,0,-1$. This gives five
distinct readings $-2,-1,0,1,2$ with multiplicities $1,6,11,6,1$.
One realization applies $V_{\pi/4}$, measures only the difference
$\Delta$ and undoes the turn. Separately reading both port
eigenvalues could distinguish inputs inside one eigenspace
and would change the disturbance.

**Scope of the minimum.** Require an unbiased estimate of this
slope on every independent pair of balanced input rays. A
balanced ray has half its weight in each block, as in Thread.
Minimize average variance over independent balanced rays with
uniform directions and phases in the two blocks. This is a
calibration requirement. The 157 settings do not demonstrate
access to every such input. No assumption about maximum entropy
of the repair follows.

1. Let $Z=I_3\oplus(-I_2)$. Balanced pure projectors span the
   real Hermitian space perpendicular to $Z$ in the trace inner
   product. Indeed, an operator with zero expectation on every
   such ray has zero cross block by varying the relative phase.
   Vary each direction independently. Both diagonal blocks
   must be scalar with opposite values. Thus an unbiased first
   moment $O$ differs from $D$ by $K=Z\otimes M+N\otimes Z$.
   Unbiasedness alone leaves this ambiguity.
2. Write $\sigma=I_3/6\oplus I_2/4$ and $L=\sigma\otimes\sigma$.
   In a common eigenbasis of $H,Z,\sigma$, every term of $LD$
   exchanges two different indices. Its trace against $K$
   vanishes. Since $L$ commutes with $D$ this gives
   $\mathrm{Tr}(LO^2)=59/72+\mathrm{Tr}(LK^2)$. The constant is
   $2(\mathrm{Tr}(\sigma H^2)-\mathrm{Tr}(\sigma H)^2)$ because
   $D^2=\Delta^2$. Full rank of $L$ forces $K=0$ at equality.
3. For effects $E_r$ reporting real estimates $r$,
   $\sum r^2E_r-O^2=\sum(rI-O)E_r(rI-O)\succeq0$.
   The squared mean for each preparation is fixed. The minimum
   average variance therefore requires each effect to lie on
   the corresponding eigenspace of $D$. Grouping equal estimates
   gives exactly the five spectral projections. With greater
   noise a binary meter reporting $\pm2$ with effects
   $(I\pm D/2)/2$ is possible.

This fixes the most precise effects in the stated class.
It leaves the post-measurement operation open. Also
$[D_H,D_K]=[H,K]\otimes I+I\otimes[H,K]$.
Different ports generally require different settings.

## 2b · The reported slope cannot be booked as the transfer

Every spectral projector $\Pi_d$ satisfies
$\Pi_d\Delta\Pi_d=0$. For nonzero $d$ this follows from
anticommutation. For zero it follows from $D^2=\Delta^2$.
Since $A+B$ commutes with the projectors, the unread Lüders
measurement changes the sender mean by $-\langle\Delta\rangle/2$.
The positive quarter turn changes it by
$(\langle D\rangle-\langle\Delta\rangle)/2$. The two are
different even for an ideal meter. On these calibrated inputs
the predicted absolute difference averages **0.0674** in port
units. The identity holds numerically to $7\times10^{-16}$.

A law using the reported slope as a second independent shipment
would need to account for that discrepancy. A test must settle
the sphere with the actual joint operation, account for the
work at both ends and forecast a later independent meter. These
calculations establish neither such a law nor a source of
gravity.

[A lower bound on the error](TRANSFER.md) applies even if the
sharp measurement uses a different update and the reader
keeps every output.
