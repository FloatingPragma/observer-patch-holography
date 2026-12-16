# Two charges crossing the same contact

**2a · The first crossing predicts the signed price of the second.** At
write three the two outer holders can flag the second crossing without
monitoring the motion. A fee on the intervening contacts can spoof a
single seat count. It leaves the flagged price unchanged.

[Calculation](third_crossing.py) · [Receipt](third_crossing.json) ·
[Independent two-position checks](test_third_crossing.py)

## Registration and questions

Use the two [electric paths](../rest_reference/electric_gap.md) in Level 202
r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0.
The receipt pins the manifest and the two input packets by SHA-256.
Seats 0 through 3 in path order are

* 1370751994, 1370751973, 1370751981, 1370751978
* 1370965879, 1370965878, 1370965884, 1370965887.

Start with two lowers then two vacancies, internal fields $(0,f,0)$
for $f=-3,-2,-1,0$, and a balanced fixed exterior for each preparation.
Both schedules give centre, both outer contacts, centre. Holders count
continuing local writes including waits from release. Each copy has just
one terminal appointment. All attempts count. The registration is archival,
the experiments simulated follow-ups. Assume access to the odd sign of
the *full* exchange, including its electric write.

Write $ij$ for the occupied seats. On write one, ask for transfer
$01\to02$ with probability $p$, and on separate copies ask for the
central odd sign with probability $o$. In either active two-position
block let $d$ be the diagonal price on the right minus the left, $-g$
the real exchange entry. Removing a common phase gives diagonal entries
$-d/2,d/2$. From a left input the amplitudes are proportional to
$(\cos u+i(d/2)\sin u/u,\ i g\sin u/u)$ with $u^2=g^2+d^2/4$.
Thus

$$
 p(d)=(g\sin u/u)^2,\qquad r_1(f)=(1/2-o)/p=d_1(f)/(2g).
$$

On write three ask whether seat 0 is empty and seat 3 occupied. Call
this probability $F$, and the probability of this flag **and** a central
odd sign $O$. The flag commutes with the sign. Ask separately for
placement 23 with probability $P$. Before that last write the central
cut has passed at most one lower. Both outer contacts preserve the count
on each side. Of the flagged placements 13 and 23 only 13 can enter
the final block. Therefore

$$
 F/2-O=P\,d_2(f)/(2g),\qquad r_2(f)=(F/2-O)/P.
$$

This needs $P>0$ and no choice of inverse trigonometric branch. An
arbitrary common phase or input weight in this block cancels. A price
change confined to 23 cannot affect any earlier terminal measurement.

## An offset-free test

Each rightward lower adds 3 to the central field. For price $\chi\sum E^2$
and a fixed extra cost $\lambda$ per crossing of this contact,

$$
 d_1(f)=(6f+9)\chi+\lambda,\qquad d_2(f)=(6f+27)\chi+\lambda.
$$

The same $g$ across the trials and the same charge and field scale give

$$
 S=r_1(0)-r_1(-3)=9\chi/g,\qquad Q(f)=(r_2(f)-r_1(f))/S=1.
$$

This removes a fixed site difference as well as a linear central field
term. Costs that distinguish 13 from 23 differently are measured as
part of the second price. The [screened control](../rest_reference/occupancy_gap.md)
adds $-f/18$ to 23 alone. For the native $\chi=1/108$ this gives
$Q=1-f/3$. The control preserves every first-contact forecast of the
[spatial gap](../rest_reference/electric_gap.md).

The [first-write counts](../rest_reference/electric_inputs.json) give
$\chi/g$ in $[.01178545,.01179264]$ and $[.01178594,.01179312]$
respectively. The simultaneous 99% allowance is below $7.664\cdot10^{-6}$
for the 16 simulated frequencies with $2^{36}$ copies each.
The **new** $F,O,P$ are forward probabilities from the registered
sector. Assume simultaneous absolute errors at most $10^{-6}$ on each,
including numerical error. With $F>.1247$ and $P>.0620$, interval
propagation including the first-write allowance puts every native $Q$
inside $[.9992,1.0008]$. Every screened case with $f<0$ gives $Q>1.33$.
The new resolution is a requirement on observations. No shots for
the three new probabilities are claimed.

## A separate check on existing seat counts

Reserve the [seat-2 frequencies](../rest_reference/occupancy_gap.json)
at write three. Use only the first signs and transfers at $f=-3,0$
on each path. For this check also assume zero offsets, no extra fees,
uniform quadratic pricing and the short branch $0<u<\pi/2$.
Infer $g_f=\arcsin\sqrt{p_f(1+r_1(f)^2)}/\sqrt{1+r_1(f)^2}$
and $d_f=2g_f r_1(f)$. Set $g=g_0$, $b=d_0$,
$\Delta=b-d_{-3}$ and $a=b+f\Delta/3$.
With $p=p(a)$, measured $p_0$, $t=1-p_0$, put

$$
 \theta(x,z)=\arcsin[(x/2g)\sqrt{z/(1-z)}],\qquad
 \Phi=a+2\theta(a,p)+2g+b-2\theta(b,p_0).
$$

At the last turn the two routes to 02 have relative magnitude $t$
and phase difference $\Phi$. Adding the probabilities on 12 and 23
predicts the seat count

$$
 p[(1-p)(1+t^2+2t\cos\Phi)+p_0t+p_0^2p(a+\Delta)].
$$

All eight native frequencies agree. All six changed cases at $f<0$
miss. At $f=-3$ on the first path the forecast $[.552379,.552676]$
contains .55252823 and excludes .55222737. Use the existing simultaneous
99% allowance below $5.478\cdot10^{-7}$ for $2^{44}$ copies per question.
The two count panels have joint coverage at least 98% by the union
bound, conditional on the stated instruments. This is a retrospective
comparison using separate counts, without the six-count price inversion.

A deliberately chosen extra fee per unlike outer contact on the middle
write shifts $\Phi$ by twice that fee. Less than .00062 radians per
such contact suffices on each setting to reproduce the screened seat
count with native central prices. The flagged comparison still gives
$Q=1$. The fee and the 23 shift are alternative generators for controls.

This measures discrete increments in exchange units during active turns.
A scan of a price-only pause or a spectral line of a repeated two-write
cycle with fields $(x,-x,x)$ asks a different question. No conversion
to voltage, absolute rest energy or a proper clock follows. A true
coupling comparison across momentum scales and its charged onset remain
open. Here the field and crossing count vary at one contact.

Replay from the repository root with
`.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.third_crossing`.
