# When the same hand signs can hide extra turns

**2a · 2b.** A flat expanding ball can accommodate the order of every
active appointment on ordinary L3-1643001 and come within
$1.30\times 10^{-14}$ in total variation of the ideal joint hand
predictions. A second timing assignment gives exactly the unit free
turn. Both use a supplied way to transfer the hand without accumulating
extra phase in transit. **They add causal relations absent from the
record order.** Neither reconstructs that order in both directions.

[Calculation](alias.py) · [Numbers](alias.json) · [Checks](test_alias.py)
· [Active records](history.json) · [Timing of the three contacts](../contact_altitude/README.md)

## Which readings must be accounted for?

The [full audit](history.py) matches receivers 397 and 440 at seals
894 and 892. The 850 active writes contain 1,632,000 joint contacts
and 18,042 sign answers. Each origin counts $\pi/(6\log 3)$ per
active write on the reference clock. The physical times below are
assigned to those events. Neither the time of a slot nor a shared
clock across homes has been read. The later delivery and sealing
procedure is outside this comparison.

In [Thread](../law.py) the [free turn](../../unison_spindle/law.py)
precedes the [pulses and exchanges](../../unison_loom/law.py) of a
write. The ideal generator has frequencies $0,1,r$, with
$r=\varphi^2$ and $\varphi=(1+\sqrt5)/2$. A unit of free duration
gives the phases of $\exp(-i\pi G/6)$. The comparison keeps the
same measured settings, conditional contact maps, sign instruments
and resets. A change in the free duration can alter a sign. Signs
do not enter the subsequent appointment or field update.

## Place the active appointments

Use the [two candidate metrics](../ring_scale/GRAVITY.md#two-interiors-with-the-same-normalized-delays)
conformal to
$-d\eta^2+d\chi^2+\sinh^2\chi\,d\Omega^2$.
The flat metric multiplies this form by $s^2$, where
$s=s_0 e^\eta$ is Milne time. The static one uses
$D^2\operatorname{sech}^2\chi$. Hold the shell at
$\sinh\chi_0=u$. Thus along fixed angular stations
$d\tau/R=d\eta/u$ in both, with $R$ the areal radius.
Use the nominal step $q=\sqrt{8\pi\sqrt3/1280}/3$ throughout.
This extrapolates the two calibrated steps to the entire study.
The action reading allows $m/R=\sqrt{8\pi/(1280\sqrt3)}$.
In the expanding ball that choice requires an enormous varying
weight. Neither the proper scale nor this weight was measured.

Set $h=48$, $z=\varphi^{24h}$, $L=\log z$ and $u=L/q$.
Here $L=554.35602\ldots$ and $u=9018.09417\ldots$. For write
$j+1$ with $0\le j<850$ use the following construction.

1. Put the preceding and following commits at $jL$ and $(j+1)L$
   at each triangle's fixed central direction. Use one joint event
   at the radial midpoint direction of each shared edge.
2. Merge both records of each encounter, removing all contacts ready
   in both endpoint lists together. Consecutive layers respect every
   home order. For $H$ layers, place layer $k=1,\ldots,H$ at
   $jL+0.1L+0.9Lk/(H+1)$. The [checked heights](history.json)
   reach 17 on writes 31 and 654.
3. A hand waits at its station for its free turn, departing by
   $jL+0.1L$. Send it to its first appointment, between successive
   appointments and back to the final station. On a hand swap,
   follow the other home from that contact. Pulses and exchanges
   are instantaneous at the joint event. Apply the recorded
   instrument at the close when called for, then prepare the next
   hand according to the same rule.
4. Any two shell points can exchange a null signal via the centre
   in $2\operatorname{asinh}u=19.60027\ldots$ units of $\eta$.
   Every available gap is at least $27.71780$. Fill excess time
   by additional radial round trips from the centre, each of
   length at most $2\chi_0$, with a final trip of the remaining
   length. This gives piecewise null paths of exactly the required
   durations. The same time allowance permits the preceding
   neighbour commitments to reach the next commit.

This supplies routing, turns without delay and phase-preserving
transmission. A null leg carries the hand information and accumulates
zero proper duration. A massive clock following a timelike path,
a free oscillator turning continuously at the station, a detector
with finite service time or a requirement of direct rays would
need separate checks. The construction assigns no physical apparatus
to the field updates, closing meters or the stop test. It takes
their delivered inputs and operations as given. It does not generate
fresh simulation outcomes.

## Fixed dispatch fraction

First dispatch every hand at $jL+0.1L$. Choose
$D=\sqrt{1+u^2}/(0.1L)$, so each static wait is exactly one proper
unit. In the coasting model put

$$
 n_j=(1+24j)h,\qquad
 D_j=\frac{\varphi^{n_j}}{\sqrt5 F_h},\qquad
 s_0=\frac{D_0}{e^{0.1L}-1}.
$$

Here $F_k$ are Fibonacci numbers with $F_0=0,F_1=1$. The wait is
$s_0z^j(e^{0.1L}-1)=D_j$. These waits and the total proper time
between commits grow by $z$ per write. The frequencies are fixed
in the same proper units in both examples.

To check both phases, let $P$ be the Fibonacci matrix with rows
$(1,1)$ and $(1,0)$. We have $P^h=F_hP+F_{h-1}I$.
Cassini's identity for even $h$ gives $P^{2h}=I\pmod{F_h}$.
Since $12$ divides $F_h=4807526976$, expanding
$(I+F_h A)^{12}$ gives $P^{24h}=I\pmod{12F_h}$.
Consequently $F_{n_j}$ and $F_{n_j+2}$ reduce to $F_h$ and
$F_{h+2}$ respectively modulo $12F_h$. For these even indices
Binet's formula gives the exact remainders, modulo twelve units,

$$
 D_j-1 \equiv \frac{\varphi^{-n_j}}{\sqrt5 F_h},\qquad
 rD_j-r \equiv \frac{\varphi^{-h}}{F_h}
              +\frac{\varphi^{-n_j-2}}{\sqrt5 F_h}.
$$

The larger remainder is bounded by
$r\varphi^{-h}/(\sqrt5 F_h)<2.266\times10^{-20}$.
The reader verifies the congruences for all 850 writes with integer
arithmetic. It never exponentiates an enormous floating-point phase.

### Joint error on the signs

The ideal free operators differ in norm by at most
$\epsilon=(\pi/6)r\varphi^{-h}/(\sqrt5 F_h)$ because
$|e^{ix}-1|\le|x|$. The intervening operations are the same
unitaries and permutations. On a hand's path from initialization
or reset to an actual sign, a telescoping product bounds the
state-vector error by the number of free turns times $\epsilon$.
The binary measurement's total variation is at most the pure-state
trace distance and hence at most that vector error.

Exchanges permute hands and a read prepares a fresh hand. Thus one
free turn occurs on at most one such segment. Coupling the binary
answers sequentially conditional on the same settings bounds the
chance of any different answer, and hence joint total variation,
by $1280\cdot850\cdot\epsilon<1.30\times10^{-14}$. This bound
compares ideal forecasts. It does not certify byte-identical records,
estimate new probabilities from the archived signs, or control the
effect of a frequency error multiplied by $D_j$. An exactly irrational
frequency ratio is essential to this particular calculation. The
phase mismatch is below ordinary numerical accuracy.

## Exact control with adjustable dispatch times

Keep both metrics, every appointment and all commit times. Change
only the flat model's departure offset to

$$
 w_j=\log(1+1/(s_0 z^j)).
$$

Then $s_0z^j(e^{w_j}-1)=1$. Since $D_j\ge1$, the offset is positive
and at most $0.1L$. The extra time to the first appointment is filled
by the same null detours. All free turns now agree exactly, without
using a hidden winding. This requires progressively finer control of
the unobserved departure time. At write 850 the last offset is below
$10^{-204375}$ in $\eta$. The reader uses $x/(1+x)\le\log(1+x)\le x$
for $x=1/(s_0z^{849})$ and stores the bounds in log units. This
control would fail a requirement that the free wait occupy a fixed
fraction of each conformal interval.

## Which causal order does this preserve?

Each recorded dependency through the ordered contacts and prior
commits has a causal path. The converse fails. In the
[order witness](history.json), close 28 at 397 and close 32 at 1206
are incomparable under prior versions, ordered contacts and even
the earlier-import variant. Their graph separation is 39 links.
For the latter two rules the latest 397 ancestors of the 1206 event
are 16 and 23, and the earliest 397 descendants are 49 and 43.
Yet the assigned interval $4L$ easily allows a signal. No such
unrecorded message is used to predict an answer. This is a
one-way placement of the observed dependencies, insufficient if
the metric must reflect the measured order exactly.

## Replay from the repository root

The first command uses the checked history summary. Supply the
full archive as in the last command to repeat the delivery audit
and the two appointment traversals.

```sh
p=model.candidate_laws.unison_thread.clock_past
d=model/candidate_laws/unison_thread/clock_past
python -m "$p.alias"
python -m pytest -q "$d/test_alias.py"
python -m "$p.alias" ../runs/thread-one-write-162-large
```

The ordinary manifest SHA-256 is
`aa8f9979bf4f6ffe0d1681dcc750680eea4a592479365d370885afade75ab60c`.
[Compact output](alias.json) includes the history hash and the smallest
time margin. The tests also check a smaller $h=24$, for which the
sufficient via-centre schedule fails. That failure leaves other routes
open.
