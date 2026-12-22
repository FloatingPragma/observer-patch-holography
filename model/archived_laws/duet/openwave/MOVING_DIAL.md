# Which ticks can a later receiver hear?

**Observer 2 reads a phase advance of −0.0625 radians for each
extra ready answer at 1 while the sign is there.** Move those
same questions to just before arrival. The advance vanishes.
Home 1 has the same price during the questions and counts the same
total ticks. The two transfers and all payments agree.

This is a prediction of [Duet](../SPEC.md) on the 20-home sphere.
The final repair law remains open. These are calculated probabilities
of rare histories. [Calculation](moving_dial.py) ·
[Receipt](moving_dial.json). From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.moving_dial
~~~

## 2a · Start from a sharp input

Place a double or vacancy at 0 with sign $s=+1$ or $-1$. All other
loads are single and all edges blank. Set reserve 19 everywhere
except at 1, which has 18.5. Start 0 in the ground ray $e_0$ of the
triplet T and the others in the upper doublet D at $e_4$. Match
these load questions of the ordinary lottery.

1. Both ready on 0–6. Take the setting that holds the sign at 0.
   This [starts the beat](SELF_START.md) from a single score.
2. Transfer the sign 0→1. Keep work 3 and phase 4 on the new single
   at 0. Those answers measure the other hand.
3. Take $n$ questions on 1–5 with setting 0. Home 1 answers ready
   and 5 waits. This gives 1 a tick each time without a turn.
4. Use the same setting as step 2 twice on 0–1. Home 1 is ready
   both times. Home 0 answers ready on the first $k$ and waits
   on the rest. This gives $k$ turns while the sign stays at 1.
5. Transfer the sign 1→2. Sum all work and phase answers at 1.
   Score readiness on 2's **next** question of any kind.

In the shifted comparison place step 3 before step 2. In a separate
control 6 waits in step 1, so the sign starts travelling without the
first turn. The table gives conditional probabilities of a tick at 2
for the double. The vacancy exchanges the outer columns.

| Questions at 1 with 5 waiting | $k=0$ | $k=1$ | $k=2$ |
|---|---:|---:|---:|
| Before arrival, any tested count | .32538519 | .32476158 | .32477977 |
| One after arrival | .32553679 | .32482706 | .32476462 |
| Two after arrival | .32570661 | .32490974 | .32476270 |
| Three after arrival | .32589514 | .32501052 | .32477520 |
| Without the starting turn | .32599896 | .32599896 | .32599896 |

## 2b · Matching and yield

Each home matches its own initial questions through its last required
event. The two moves leave signed edges $-s$ at 0–1 and 1–2. Each
costs one unit. The final prices of 0, 1 and 2 are 18, 18.5 and 18.
Through the last required contact at each, their ready counts are
$2+k,n+4,1$ before scoring 2. In the main comparison the hand
travelling through 1 has $n+3$ ticks there. In the shifted comparison
it has three. The arrival tick of 1 still measures the old single.
This matching uses no common elapsed time.

The settings probability $A_{nk}$ includes every listed question.
Divide the weight $.65/60$ of each setting by the chance of touching
any home with a required question left. Misses cannot affect the
pending participants. In the shifted comparison sum the $n+1$
possible placements of the 0–6 question among the disjoint 1–5
questions. The other contacts have a shared order. Off this match
the score per opening is zero.

For the nine main settings $0\le n,k\le2$, the unconditional
probability of matching ranges from $3.47\times10^{-17}$ to
$3.46\times10^{-12}$ per opening. Including readiness at 2 gives
$1.13\times10^{-17}$ to $1.13\times10^{-12}$. With $n=3$ the
matching probability is only $2.18$ to $5.68$ times $10^{-19}$.
The receipt gives every yield, including the controls. No sampled
release is claimed to resolve these differences.

## 1 · Recover the advance without knowing the incoming hand

Use separate single-load preparations for the sharp readiness rates.
At price 18.5 the ground and excited triplet probabilities are
$p=.31466396$ and $p'=.33495804$. Set $r=p'/p$. Let $d_i$ be upper
readiness at the relevant price of home $i$. The tagged single at
0 stays upper through all the holds. With $J_{nk}$ the probability
of a match **and** a tick at 2, form

$$
F_{nk}=\frac{J_{nk}}{C A_{nk} [p(1-d_5)]^n d_0^k(1-d_0)^{2-k}} .
$$

Choose the common normalization $C$ to make $F_{00}$ the conditional
tick probability. For the shifted comparison replace $p$ with $d_1$
because those extra ticks apply to an upper single. Dividing each
entry by its own match probability would also divide out a response
of the traveller needed below.

On T let $g$ project onto the score-one plane. The ready amplitude,
up to the ground scalar, has form $I-g+\sqrt r\,e^{i\phi}g$.
The phase $\phi$ is unknown in the reconstruction. The holding turn
on 0–1 fixes the ground ray and one excited direction, multiplying
the other by $\zeta=e^{i\alpha}$ with $\alpha=s\pi/6$. The checker
verifies this rank-one action. Thus readiness commutes with these
turns. The [carried-hand argument](CARRIED_CURRENT.md) leaves D
sensitive only to its total weight.

For any fixed incoming mixture take $\Delta_{nk}=F_{n,k+1}-F_{nk}$.
This removes the ground population, D and everything else independent
of $k$. Interference within the excited plane scales as $r^n$.
Interference of the turned direction with ground scales as
$(\sqrt r\,e^{i\phi})^n$. The final turn and readout are fixed.
Hence for constants $B_k$ and $c$ independent of $n$,

$$
\Delta_{nk}=r^n B_k+2r^{n/2}\Re(c\zeta^k e^{in\phi}).
$$

Use $Y_{nk}=(\Delta_{n+1,k}-r\Delta_{nk})/r^{n/2}$ and combine
the two real projections as

$$
Z_n=Y_{n0}+i\,\frac{\cos\alpha\,Y_{n0}-Y_{n1}}{\sin\alpha}.
$$

Then $Z_n=2c(\sqrt r\,e^{i\phi}-r)e^{in\phi}$.
If $Z_0\ne0$, the ratio $Z_1/Z_0$ gives the signed step. Both signs
give $|Z_0|=.00009275$ and angle $-.0625$, agreeing with $-\log r$.
The three settings at $n=3$ are withheld. Their contrast $Z_2$
agrees with $Z_1^2/Z_0$ within $10^{-12}$. Deleting or reversing
the phase only at 1 in a separate transfer calculation gives zero
or $+.0625$. Another input with a supplied step of $-.21$ returns
that value.

The shifted table is constant along $n$. The same calculation gives
a real ratio $1/\sqrt r$ and no angular change. Without the starting
turn the contrast vanishes and the phase is undetermined. Other
inputs with no visible ground coherence can also fail.

For fixed calibration, absolute error $\epsilon$ in every scaled
entry changes each $Z_n$ by at most
$2(1+r)\sqrt{1+[(1+|\cos\alpha|)/\sin\alpha]^2}\,\epsilon/r^{n/2}$.
With $\epsilon=10^{-8}$ the two arcsine angle errors sum to less
than .0034 radians in the main comparison. This assumes exact
peer rates and port settings. It gives no sampling precision.

## What the phase identifies

The sign of the angle uses the supplied orientation of the turn.
Reversing this convention conjugates the reconstruction. The angle
is defined modulo $2\pi$. A time-dependent change of phase reference
could move the advance into the turns unless the receiver axes are
held fixed. The data test the declared correspondence of the two
score directions across transfers and the single-step form above.

**OW-03 and OW-30.** Final prices and total home ticks alone cannot
explain the shifted comparison. A portable local hand with the same
transition as a [stationary clock](CYCLE.md) can. These selected
records leave the [unrestricted return beat](FIRST_RETURN.md),
independent rest energy and a spatial wavelength on the same mode
distinct questions. The [rest-frequency implication](../../../../Lean/Geometry/InternalClockRestFrequency.lean)
assumes the mass and frame. [P4](../../../candidate_laws/REQUIREMENTS.md) still needs
a calibrated momentum and a held dispersion test.

On separate preparations [two frequencies](DUAL_CLOCK.md)
resolve whole periods of the slow beat, and [three ready
moments](FACE_MOMENTS.md) predict filtering on the way to a refund.
At one score [repeated turns](TURN_MEMORY.md) alone give a period
of twelve, even when the vacancy stays home. A periodic tag by
itself cannot select the clock that belongs in a dispersion law.
