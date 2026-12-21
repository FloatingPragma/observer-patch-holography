# What observer 17 learns about a closed route

**A listener two contacts away can distinguish opposite circuits with
the same bills.** The most sensitive of the two readings below is
whether 8 and 17 complete their first comparison. It also explains
the entire change in 17's next private tick. The order of two
opposite circuits matters even at zero net winding.

[Calculation](circuit_clock.py) · [Receipt](circuit_clock.json) ·
[Law](../SPEC.md) · [Memory across a face record](CIRCUIT_MEMORY.md).
Run `python -B -m model.candidate_laws.duet.openwave.circuit_clock`
from the repository root.

## 2a · What the listeners record

Use the twenty-home sphere. Prepare vacancies at 0 and 3, doubles at
1 and 10, singles elsewhere, edges blank. The reserve price is 3
except at 3 where it is 4. In the score basis use $e_0$ at 3, 8,
17 and 18, and $e_4$ elsewhere. These are supplied preparations.
Require the strict 0–1 repair at setting 0. It leaves prices 3.5
at 0 and 1, and a single written edge 01. Follow the vacancy at
3 around one or two circuits on face 0 as specified below.

After the closing face question, 3 transfers a half to 8 on their
next question. This is 8's first. Require ready answers through
this payment. Both prices are now 3.5. Match the next two settings
without selecting any of their answers.

1. On 8's second question, 3 and 8 receive a load question at
   setting 0. Both ready gives a hold. Otherwise the answer is waiting.
2. On 8's third question it meets 17 on a load question at setting 1.
   This is 17's first question. Record the shared outcome **quiet**
   if both are ready. Then read 17's private ready bit at its next
   question of any kind.

| Route | Ready at 3 on hold question | Ready at 8 on third question | Shared quiet at 17 | Ready at 17 on second question |
|---|---:|---:|---:|---:|
| $+$ | .8473137510 | .8057915320 | .6680246432 | .8313260514 |
| $-$ | .8515450077 | .8058028626 | .6680340366 | .8313260837 |
| $+-$ | .8385017232 | .8057679349 | .6680050806 | .8313259841 |
| $-+$ | .8361669991 | .8057616829 | .6679998975 | .8313259663 |

The entries are **conditional probabilities calculated from the
instrument**. The one-circuit shared difference is about $9.39\,10^{-6}$.
The private difference is $3.23\,10^{-8}$. A local explanation
survives even though no further work is paid.

## 1 · How to recognize a circuit

Use $p,a,b,q=(4,0,1,2)$ for $+$ and $(2,1,0,4)$ for $-$.
Each payment transfers a half. For a move use load setting 1 for
a vacancy going from the lower to the higher label and 0 otherwise.
All participants must be ready at these questions.

| Step | $+$ | $-$ |
|---|---|---|
| Pay | $a\to p$, $b\to a$ | $a\to p$, $b\to a$ |
| Move | 3→4→0→4 | 3→2→1→0 |
| Pay | 0→4, 4→0 | 1→0, 0→4 |
| Move | 4→0 | 0→4 |
| Face 0 pays a unit to 3 | sum $+3$ | sum $-3$ |
| Pay | 3→4, 3→2, 2→1, 4→0 | 3→4, 3→2, 2→1, 1→0 |
| Move | 0→1→2→3 | 4→0→4→3 |
| Pay | $q\to b$, $b\to a$ | $q\to b$, $b\to a$ |
| Face 0, setting 0 | stable | stable |

The vacancy's seven bills in order are $1,1,-1,1,1,-1,-1$.
The release restores the unit. At each closing face comparison
**all** loads, prices and signed edge labels match the first
post-repair ledger. The calculation checks the prices before and
after each event in the displayed order, listing the donor or
mover first. It also checks the full sequence of prices on the
traveller's own twelve ready ticks. Contact addresses and individual
home histories inside the ring can differ.

## 2b · The matched histories

Take each participant's consecutive questions from opening through
its last specified question. The face comparisons involve all five
members and mark the boundaries on their local lists. Disjoint
questions need no common timestamp. To count matches,
[sum the possible orders](ring_locality.py) by taking each next
setting allowed by all its participants, with lottery weight divided
by the chance of touching any home still waiting for a listed question.
Unlisted questions avoiding those homes cannot change a required
answer. Through each face marker all spare reserve and written
edges are on the ring. After the marker, the remaining questions
use just the specified local balances and hands.

The receipt selects work 3 and phase 4 on every newly received
single, including both outputs at 0–1. It sums the sixteen possible
ready or wait combinations at the two listener contacts. Each
`log10_joint` gives the base-ten log probability of the corresponding
match through those two settings, including the earlier selected
answers. For the first two rows these logs are $-49.823$ and
$-50.294$. They quantify how rare the chosen records are. The table
is a prediction for active histories, with no claim of direct
sampling or of delivery after an additional stopping procedure.

The same **conditional listener probabilities** hold when the
earlier work and phase tags are ignored. After strict 0–1 the
traveller stays separate from the measured singles. Each move
swaps local hands and applies local factors. The vacancy never
undergoes a second strict repair on these paths. Thus every tag
history compatible with the prescribed moves and ready ticks leaves
the same normalized traveller prediction. This argument sums the
tags. The program also checks a second choice of tags directly.

## How a private tick changes

Write $G=\operatorname{diag}(0,1,1,\gamma,\gamma)$ with
$\gamma=(3+\sqrt5)/2$. After dividing by the upper ready amplitude,
a ready tick applies $K=\exp[(1/2-i)(G-\gamma I)/16]$. On a move
apply the port turn $U_p(\pi/6)$ after $K$. The two chronological
port lists, with a dash for a tick with no turn, are

~~~text
+    1 5 5 – – 5 – – 1 0 5 –
−    5 0 1 – – 5 – – 5 5 1 –
~~~

For route $w$ let $A_w$ be this product, earliest factor at the
right. Each edge link is scalar within each block. Its phases drop
out of the readiness probabilities. Include the payment to 8 by
putting $v=K A_w e_0$. Then

$$
p_3=e^{(\gamma-3.5)/16}\frac{\|Kv\|^2}{\|v\|^2}.
$$

Put $a=e^{-3.5/16}$, $z=e^{-3/16}$ and
$d=(e^{1/16}-1)\,6(2-\sqrt3)/25$. Each admitted nonaxial contact
moves the fraction $6(2-\sqrt3)/25$ of a fresh ground ray into
score one. The first admission has probability $a p_3$. The
second admission is the shared quiet outcome $C$. Consequently

$$
p_8=a(1+d a p_3),\qquad P(C)=z p_8,\qquad
p_{17}=z[1+d P(C)].
$$

Given $C$, the next private ready probability is $z(1+d)$. Given
waiting it is $z$. Both statements hold separately for either
outcome at 3–8. The simulator verifies these conditional identities,
including the waits, to absolute tolerance $2\,10^{-13}$ plus
relative tolerance $10^{-13}$.

## Discriminating controls and limits

* Swap 17 for 18. The shared contrast stays. Port 1 preserves
  the ground ray at 18 so its private answer has probability $z$
  in both arms. Both listeners' first private ready probabilities
  are also $z$.
* Keep only admitted 3–8 contacts. The probability of $C$ is now
  $za(1+d)$ in either direction. A separate artificial reset of
  8 to $e_0$ just after 3–8 makes it $za$ in either direction.
* Change only the starting ray at 3. The specified $e_1$ reverses
  the private contrast. The upper ray $e_4$ removes it for all four
  routes.

[Observer 19](BRIDGE_FIELD.md) can instead read a shared edge.
[Two tags](RELEASE_LINK.md) can reveal a changed link within the
ring. [The exterior phase control](RING_LOCALITY.md) distinguishes
these from the effect here. The clock difference is explained by
port order and local admission. It supplies neither a rigid rest
frequency nor a stationary magnetic moment, a Larmor calibration,
transverse propagation or a physical distance between the listeners.
See the [separate field test](PLATEAU_WAVE.md).
