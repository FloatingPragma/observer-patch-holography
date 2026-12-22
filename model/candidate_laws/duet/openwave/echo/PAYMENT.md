# Does moving a reserve change the electric reading?

**The five participants see no change in 15,833 intervals with a
net payment around their pentagon.** In a separate experiment the
same instrument resolves opposite unit changes on two load repairs.
These readings constrain which currents could source Duet's signed
links in the paper's Maxwell equation.

[512 releases](README.md) · [Face reader](boundary.py) ·
[Counts and examples](boundary.json) · [Reversal](reversal.py)
· [Direct receipts](reversal.json) · [Proofs](Payment.lean)
· [Controls](test_boundary.py)

## 2a · The comparison

Use all successive pairs of questions of each face in the free part
of the upper echo preparation. Include waits. Record the signed sum of
the five incoming link values at each question. Between them count
payments of a half along those five links with signs from the oriented
face. The two participants in a payment also see both face questions,
so their lists determine the interval without a distant clock.

In release $(1,1,0)$ observer 19 sees face 1 at ready ticks 23 and
34 after release. It receives one half from 5 at its own question 24.
No other payment traverses that face in the interval. Both sums are
zero. On face 8, observer 19 sees zero at ticks 17 and 29 with one
payment 19→14 of the other orientation at question 26. The question
and ready counts are different clocks. The [archive](archive.py)
checks the SHA-256 of every recovered original record. Its compressed
representation restores the stable links from the opening and checks
the separate load readings. The face snapshots are not independent
measurements of a second field.

| Interval selection | Count |
|---|---:|
| All successive face pairs | 181,610 |
| At least one payment on the five links | 17,284 |
| Nonzero signed net | 15,833 |
| Of these, positive / negative | 8,005 / 7,828 |
| Of these, nonzero initial face sum | 5,279 |
| Of these, both meetings unanimously ready | 8,618 |

All changes are zero. These are overlapping intervals on 512 releases,
with exact integer readings. The result also follows by induction.
All loads remain single, the initial one-link writing makes each
face stable and payments leave the writing intact.

## 1 · A local signed response

Write $D$ for the 20 by 30 incidence, positive at the lower numbered
home, $M=3I-DD^T$ for adjacency and $C$ for the 30 by 12 pentagon
matrix. Orient each column $c$ by its least edge index positive.
Thus $Dc=0$. Let $n$ be the counts of spare halves. Let $J$ count
actual signed half transfers so that $\Delta n=DJ$.

Consider a proposed amount $Q=(aI+bM)n$ recorded at the homes.
For instance $a=-\sqrt5,b=1$ removes the first angular modes of
[the contact survey](../../geometry/ball.py). The payment on one link
has a unique current $J_*$ on that link and its four neighbours with
$DJ_*=\Delta Q$. Explicitly

$$
 J_*=\big[(a+3b)I-bD^TD\big]J .
$$

Multiplication by $D$ proves continuity. Those five links form a tree.
The leaves force the outer currents and then the central one. This
also explains the limits of uniqueness. We require the five-link
support separately for each payment. Sum these responses over an
interval. Every pentagon reads $c^T J_*=(a+3b)c^TJ$.

## 2a · Test against the measured links

The additional hypothesis is that the **same** current, up to a
nonzero gain $k$, supplies the entire integrated Maxwell current for
the electric reading $E=e$. In the
[paper cell](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1509)
the homes are triangles and $D$ is curl. The 12 electric charges are
on the ports with boundary $C^T$. A home amount and a port charge
are separate quantities. Home continuity alone does not imply this
field identification.

Apply [scaled Ampère](../../../../../Lean/Screen/ScaledMaxwellStability.lean#L278)
between the two face readings as in the
[Gauss test](../face_signal/GAUSS.md). At every step the magnetic term
is in the range of $D^T$, so the step size and magnetic initial data
drop out of the projected difference. In the stated units,

$$
 \Delta(c^T E)=-k(a+3b)c^T J .
$$

Even one measured nonzero net with no change forces $a+3b=0$
([total_zero](Payment.lean)). For the proposed angular subtraction
the factor is $3-\sqrt5$. It fails this test. Every local response
in this class that survives has zero total amount per spare half.
This is a necessary condition only.

### An implication for bounded readings with memory

Consider a separate opening with blank links, all singles, all hands
upper and exactly one spare half. Follow its holder through successive
**jointly approved reserve questions involving that holder**.
Include requests from an empty neighbour. Quiet turns preserve the
upper plane. Until the next approval the two relevant prices remain
3.5 and 3, so each of the six directed offers is equally likely at
approval. The next such comparison occurs almost surely. Each move
is shared by both holders and the new holder continues the count.

For each of the three faces at the holder, one of the six choices adds
one to its signed count, one subtracts one and four leave it alone.
The other nine faces cannot change. Thus for $Y_m$ the vector of net
face counts since the start, the conditional mean increment is zero
and the conditional mean squared increment is one. The cross term has
zero conditional mean. The [finite recurrence](Payment.lean) gives

$$
 E\|Y_m\|^2=m,\qquad
 E\|\rho_m-\rho_0\|^2=k^2(a+3b)^2m .
$$

The second equality assumes the projected Maxwell response for every
payment, with $\rho=C^TE$. Face sums here can be compared at the
ends of a chosen count using stable face surveys with no intervening
payments. This calculation is an exact prediction for the continued
one-half preparation. It does not extrapolate the sample frequencies
of the 14-half release. If $|k(a+3b)|>0$, any fixed bound $R$ on the
norm of a change is contradicted by a finite count
$m>R^2/[k(a+3b)]^2$. Even a bounded reader using earlier history then
fails. An unbounded record of past payments evades this bound.

## 2b · If currents away from the payment are allowed

Repeat a guided survey of all twelve faces before, between and after
moving the one spare half 3→8→3. Repeat requests until joint approval,
keeping every reply. At ready ticks 4 and 8 of both homes, 3 pays
then receives the half. Each survey reports zero on every link.
The surveys are sequential. The rule keeps all links fixed during a
survey. In separate controls prepare a double and vacancy at the
two ends with the same reserves, then reverse them on a fresh copy.
Use a strict repair in place of the first payment. At faces 7 and
10 the changes are $(-1,+1)$ and $(+1,-1)$. The [receipts](reversal.json)
include all attempts, local counts, prices and the three or two
surveys. All preparations settle and deliver in five neighbour rounds.

For the angular subtraction write $\alpha=3-\sqrt5$ and let $P$ project
onto the range of $D^T$. If all twelve changes vanish, the unique
current with the required home divergence and zero port boundary is

$$
 J_0=(\alpha P-D^TD)J .
$$

The [integer calculation](reversal.py) verifies that $120P$ fixes
$D^T$ up to the factor 120 and kills $C$. Their ranks 19 and 11
follow from connectedness on both cells. For each of the 30 choices
of moved link, both $J_0$ and its difference from $J_*$ have 26
nonzero entries. The rational and irrational parts must vanish
separately. This is an algebraic alternative, with no measurement
of a remote payment.

**A stronger test needs a stronger premise.** Require zero electric
field at every intervening field step on one fixed cell with no reset,
as when each step uses the unchanged signed links. By
[scaled Faraday](../../../../../Lean/Screen/ScaledMaxwellStability.lean#L311)
the magnetic field stays constant. Ampère then makes the current
rate $D^TB$ constant too. Two strictly positive durations cannot give
opposite nonzero home divergences ([reversal](Payment.lean)). This
excludes even the extended current under this correspondence.

Three zero surveys alone leave another possibility. At unit step take
$G=D^TD$, choose $v$ with $-Gv=J_0$, start at $B=0$ and take
$E=(0,v,0,-3v,0)$ through four steps. Faraday and Ampère give
integrated currents $J_0,-J_0$ on the two intervals, with zero
readings at all three surveys. The [counterexample](test_boundary.py)
checks every link. This illustrates the role of unresolved fields.
Other source contributions, another electric observable and the
gravitational role of stored work remain open. OW-29 still needs
a freely propagating transverse signal and calibrated travel times.

~~~sh
python -B -m model.candidate_laws.duet.openwave.echo.reversal
python -B -m pytest -q model/candidate_laws/duet/openwave/echo/test_boundary.py
cd Lean
lake env lean ../model/candidate_laws/duet/openwave/echo/Payment.lean
~~~
