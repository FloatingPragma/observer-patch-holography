# An exterior phase measurement of a signed cut

**Observer 6 can tell which way one unit passed between 0 and 13,
or whether the net transfer was zero.** After preparation the
travelling probe avoids both homes and every incident contact.
Its terminal phase distribution at 6 gives the answer without
reading a bill or opening the writer's record. Different trails
with the same endpoints give different angles. A residue of the
inferred integer is common to all of them.

[Native calculation](rim_phase.py) · [Receipt](rim_phase.json) ·
[One loop](LOOP.md) · [Payment detector](REFUND_PROBE.md).
Run the following from the repository root.

~~~sh
python -B -m model.candidate_laws.duet.openwave.rim_phase
~~~

## 2a · What the receiver reads

Use the original Duet L0 graph. Start with blank links, price 30
everywhere and a probe of sign $t=\pm1$ at 15 with its opposite
at 6. Use two supplied preparations at 15,
$(e_0+u e_3)/\sqrt2$ with $u=1,i$. All other hands start in $e_4$.
The other loads are single except for the writer.

In Short, Detour and Rewrite put $a$ at 0 and $-a$ at 13,
with $a=\pm1$.
Move the latter to 0 and cancel. In the return control move a
single deviation $-a$ from 0 back to 0, leaving 13 single.
The blank omits the writer. End preparation with a comparison
of face 5 on 0, 1, 5, 6, 15 with payee 1. Only the last route
in the table releases work. That release changes the terminal
6–15 link. Withhold the writer and the face answers from the
decoder. Trial selection uses the prescribed preparation. The
receiver needs repeated matches from one such preparation, even
when its identity is hidden.

| Writer | Moves before the face comparison |
| --- | --- |
| Short | 13–18–9–2–1–0 |
| Live | 0–1–2–9–18–13 |
| Placed | Already at 13 |
| Detour | 13–14–19–5–1–0 |
| Return | 0–1–2–9–19–5–1–0 |
| Rewrite | 13–14–19–5–1–2–9–19–5–1–0 |

**Presence control.** For Live, start only the writer $a$ at 0,
leaving 13 single. For Placed start only $a$ at 13. In both
cases after positioning the writer, append the three choice-0
questions 13–14, 14–19 and 19–5 with both participants waiting.
They connect the writer's last record to the common face question
without altering the trail. The face ends preparation.
Both writers now have the same sign at 13. Short instead leaves
singles at both endpoints. The comparison concerns this cut. It
does not require the holder at 13 to stay there after its last
matched question.

From that preparation, follow the probe on the walk below or
its reverse. Use independent repetitions of the same preparation.

~~~
15–5–19–9–2–3–4–7–17–12–11–16–7–17–8–3–2–1–5–19–14–10–15
~~~

Finally cancel on 6–15 with choice 1. The stop is tick 2 at 6
and tick 4 at 15, counting the face. Apart from the three explicit
waits require all participants ready. Use moving load settings on each
route. Keep work 3 and phase 4 on every new single until the
stop. At the stop sum both work answers and the phase at 15.
At 6 record **all five** phase probabilities conditional on the match.

Keep each participant's questions through its own last listed event.
Successive events share a home. Sum unrelated offers by the
[pending participants rule](CURRENT.md#matching-the-local-records).
The receipt gives the proposal factor, complete match probability
and both conditional distributions per direction. Multiplying gives
the individual rates per opening, counting every miss as zero.
Complete matches range from about $4\,10^{-121}$ to $2\,10^{-82}$.
These are probability calculations. No archive resolves them.

Write $Y_u=P(0)-P(3)$ at 6, $Z=Y_1-iY_i$. For each direction
$d=+1,-1$ divide $Z$ by its blank for the same direction and
probe sign, giving $R_d$. Decode $R_+/R_-$ as described below.

| Writer, $a=+1$ | Forward $Y_1$ for $t=-1$ | Reverse $Y_1$ | Quotient angle | Integer $x$ | Cut $s$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Blank | .029701 | −.036063 | 0 | 0 | 0 |
| Short | −.017447 | −.008486 | −1.111111 | −2 | 1 |
| Live | −.017447 | −.008486 | −1.111111 | −2 | 1 |
| Placed | .029701 | −.036063 | 0 | 0 | 0 |
| Detour | .085700 | −.053643 | 2.222222 | 4 | 1 |
| Return | .077709 | −.038359 | −2.949852 | 6 | 0 |
| Rewrite | .024636 | .032320 | −.727630 | 10 | 1 |

All five conditional phase probabilities agree for Live and
Short at each setting. Placed agrees with Blank. This checks
whether the sign was transported into the region. Inferring
its present value requires the opening contribution. Acquisition
probabilities can differ between the preparations.

Reversing the writer conjugates the quotient. Reversing just the
probe leaves it unchanged. Reversing both preserves the entire
matched list of scalar prices through the walk and flips the
inferred sign on all four nonzero transfers.

## 1 · Why the exterior comparison works

Write $D$ for incidence with $+1$ at the lower address on each
edge. For the agreed cut after preparation assume an arbitrary
integer trail $e$ with

$$
De=s(\delta_{13}-\delta_0),\qquad s\in\{-1,0,1\}.
$$

The [cut identity](CUT.md) identifies this with the **change**
in signed load, retaining the opening offset. Every region
containing 13 but excluding 0 gains $s$. Either endpoint may
now be single. Let $c$ count forward walk passages with increasing
address positive, and set $x=-c^\mathsf{T}e$. Direct integer
multiplication gives $Dc=0$, $c^\mathsf{T}c=24$ and
$c+D^\mathsf{T}f=0\bmod 6$ with

~~~
f = (0,0,5,5,0,1,0,1,4,4,5,5,4,4,4,0,0,3,4,3).
~~~

Thus $x=4s\bmod 6$. Residues 0, 4 and 2 give 0, +1 and −1.
Every integer circulation changes $x$ only by a multiple of six.
The walk can be built from the two circuits joined by 2–3
and its retrace. Its coefficient on that bridge is zero.

### Which integer readings are necessary?

The [real-transfer result](REAL_TRANSFER.md) lets us weaken the
initial assumption of an integer trail. Allow any finite preparation
under its price and update rules. For the exterior scan require
that each load step transfers the intact unit to a single.
This is an independent calibration, since a change in load cost
can otherwise hide an edge cost. At the first crossing of any
edge in the walk, the previous reading there is whole by
the unit probe theorem. Later writes on the probe add integers.

At $c_j=0$ the two endpoint labels in $f$ agree, since they
are congruent modulo six and both lie between zero and five.
Consequently the integer vector $z=(c+D^\mathsf{T} f)/6$ is
supported entirely on crossed edges, and

$$x=4s-6z^\mathsf{T}e.$$

The boundaries of $\{i:f_i\ge m\}$ for $m=1,2,3,4$ likewise
use only crossed edges. These are three distinct nested regions
since the middle two coincide. Each contains 13 and omits
0, 6 and 15. Summing the incidence identity there shows that
$s$ itself is whole. Under the two-endpoint support assumption
and $|s|\le1$, the same phase decoder therefore applies without
assuming whole readings on the unvisited links of the
prepared trail. In Live, each such region starts neutral, so the
recovered change also gives its signed content before the scan.

**How the phase gives the integer.** Let $\theta=5/18$ radians
from the [separate calibration](RETURN_CALIBRATION.md). An
increasing move reads the incoming link as a relative phase
$-\theta e_j$ on the upper doublet and changes $e_j$ by $-t$.
A decreasing move reverses both signs. The probe's own earlier writes
contribute $t\theta(c^\mathsf{T}c-22)/2=t\theta$ in either
direction. Indeed, on each edge the cross terms in the squared
signed count pair each passage with all its predecessors. This
phase agrees with the blank. Each score filter and turn preserves the triplet
and doublet separately. Changing a ready price multiplies the
whole filter by a scalar. The opposite-hand readings factor from
the probe, and the strict partner at 6 remains in the doublet.

The two supplied input phases therefore read the complex cross
term as in the [circuit comparison](LOOP.md#2a--predict-the-last-answer-from-work).
For terminal link $h=e_{6,15}$ the final motion to the lower
address contributes $+\theta h$. Consequently

$$R_d=\exp(i\theta(dx+h)),\qquad R_+/R_-=\exp(2i\theta x).$$

On the rewrite with $a=+1$ the last link is −1. Treating it as
blank in just the forward reading would give 9 instead of 10.
Reversal eliminates this error. Pooling phase tags 0 and 3 leaves
the same conditional distribution as on the blank for every case.
Preparing just $e_4$ at 15 also loses the response. The executable
checks the latter control on all seven forward preparations with
$t=-1,a=+1$, keeping the prices unchanged.

**Resolution.** Exact angles identify any integer since
$\theta/\pi$ is irrational. For the tested price, success in both
directions bounds the range independently of the recorded debits.
Each odd move charges the travelling price half the link cost.
The total debit across both ends telescopes to
$\|e-tdc\|^2-\|e\|^2=24+2tdx$. The traveller must end at or
above 3, giving $|x|\le15$. The code also checks these 52
work totals against the actual payments.

Choose the closest of the 31 candidate quotient phases. The minimum
angular spacing is .172074 radians. At exact calibration each
$|Z|$ exceeds .037 on these preparations. Absolute errors at most
.0005 on each conditional contrast give total angular error at most
$4\arcsin(\sqrt2\, .0005/.037)<.085$. No uniform positive tolerance
follows for unbounded integers.

## 2b · Scope of the inference

The two directions and two launch phases require the same prepared
trail and fixed phase conventions. The measurement is destructive.
A mixture of different trails can invalidate the inversion. The
signed cut theorem allows arbitrary integer circulations subject
to the stated divergence, a funded comparison, the calibrated
hands and no intervening rewrite on the read contacts. The probe
can cross the writer's trail. The preparation itself touches 0.
The detector uses no later contact with 0 or 13.

Two restrictions matter. Moving the endpoint from 13 to 18 by
omitting the first step of the short writer changes the support,
yet the walk and terminal link see the same signed trail.
Allowing a real-valued signal also breaks the implication. The
receipt gives $v$ with $DD^\mathsf{T}v=6(\delta_{13}-\delta_0)$.
The signal $D^\mathsf{T}v/6$ gives a unit transfer but zero on
every circuit. Adding column 4 of Duet's face matrix to the
numerator gives both $x=0$ and a blank terminal link, imitating
both blank phases. This algebraic example violates the half-unit
work condition on the test walk. It is a control outside the
proved price class.

**OW-01 and OW-20.** This detector reads the signed transfer by
phase independently of the payment decoder. Both use the same
declared local transport. A memory of signed passages on each
contact still fits. A physical electric charge, a force at a
calibrated separation and a freely propagating field remain open.
