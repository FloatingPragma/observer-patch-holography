# Which second transfer occurs before a competing question?

**2a · Duet L0.** After the sign enters home 1 from 0, the new holder
and each possible recipient can count whether the next move reaches
that recipient before a specified interruption. Keep failures in the
denominator. Two such counts recover the ready probabilities on a
funded edge. The [preparation through entry](POWER.md) is
controlled. Every subsequent offer is free. For the two onward
directions we select a shared wait to open the comparison.
These are calculated probabilities of the candidate Duet.
The final law remains open.

[Comparison and budget](../../candidate.py)
· [Local records](../../SPEC.md)
· [Address weights](../face_signal/rates.py)

## Entry and funding

Let $t=+1$ denote a double and $t=-1$ a vacancy. Just before entry
both labels are $r$ half-units, with $r=9$ or 10. The written value on
0–1 is $e\in\{-1,0,1\}$. Entry changes it by $-t$, so the squared
seam cost and the two subsequent labels are
$$
 \Delta=1-2te,\qquad h=r-\Delta=r-1+2te.
$$
The approach wrote $e_{06}=t$. A remote written edge 12–13 is allowed.
Keep tag 4 at the new single at 0. Require all hands upper after entry,
singles everywhere except 1, and labels 7 at 2 and 5. These are
hypotheses on the prepared records. Write
$p(a)=\exp[-(a/2-\gamma)/16]$, $\gamma=(3+\sqrt5)/2$. Until either
local price changes, the rates are $p_1=p_0=p(h)$ and $p_2=p_5=p(7)$.

The table gives the two probabilities $R_j,R'_j$ defined below, in
that order. The onward columns apply separately at 2 and at 5.

| $r$ | $te$ | $h$ | Back to 0 | On to 2 or 5 |
| --- | --- | --- | --- | --- |
| 9 | −1 | 6 | .067214, .067664 | 0, 0 (blocked) |
| 9 | 0 | 8 | .059789, .061229 | .061570, .063050 |
| 9 | 1 | 10 | .053136, .055327 | .058056, .060436 |
| 10 | −1 | 7 | .063400, .064378 | .063400, .064378 |
| 10 | 0 | 9 | .056370, .058213 | .059789, .061736 |
| 10 | 1 | 11 | .050078, .052567 | .056370, .059152 |

A reversal undoes $\Delta$ and restores both labels to $r$. The hold
leaves both at $h$. Onward motion swaps 7 and $h$ and subtracts one
from each. The [native check](../../candidate.py)
in `apply` requires the floor 6 on **both** possible outcomes. Write
$F_j$ for the funded indicator. In particular $F_0=1$ even at $h=6$.

## Two counts on the same free offers

Fix $j\in\{0,2,5\}$. A success is the sign moving from 1 to $j$.
Reject if an earlier question on either local list is a reserve or
face proposal, whatever its answers. This includes a possible release
on the face containing 6–0–1 when $te=-1$. At $j$ allow other load
contacts with singles. At 1 use two versions of the test.

* For $R_j$, reject if an earlier load question at 1 involved another
  neighbour.
* For $R'_j$, allow those other load questions exactly when 1 waited.
  Reject at the first such question where 1 answered ready, even if
  the other home waited.

On 1–$j$ itself allow any number of failed attempts and holds.
A success is a shared record. Check both prefixes ending immediately
before it. Every competing interruption shares a home with success,
so its order relative to success is visible. Two disjoint interruptions
can remain unordered. Either defeats success. A single proposal
touching both homes counts once. Each draw has a fixed positive chance
of ending the test, so it ends almost surely. A different
movement at 1 ends both tests as a failure. A rejected trial scores
zero.

Use 1,200 address slots. Each of the three reserve edges per home has
two directions with two slots each. Each of three faces per home has
five payees with five slots each. Adjacent homes share one edge and
two faces. The other two load edges at 1 have two settings with 13
slots each. For **each** of $j=0,2,5$ the reserve and face union has
$$
 C=(2\cdot12-4)+(2\cdot75-50)=120,\qquad
 D=C+52=172,\qquad D'=C+52p_1 .
$$
Only one fair load setting moves the sign. Its successful weight is
$W_j=13F_jp_1p_j$. The two competing weights $D,D'$ are independent
of whether the target is back or onward. Their dependence on the
chosen opening need only enter through $p_1$.

Every surviving offer preserves these weights. Quiet loads and holds
operate within the upper doublet. Both ready and wait filters are
scalar there. Other accepted load contacts at $j$ meet singles.
An offer disjoint from both homes cannot change either label or
the target seam. Summing all surviving prefixes therefore gives
$$
 R_j=\frac{W_j}{D+W_j},\qquad
 R'_j=\frac{W_j}{D'+W_j}.
$$
These are probabilities of actual second transfers before the stated
interruptions. The unrestricted destination distribution can also
depend on later funding and face releases.

## Which lists start the test?

For 0 the crossing itself starts both lists. For 2 or 5 there is no
recorded simultaneous cut. Require 1's very next question after
entry to be a load with the selected $j$ where 1 waits and $j$
reports 7. Start both lists at this shared question. No earlier
question at 1 could reprice it or move the sign. A question elsewhere
cannot change the target seam, and the shared wait preserves both
labels and upper support. While 1 has no question all other load
questions involve only singles.

The [check](race.py) evaluates the shared start on an immediate
question of each orientation, retaining both answers at the onward
home. Immediate proposals alone give admission probability at least
$26(1-p_1)/1200$. Other histories reaching the same local preparation
give identical race weights. The reported
probabilities condition on admission. The two onward arms use different
selected releases and their probabilities cannot be added to the
return probability.

## Predictions and controls

For funded contacts take odds $O=R_j/(1-R_j)$ and
$O'=R'_j/(1-R'_j)$. Withhold clock frequencies and infer
$$
 p_1=\frac{172\,O/O'-120}{52},\qquad
 p_j=\frac{172\,O}{13p_1}.
$$
The same $p_1$ must follow on every funded arm. At $h=6$ both onward
probabilities are zero, so only the back arm gives this inversion.
The [receipt](race.json) labels the two probabilities `R` and
`R_ready`. For all 12 combinations of $r,e,t$ the calculation uses
the public lottery weights, tests both settings and all four readiness
pairs on every relevant load edge and sums later work and phase
outcomes by normalization. The clock inversion agrees with the direct
rates on all 32 funded arms within $2\times10^{-12}$. On the four
blocked arms the inferred rates are left empty. The comparison assumes
upper support and independent ready answers. No sample uncertainty
is assigned to these branch calculations.

At fixed $r$ put $x=\exp(-te/16)$. Relative to $e=0$, on funded
contacts the first odds change by $x^2$ back and $x$ onward. Dividing
by the measured $p_1$ leaves $x$ back and 1 onward. The second odds
also include the known ratio of $120+52p_1$ between openings.
Averaging the first odds ratios over opposite signs at $|e|=1$
gives $\cosh(1/8)$ and $\cosh(1/16)$ when both signs are funded.
Their geometric means are exactly 1. The arithmetic excess follows
from the sign-dependent bill alone.

For a direct control take a blank 0–1 seam and replace the incoming
$r$ by $r+2te$. This is an additional supplied preparation. Entry
then produces the same $h$, the same funding and both sets of race
probabilities, including the zero onward result. The [next ready
answer after returning](POWER.md) can distinguish the two accounts.
The reversal bills and later face releases can differ.

**Conditional 2b.** On these
detectors a sign-independent source of gravity is unnecessary to
explain the second movements. No physical time, range or universal
response is inferred.

Run from the repository root with
~~~sh
python -m model.candidate_laws.duet.openwave.radar.race
~~~
