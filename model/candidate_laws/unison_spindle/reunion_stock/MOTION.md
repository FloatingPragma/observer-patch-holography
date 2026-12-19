# Does counting completions predict a pull?

**It predicts the location conditional on the intervening holds.**
Applying the same rule before imposing that condition gives a
wrong prediction. The distinction can also be read on the
electric meters.

[Plan](PLAN.md) · [Reader](read.py) · [All histories](read.json) ·
[Independent meter](meter.py) · [Meter scores](meter.json)

## 1 · Two consecutive visits

Use the [complete unpulsed settlements and clocks](REPLAY.md).
Label a vacancy by $q=-1$ and a double by $q=1$. At writes
2, 4, 6 and so on use an [induced matching](../../unison_loom/later.py)
chosen from opening loads, local appointment order and edge
index. Prefer an odd initial sum, then smaller combined slot,
then lower edge index. Skip edges with an endpoint equal or
adjacent to an endpoint previously chosen for that block.
Keep every chosen meeting that enters with loads 1 and $1+q$
in either order. The **before** comparison includes eligible
starts even if there will be no second visit.

Let A have the lower address, B the higher. Write $X=1$ when
the discrepancy leaves the first meeting at A and $X=0$ at B.
The opening difference has a fair sign given the preceding
settings and the entering loads. Both sides always meet the
same three neighbours in the same order. Each side therefore
has two other appointments before the next meeting of A and B.

For the **after** comparison, require a next visit and retain
only cases where all four other appointments give zero transfer
and each outside partner enters with load 1 or $1+q$. Count
the partners with $1+q$ on each side, giving $u_A,u_B$.
Set $g=u_A-u_B$. The before comparison instead uses the same
four neighbours' loads at the start of the first write.

## Why the location odds change

Freeze the entering pair, the other partners' reports of
their own input and output, the output of the second meeting
and all transactions outside this comparison. Redact the
intermediate location wherever it appears. At a meeting of
equals, either sign of the opening difference preserves both
loads. At an unequal meeting only one sign preserves them.
Thus the four other encounters have $2^{2+g}$ possible
sign assignments if $X=1$ and $2^{2-g}$ if $X=0$.
The two central outcomes each determine one sign. See
[the finite count](Response.lean).

Both routes preserve the outside partners' loads, the number
of vacancies and doubles at the intermediate cut and every
load after the second meeting. In particular all later
transactions can stay fixed through the same first stop.
The requirement of a second meeting selects both alternatives
or neither. The [whole-history count](../conditional_entropy/INCIDENCE.md)
therefore gives

$$
 p=\Pr(X=1\mid\text{retained reports})=\frac{4^g}{1+4^g},
 \qquad \frac{dS}{dp}=-g\log4 .
$$

$S$ is the entropy in nats of the two possible entire transactions
in this conditional comparison. The derivative uses $p$ as the
probability coordinate at the specified reference. Every
additional unrevealed sign contributes $\log 2$ to the outside
count. Its mean derivative cancels the one above. The retained
record omits hand answers, separate openings and other analogue
answers that can disclose the route.

Within a block the matching prevents a retained partner from
being another selected endpoint. Even a common outside partner
keeps its original loads. Blocks rejoin before the next selection.
Therefore the conditional sign counts multiply. This argument
also covers both legal orders of service. The [independent count](meter.py)
enumerates the two signs at each of the four appointments on
both routes for all 22,106 comparisons.

**A recorded example.** On [L2-826093](../conditional_entropy/sample/spindle/records/L2-826093)
homes 118 and 124 meet on edge 238 at writes 2 and 3. The double
enters at 118 and stays there. One other appointment of 118
encounters a double. Neither other appointment of 124 does.
There are eight compatible sign assignments when the double
stays and two when it visits 124 and returns. The conditional
odds are four to one. Before the later holds are imposed the
first comparison is fair. At equal loads an observer cannot
distinguish passage of an individual object from staying put.
The measured identity here is the sequence of load reports.

## 2a · Location in the transaction record

| Panel | Eligible starts | Unequal partner counts | On side with more | Log gain of the count over fair |
|---|---:|---:|---:|---:|
| L2 before | 78,345 | 8,798 | 4,303 | −2,255.98 |
| L2 after | 18,883 | 2,797 | 2,219 | 517.64 |
| L2 after, earlier difference agrees | 16,859 | 1,512 | 1,193 | 269.60 |
| L2 after, same starting and ending side | 9,431 | 1,365 | 1,077 | 243.97 |
| L3 before | 12,822 | 1,029 | 488 | −280.96 |
| L3 after | 3,223 | 327 | 261 | 64.63 |
| L3 after, earlier difference agrees | 2,989 | 182 | 142 | 30.74 |
| L3 after, same starting and ending side | 1,614 | 163 | 131 | 33.39 |

The like-partner difference can change between the beginning of
the write and the actual appointments. The third row of each
panel checks that this alone cannot explain the result.
Of those finishing on the starting side, 4,795 L2 and 801 L3
comparisons recorded a transfer at both visits.

Use the [one-sided reading](../seal_survey/AREA.md) as a second
forecast. Let $z=q(l-c)/\sqrt{18}$ with $l$ the lower opening
and $c$ the preceding closing on that edge. Withhold the upper
opening and the separate closing. Multiply the odds $4^g$ by
$\Phi(z)/\Phi(-z)$. This improves the after log score by
2,107.20 in L2 and 352.18 in L3. Reversing $z$ loses 7,766.44
and 1,323.74. The separate closing is withheld even though
the receiving homes have it in their full journals.

Use a within-family threshold $\log(200\times24/0.01)=13.08$.
The before likelihood comparisons use predictable stakes
against each conditional sign law through the stop. The after
comparison uses the product probabilities above. A likelihood
ratio for one fully specified sign law against another has
unit expectation under its denominator, or at most one under
stopping. Individually, the after count against fairness clears
the threshold on L2-109093, L3-1804, L3-2804 and L3-3804.
It falls short on L3-41004 at 12.87. These are exploratory
tests on an archive. Neither receiver sees a pooled sample.

## Hide the location

Use $i,j\in\{0,1\}$ for the entering and final side, with one
for A. The two gains of A are $q(X-i)$ and $q(j-X)$. Read
the [independent impulse meter](../causal_clock/CLOCKS.md)
on both visits. For the oriented edge to corner incidence $C$
in the recorded loop frames and $B$ equal to $C$ times two
over each ring length, the reported impulse is

$$
 F=\mathrm{close}-(l+h)/2+
 \big[(2\,\Im \mathrm{tr}_3-3\,\Im \mathrm{tr}_2)/5\big]B^\top .
$$

Here $h$ is the upper opening. The mean is the transaction gain.
For any weights $W$, its noise variance after summation is
$6\|W\|_F^2+(39/25)\|WB\|_F^2$. This includes shared loops.
Under the ideal Gaussian instrument, the opening averages are
independent of the contrast signs selecting the paths. For the
before and after tests respectively form

$$
 Y=i+q F_t,\qquad Y=(i+j)/2+q(F_t-F_{t+1})/2 .
$$

Both have conditional mean $X$ given the transaction. Only
the after reader sees the final side. Neither uses $X$ or
the two measured gains to form $Y$. No one-sided setting
enters this test.

Use $a=p-1/2$, $L=\sum a(Y-1/2)$ and $A=\sum a^2$. Fair
location predicts zero and the count predicts $A$. Write $V$
for the meter variance from the weights above. For
$\lambda=1/8$ before and $1/4$ after, use log evidence
$\lambda L-\lambda^2(V+A/4)/2$ against fairness and
$\lambda(A-L)-\lambda^2(V+A/4)/2$ against the count.
Condition first on the contrasts to integrate the Gaussian
errors. Each remaining centered binary term of width $|a|$
contributes at most $\lambda^2 a^2/8$ to the log moment
generating function. Before selection this holds at every
eligible comparison in order. After selection condition on
the redacted register. The comparison presumes the stated
independent error law under both models.

| Meter | $L$ | $A$ | Log evidence against fair | Against count |
|---|---:|---:|---:|---:|
| L2 before | −17.76 | 822.90 | −44.60 | 62.70 |
| L2 after | 251.93 | 267.01 | 34.38 | −24.83 |
| L2 after, earlier difference agrees | 143.26 | 143.09 | 20.49 | −15.37 |
| L2 after, same starting and ending side | 100.00 | 130.17 | 11.06 | −6.40 |
| L3 before | −18.07 | 94.81 | −7.14 | 9.23 |
| L3 after | 29.87 | 31.00 | 4.15 | −3.03 |

The [follow-up](CUBIC_PLAN.md) threshold is
$\log(200\times8/0.01)=11.98$. The L2 return subset, each
individual history and both L3 panels are inconclusive in
this concealed-choice test. No claim of an independently
measured force follows.

**Sensitivity control.** Separately reveal $X$ and correlate
$Y-p$ with $X-p$. The [L2 return subset with $g\ne0$](read.json)
predicts 226.82 and reads $246.99\pm26.85$ with one standard
error. Adding the impulses in place of subtracting them and
removing the known endpoint term gives $12.70\pm26.85$.
This confirms sensitivity to motion even though the first
test of its bias on these returns is inconclusive.

## 2b · Which clock effect remains?

At both endpoints exactly one active label separates the two
meetings in both alternatives. The independently detected
difference in transfer has no corresponding change in that
interval. Propagation time within a write, physical separation,
charge identity at equal encounters and the volume enclosed
by a path all require additional comparisons. In particular,
the preference measured after selecting holds cannot be
assigned to an unconditional attraction.
