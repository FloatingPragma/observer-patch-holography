# A payment that home 4 can read alone

**Did my reserve rise by two halves on my first ready tick?** The
probability depends on the incoming orientation even if 4 sees no
terminal tags and no other home's clock. The same distinction holds
on the first question, scoring a wait as zero.

[Preparation](FUNDED.md) · [Bounds](local.py) · [One payment](TRIGGER.md)
· [All later offers](RACE.md) · [The prediction at 4](DECODE.md)
· [Earlier delay bounds](../face_signal/FORK.md)

## 2a · Which records count

Use the funded 2–3 meeting and either no extra half or one ending at
4 or 8. Supply the end of preparation on 4's list. Continue the
[free lottery](../../SPEC.md), keeping every trial. Only face 0
can pay 4. Reserve transfers give at most one half and a payment
on face 7 ends the chance of any face payment here. No other
participant has to be on their first question.

Let $U$ denote this hit probability with an upper hand at 3 and $L$
the contribution starting entirely in level 0 at 3. All other hands
are upper. These are the separate terms of a calculation. The actual
terminal tag 4 gives $U$, and tags 0 and 3 each give $(U+L)/2$.
All loads remain single. The only hand operations before payment
are block-preserving filters and quiet turns. Each subsequent record
has probability equal to the sum of its two orthogonal contributions.
Upper readiness is scalar at a given price.

Here are outward bounds for both readings. The gap $U-L$ exceeds
.00176 in every case.

| Extra at | Mark | $U$ | $L$ |
|---|---|---|---|
| None | Question | .022422–.022505 | .019366–.020563 |
| 4 | Question | .021732–.021813 | .018770–.019931 |
| 8 | Question | .022434–.022624 | .019368–.020667 |
| None | Ready | .022901–.022988 | .019787–.021010 |
| 4 | Ready | .022818–.022907 | .019725–.020942 |
| 8 | Ready | .022914–.023112 | .019789–.021117 |

With tag 4 probability $q$ at 3, the reading at 4 is
$(U+L)/2+q(U-L)/2$. At fixed funding and mark the two coefficients
are common across panels. The [first three panel responses](funded.json)
therefore retain smallest singular value above
$.174\times.00176/2=.00015312$. One panel gives one projection.
Calibrate each row locally with the two sharp upper inputs and the
real and imaginary equal superpositions as in the
[earlier payment test](POLARIZATION.md). For fixed calibration,
errors at most $\epsilon$ per probability give vector error below
$\sqrt3\epsilon/.000153$. These are bounds on probabilities for
conditioned preparations. A single hit cannot identify the input.
A classical terminal tag accounts for the effect.

## 1 · Why the full lottery preserves a gap

Write $c=1$ for the extra half at 4 and zero otherwise. The other
$b=2+\mathbf{1}_{\text{extra at 8}}$ halves can circulate. For the
calculation stop at the first mark at 4 or payment on 7. Lottery
order here is only a way to sum probabilities of local reports.
Until that stop 4 retains its price, even through waits.
In [weights out of 1200](../face_signal/rates.py) its
mark has weight $H=165$ for questions or
$165\exp[(\gamma-3-c/2)/16]$ for ready ticks.

For $k$ spare halves on an active face its approval probability is
$G e^{-k/32}$. Both faces contain 3. For the upper term
$G=e^{(5\gamma-15)/16}$. For the lower term every sequence
of quiet turns and filters preserves the bounds
$e^{(4\gamma-15)/16}\le G\le e^{(4\gamma-14)/16}$, since lower
scores are zero or one.

If the two faces have $x,y$ spare halves respectively, the chance
of a hit **conditional on stopping at this question** is

$$
 f(x,y,G)=\frac{5G e^{-x/32}}{H+25G e^{-y/32}} .
$$

The numerator selects 4 from the five possible payees. The
denominator includes every mark at 4 and every success on 7.
It stays at least $H$, so stopping is almost sure. The formula
increases with $G$ and $y$ and decreases with $x$.

Initially $(x,y)=(2+c,b)$. Before the first reserve transfer, the
weight of a transfer excluding home 4 is at most $T=10$ or
$16$ with the extra at 8. Count directed offers from the funded
homes, excluding offers touching 4. With $G_-$ the lower endpoint
for the chosen term, a transfer therefore precedes stopping with
probability at most

$$
 Q=\frac{T}{T+H+25G_-e^{-b/32}} .
$$

This follows by conditioning at each question on a transfer or
stop, then averaging. After any transfers use $c\le x\le c+b$
and $0\le y\le b$. Weight the initial bounds from $f$ by $1-Q$
and the wider bounds by $Q$. This allows arbitrary later transfers,
waits and turns. The checker encloses the exponentials by rational
alternating sums through degrees 13 and 14.

~~~sh
python -B -m model.candidate_laws.duet.openwave.flight.local
~~~
