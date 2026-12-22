# Can every payment be a flight of positive duration?

**In one release, homes 3 and 2 see the same half unit go from 3 to 2,
back to 3, then to 2 again.** The first return requires home 2's tick
to be shorter than .795 of home 3's tick. The next requires it to be
longer than 1.130. No choice of two constant tick periods works.
Counting every question gives the same contradiction.

[Reader](flight_legs.py) · [26 releases](order_clock.json.gz) ·
[Preparation and archive check](ORDER_CLOCK.md) · [Earlier one-clock comparison](CONE.md)

## 2a · Three matched transfers

Use the [two orders](MATCHED_ORDER.md) of 26 approved holds before the
meeting of opposite signs at 3–4. In these controlled preparations the
sign at 0 starts positive and the meeting uses the undo setting. Keep
every subsequent ordinary offer through the archived decision at 3.
The strict comparison leaves a spare half at each of 3 and 4. The
face-0 payment adds two more halves. Other homes begin at the reserve
floor. A reserve receipt into an empty home identifies the only
spendable half there until the next change in price. Follow it through
a debit only if no other credit intervenes.

In release 12, the grouped order, the first face payment goes to 1.
At the three marked transfers each sender has exactly one spare half,
each recipient none. Neither home has another change of price in
between. The half at 3 on the first debit came directly from the
meeting. Use zero-based release and row numbers to locate records.
Only differences on one home's list enter the test.

| Transfer | Row | Ready at 3 | Ready at 2 | Questions at 3 | Questions at 2 |
|---|---:|---:|---:|---:|---:|
| 3→2 | 307 | 37 | 42 | 40 | 42 |
| 2→3 | 868 | 95 | 115 | 100 | 119 |
| 3→2 | 1088 | 121 | 138 | 126 | 142 |

These counts start at each list's first free question. Include the
mark itself, all kinds of questions and each ready even if a partner
waited. The two starting points need no alignment. Exchanging disjoint
questions changes neither the matched transfers nor the differences.

## 2b · A necessary inequality without synchronization

Test an interpretation that splits each payment into a sender's debit
and a later recipient's credit on their respective clocks. Suppose the
three directed legs have positive durations $l_1,l_2,l_3$ in a common
additive time. Let $A$ pay $B$ first. Write $(a,b)$ for A's and B's
elapsed counts from the first payment to the second, then $(c,d)$
for B's and A's from the second to the third. Between successive marks
the home that paid is empty and the home that received is occupied.
Let $u_A,u_B$ be positive durations per count while empty and $v_A,v_B$
while occupied. Evaluate the price **before** each question.

$$
 a u_A-b v_B=l_1+l_2>0,\qquad
 c u_B-d v_A=l_2+l_3>0.
$$

The first equation subtracts B's holding time from A's round trip.
The second reverses their roles. Clock origins cancel, and the legs
can differ in length and speed. With a constant period per home the
ratio $u_B/u_A$ must lie strictly between $d/c$ and $a/b$.
Here the ready counts are $(58,73,23,26)$ and all questions give
$(60,77,23,26)$. Both intervals are empty. Three payments suffice
because a single return gives only one bound on this unknown ratio.

### Resolution and calibration controls

Even allowing each elapsed count to vary independently by at most
$\epsilon$ in either direction requires

$$
 \frac{v_Av_B}{u_Au_B}
 < \frac{(a+\epsilon)(c+\epsilon)}{(b-\epsilon)(d-\epsilon)}.
$$

For either clock, three counts of error still exclude constant periods.
At four counts this inequality alone permits them. These are errors
per interval. A bound per timestamp must account for both endpoints.

Empty and occupied prices are 3 and 3.5. For the exact ready readings
the product of occupied-to-empty period ratios must be below
$58\cdot23/(73\cdot26)$. Even with two counts of error the ceiling is
below $15/16$. Applying the [price factor](AFTER_PAIR.md) in either
direction gives period ratios $e^{\pm1/32}$, with product at least
$e^{-1/16}>15/16$. The price response of a detector alone does not
derive a physical period.

* A stronger clock adjustment works. On release 12 take $u_A=1$,
  $u_B=310/311$ and $v_i=3u_i/4$. All three legs may then last
  $2131/1244$ each.
* On release 16, the interchanged order, the same route gives ready
  counts $(9,5,38,30)$. Constant periods $1,39/43$ allow three
  equal positive legs of $96/43$ each.

These fits concern the marked exchanges only.

## How often does the comparison apply?

The 26 free continuations contain 475 transfers and 103 immediate
returns of an identifiable half to the home that paid it. Immediate
refers to that half's next debit. There may be many intervening
questions. Sixteen strings of three transfers meet the stricter
price conditions above. Six violate the constant-period inequality
on both clocks. Release 12 has the smallest ratio on either clock.

The effect also occurs away from the meeting. On release 0 an isolated
half follows 3→8→18→8→18. The last three payments give ready counts
$(63,73,31,27)$ and questions $(63,74,31,27)$. Both fail the test at
exact resolution. For **non-neighbouring** A and B the reader also
allows each directed leg to comprise a chain of identifiable payments.
At each turnaround subtract the interval from arrival until the
following debit. Only two such three-leg comparisons occur. Both
pass the necessary ready-count test. These are retrospective counts
of possibly overlapping comparisons, with no estimate of a population
rate.

## A stronger test with variable clock periods

**On indefinite continuation almost surely no uniformly bounded positive
clock calibration times every individual transfer as a flight.** Here
both an upper bound and a strictly positive lower bound are required.
This is a prediction for the free lottery beyond the stopping point of
the archive. The following two continuations are calculated examples.

Start after the one face-0 payment. It occurs almost surely under continued
offers since only that face is active, all five ready probabilities are
bounded below, and its proposal probability is positive. All five payees
give stable faces thereafter, as in the [payment test](EMISSION.md).
All loads stay single. Exactly four halves are free above the price floors.

1. Consider a sequence of approved reserve transfers taking the four
   halves to 1. Each half can follow a shortest contact route of at most
   five moves. Send one from 1 to 2, leaving the other three at 1.
2. Follow 2→3→4→7→16→11, then return by the reverse route. The ends
   are five contacts apart. Every destination is empty immediately
   before its receipt. The spare is identifiable throughout the excursion.
3. At the turnaround before returning, insert $N$ approved quiet load
   questions at 11–10. Alternatively, for even $N$ insert $N/2$
   excursions 11→10→11 of the same half.

From its debit until its receipt, 2 counts **one** further question,
a ready answer. From first receipt until final debit, 11 counts
**$N+1$** further questions, all ready. On the second construction
these counts also hold for successful transfers alone. The local
lists match by the sole spendable half at every intermediate receipt.
Splitting the transfers into directed sends and receipts places the
interval at 11 inside the one at 2. Disjoint questions need no times.

Suppose any per-mark periods in common time units are in $[m,M]$,
$0<m\le M<\infty$. They may vary with home, price and entire history.
Allow a further error of at most $E<\infty$ per elapsed interval.
Strictly positive leg times require

$$
 m(N+1)-E \ \le T_{11}<T_2\ \le M+E.
$$

For example, $m=1,M=8,E=4,N=16$ requires at least 13 inside at
most 12. The reader replays release 12 through the face payment at
row 102 and checks both specified continuations from there. Five
transfers collect the halves at 1. The two particular full sequences
from that cut have conditional probabilities about $10^{-77.10}$
and $10^{-90.11}$ respectively. Neither is a sampled occurrence.

### Why arbitrary finite bounds eventually fail

In every settled history all prices are at most 5, since the four
halves can add at most 2 to a home's floor. Every prescribed directed
reserve offer has probability $1/600$, and the specified quiet load
offer is more frequent. Each of two ready probabilities is at least
$e^{-5/16}$. At the start of any block of $31+N$ proposals, pick
the collection routes from the current prices. At most 20 moves
collect the halves, one launches to 2 and ten cross and return.
The conditional chance that the required sequence occurs as a
prefix of this block is at least

$$
 p_N=(e^{-10/16}/600)^{31+N}.
$$

At $N=16$ the bound exceeds $10^{-144}$. The chance of no match
in $j$ successive blocks is at most $(1-p_N)^j$ by conditioning,
without independence between blocks. Thus each fixed even $N$
occurs almost surely. Intersecting these countably many events gives
unbounded remote counts on the same continuation. This defeats even
bounds chosen after seeing the history. The proposal count here
indexes trials of the probability argument. It supplies no elapsed
time or practical waiting-time estimate.

**Scope for OW-08, OW-21, OW-27 and OW-29.** Shared approvals establish
the record links. Assigning separate emission and reception times to
them is an additional hypothesis. The fixed-period interpretation fails
even without imposing a universal speed or a particular geometry.
On indefinite continuation, a positive flight interpretation would
need a way outside the bounded calibration, such as arbitrarily short
periods or unbounded recording delays. A signal defined by collective
transport remains possible. The test supplies no radiation frequency
or angular mode.

Run `python -B -m model.candidate_laws.duet.openwave.radar.flight_legs`
from the repository root.
