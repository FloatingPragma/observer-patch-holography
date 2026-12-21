# Two disjoint releases after one cancellation

Duet L0 · 1, 2a and shared order in 2b · OW-08, OW-29

**Observers 19 and 8 each see a face release of one unit with
probability one** after the following preparation. Each sees a
different newly written edge pair. Neither receives a prescribed
payment. The release names one of the five participants as payee,
uniformly at random. Both exterior observers personally getting
their respective payments has probability $1/25$.

[Checker](fork.py) · [Records and bounds](fork.json). From the repository root run
`python -B -m model.candidate_laws.duet.openwave.face_signal.fork`. The numbers are
calculations under the ordinary proposal law. The short native
replays exhibit positive branches for both orders.

## What was supplied

Use blank edges, upper hand 4 everywhere, vacancies at 17 and 9,
doubles at 5 and 3, singles elsewhere. In half units start with
10 at 17, 7 each at 7, 4, 0 and 1, and 6 elsewhere. Match this
finite preparation through joint approvals. The replay takes
native work answer 3 and tag 4 at every new single. All required
responses have positive probability.

1. Move the vacancy along $17\to7\to4\to0\to1\to5$. After the
   cancellation the two spare halves are at 1 and 5. Move the first
   to 2 and the second through $5\to1\to2\to9$.
2. Move the second vacancy from 9 to 2. All reserves now equal 3.
   Cancel at 2–3. The shared report reads loads $(0,2)\to(1,1)$,
   edge $0\to+1$ and reserves $(3,3)\to(3.5,3.5)$.
3. Mark a stable question on face 1 and another on face 10 before
   any further change. These disjoint groups each include **one
   endpoint of that cancellation**, 2 and 3 respectively. Neither
   19 nor 8 participated in the writer or the cancellation. The
   checker takes all ready at both markers. Start each listener's
   counts after its marker. Neither marker counts at the other listener.

Now remove all scheduling instructions. Include every subsequent
proposal, refusal and reserve payment. No future reading is a
condition of the launch.

## The two outgoing records

At the source, every load is now single. The only remaining changes
of edge labels are approved face releases. A contrast $c$ above
threshold in magnitude pays $2|c|-5$ units and subtracts the
oriented face cycle times the sign of $c$.

| Event | Contrasts at 0, 1, 10 | Squared edge cost | Spare halves |
|---|---|---:|---:|
| Before the second cancellation | $2,-2,-2$ | 6 | 0 |
| Cancellation | $3,-2,-2$ | 7 | 2 |
| Face 0 releases | $-2,-3,-3$ | 6 | 4 |
| Face 1 first | $-1,2,-3$ | 5 | 6 |
| Or face 10 first | $-1,-3,2$ | 5 | 6 |
| Both complete | $0,2,2$ | 4 | 8 |

The checker bounds every other absolute contrast by 2 throughout.
Face 0 writes the incoming edges of both children. They are
disjoint and either can go next. The final arrows are
$9\to19\to5$ and $17\to8\to3$. Each listener sees its two arrows
appear on its own face, with incoming contrast $-3$, opposite
cycle update and two spare halves credited to the named payee.
Reserve transfers alone have no such edge update and move one
half without increasing total reserves. The two payments cannot
be a relaying of the two halves paid on 2–3.

This is a triggered discharge. The final pair supplied two units
of load cost. Six units were already stored on edges and four
remain after settlement. Together these account for the four
spendable units. Attributing the entire outgoing work to the last
pair would double its contribution.

**Control.** Exchange the starting signs at 9 and 3 and use the
corresponding move to 2. The terminal report instead has incoming
loads $(2,0)$ and writes $-1$, with unchanged local payments,
edge cost and question counts in the preparation. The three
contrasts are now $1,0,-2$. Every face is stable forever. The
control differs already on the face 1 marker. At 8 the face 10
marker has the same incoming loads, reserves and edges in both arms.

## Delays with competing reserve payments

All hands remain upper. At home reserve $3+x$, readiness is
$d e^{-x/16}$ where $d=\exp[(\gamma-3)/16]$. A successful release
at any specified unstable face thus has probability
$u d^5 e^{-X/16}$ per proposal, where $u=25/1200$ and $X$ is
its five homes' current total excess. Each listener receives a
question with probability $v=165/1200$. Transfers redistribute
the excess without changing its total.

Before face 0 releases, total excess is 1. Its release and a
question at 19 or at 8 considered separately are disjoint events.
Count questions, or only the listener's ready answers as ticks.
At a competition between a root success and a listener mark,
the root wins with probability $p=a/(a+b)$, with

$$
u d^5 e^{-1/16}\le a\le u d^5,\qquad
b=v\quad\text{or}\quad v d e^{-1/16}\le b\le v d.
$$

Afterwards total excess is at most 3 until the listener sees
its release, allowing for the other child finishing first.
On a listener mark its own child releases with probability
$q$ in $[(u/v)d^k e^{-3/16},(u/v)d^k]$ with $k=5$ for
questions and 4 for ticks. On a tick the listener's own
ready factor cancels. These bounds hold given every past.
Discarding unrelated offers gives mixtures within the same
bounds, even with arbitrary intervening reserve movements.

Take the upper and lower endpoints for the two hazards. The total
delay is stochastically bounded by the corresponding sums of a
geometric failure count before the root and a geometric trial count
through the child. This follows by using fresh uniform thresholds
at each counted competition. The bounding stages can be independent
even when the native durations are correlated.

| Either listener | Mean | Release on first mark | Complete by 20 marks |
|---|---|---|---|
| Questions | 14.8735–16.8869 | .01250–.01594 | .69791–.76197 |
| Ready ticks | 14.0826–16.4885 | .01307–.01761 | .71029–.78774 |

A face already unstable when counting starts, staying active until
paid under the same excess bound, would release on the first
question with probability at least .11147. The bounds distinguish
these two timing accounts.

## A shared test of order

At the first question on face 0 after its release, including a
refusal, the participants can compare the two child-edge updates.
A specified child alone has released with probability at least

$$
\frac{d^5 e^{-2/16}}{1+2d^5}\frac1{1+d^5}>.1495 .
$$

The first race is between two child successes and the common
question, the second between the remaining success and that
question. Reflection exchanging 2 with 3, 1 with 4 and 19 with
8 maps the price process and the two active faces into one
another. The source prices are symmetric, the root payee is
uniform, and upper readiness depends only on price. The two
one-child readings are therefore equally likely. This test
does not order disjoint events by a universal clock.

A classical release of stored work explains the readings.
The supplied preload, addresses and local delays establish
neither propagation at a calibrated speed nor transverse
polarizations, photon identities or a radiation spectrum.
