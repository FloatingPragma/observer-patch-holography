# Did a distant decision change the sender’s own reading?

**Yes. On Loom L2-6093, home 26 recorded two replies around
the same six contacts in opposite directions.** On each trip
a double reached the final comparison exactly when all five
preceding choices transmitted. Reversing even the middle
decision at home 30 changes what 26 reads. The electric
record outside these trips distinguishes two opposite starting
contributions at 26 and 30.

**The timing is restrictive.** Treat each visit to a given
contact as a fixed instant on each endpoint’s steady clock.
Even allowing each home its own period and offset forces zero
travel time around this ring. Separate sending and receiving
within the appointment and both a steady and a slowly expanding
chart admit the contact order. The [clock and radius tests](ANSWER_CLOCK.md)
leave physical ranging and gravity open.

[Plan and follow-ups](ANSWER_PLAN.md) · [Calculation](answers.py)
· [All returns, measurements and alternatives](answers.json)
· [Independent checks](test_answers.py) · [Finite implications](Answers.lean)

## Replay the replies

From the repository root with the model dependencies installed run

~~~sh
python -B -m model.candidate_laws.unison_loom.answers
python -B -m model.candidate_laws.unison_loom.answer_view loom-answers.html
~~~

The first command prints the results. Open the second file
locally. Choose either direction and reverse any combination
of decisions. The [reader](answer_view.py) shows the incoming
load and keeps the hand signs of the [observed trips](answer_template.html)
separate. The hexagon shows the order of crossings. The observer
has yet to measure its physical shape.

## 1 · Preparation and 2b · Agreement

Use the [same eight Loom histories](manifest.json) from
random initialization through complete settlement.
[Download the measurements](https://floatingpragma.ai/experiments/lss202-data.html#data-loom).
The manifest SHA-256 is
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
Receivers 0 and 79 on L1 or 0 and 319 on L2 match the
active commitments after delivery. The receiver can compare
the before and after tuples on both sides of each appointment,
matched by seam and occurrence. The returning home A reads its
own incoming comparison directly. Route certification and
checking the other instruments use the shared archive.

Start with the [isolated return test](LOAD_RETURNS.md).
A vacancy or double differs from a single by a unit of sign
$k=-1$ or $+1$. A sends the discrepancy to a single. Follow it
through singles until the first meeting back with A, where A
is a single and the unit transfers into A. Require the existing
test of the alternative launch and stopping. Keep every relay
visit C with at least two crossings from each end, including
repeated visits. Vary two odd allocation signs, at launch and
on leaving C. Each is decided by a fresh opening difference.
Keep every other comparison sign, even those unused at even
totals. These variations are allowed by the repair rule.
They do not specify the same electric or hand outcomes in
the altered histories.

Let a and c indicate the transmitting choices. At C require
a single before arrival, an incoming partner carrying $1+ka$
and then a load of $1+ka$ at C. At departure require the
same load there, a single partner and $1+ka(1-c)$ left at C.
At the identified return A must have one and its incoming
partner must have $1+kac$. Check all four cases through
receipt, including whether either sign of discrepancy has
vanished at an earlier stop check. For an actual launch,
reversing just the reply must leave every intervening
incoming **load pair** at A unchanged. Other observations
could already differ.

| Visits, including repeated relays | L1 | L2 |
|---|---:|---:|
| Passed all checks | 92 | 1,834 |
| Earlier change at A | 5 | 260 |
| Wrong partner reading on return | 22 | 602 |
| A’s own load changed | 5 | 83 |
| Earlier stopping | 0 | 37 |
| Distinct launches among passes | 32 | 406 |
| Distinct relay homes counted per history | 50 | 651 |

Each failure is counted at the first failing alternative.
The [independent check](test_answers.py) evaluates four copies
of each passing load circuit in parallel using bit masks for
vacancies and doubles. It starts from the delivered initial
loads and processes every gate. The two legal service orders
also give identical selections. Disjoint appointments commute.
The alternatives are finite calculations. Each launch and
reply contributes just its one observed outcome. The selection
depends on the outcomes, so the pass counts estimate no
probability of successful transmission.

## Five choices on a single ring

The first two contacts in the table share the same local
label. Their common home records their order. The final
comparison reads the incoming pair before applying its own
allocation. Numbers in parentheses are seam addresses.

| Step | First direction | Write | Second direction | Write |
|---|---|---:|---|---:|
| 1 | 26 → 29 (92) | 3 | 26 → 27 (260) | 13 |
| 2 | 29 → 31 (424) | 3 | 27 → 25 (257) | 13 |
| 3 | 31 → 30 (420) | 4 | 25 → 30 (64) | 13 |
| 4 | 30 → 25 (64) | 4 | 30 → 31 (420) | 14 |
| 5 | 25 → 27 (257) | 5 | 31 → 29 (424) | 14 |
| Read | 27 → 26 (260) | 6 | 29 → 26 (92) | 15 |

After finding these trips we varied all five allocation
signs together in each direction. Start each test with
its own recorded prefix. All 32 settings reach the comparison.
At each step the next home has two exactly when all the
choices so far transmit. With a single on both sides a
later sign has no effect. The final incoming pair at 26
is (1, 2) on the archived setting and (1, 1) on all 31
alternatives. This is a conjunction. A single negative
answer cannot identify the failed step. The two trips do
not establish persistence of one particle between launches.

## 2a · Does a separate meter see the transfers?

For each of the four positions use the orientation and sign
of each distinct observed transfer once, even where it serves
several relays. The [electric detector](LOAD_RETURNS.md#2a--an-electric-check-without-the-load-readout)
uses the closing minus the average opening, with the measured
loop kick added back. The driving opening differences cancel.
Selection never consults a mean, loop report or hand sign value.
For signed weights w, ring matrix B before step $h=1/3$,
the conditional variance of the sum is
$6\|w\|^2+3(13/25)h^2\|wB\|^2$.

| L2 position | Distinct readings | Signed mean | Standard error |
|---|---:|---:|---:|
| Launch | 406 | 1.015 | 0.126 |
| Into relay | 1,030 | 1.075 | 0.079 |
| Out of relay | 1,030 | 1.027 | 0.079 |
| Into sender | 406 | 0.919 | 0.126 |
| Two rings at 26 alone | 12 | 1.823 | 0.737 |

The prediction is one at each position. Different rows reuse
reports. The last comparison has limited precision. The
[earlier hold discrepancy](LOAD_RETURNS.md) and the
[long-series residuals](MOMENTS.md) still apply to this
instrument family.

## Which relays belong to the initial electric pattern?

Use the [same outward sums](MOMENTS.md) before projection onto
the 48 angular moments. Merge each closing with the next opening
and keep the final closing alone. The mean at home j after write
i is $L_{ij}-L_{0j}$, with load L. Take the precision-weighted
mean over labels. Round to the nearest of −1, 0 and 1 to
estimate $1-L_{0j}$. The electric classifier sees no load or
route. It has a possible bias equal to the weighted mean of
$L_{ij}-1$. Score against the hidden starting labels.

| Panel | Correct | Total | False nonzero calls | Missed nonzero | Wrong sign |
|---|---:|---:|---:|---:|---:|
| L1 all | 211 | 320 | 91 | 17 | 1 |
| L2 all | 1,213 | 1,280 | 56 | 11 | 0 |
| L2 relay homes | 618 | 651 | 29 | 4 | 0 |

For each ordered pair of homes take the first passing visit
per launch and compare every pair of nonoverlapping launches
whose first receipt precedes the second launch by label.
On L2 there are 40 such pairs, 13 with a nonzero initial
relay term and four with nonzero terms at both ends. On L1
there are three, all with zero initial relay term.

These four L2 examples are selected **using** the answer key.
Exclude both trips, dropping any pair of meters for which
either reading falls inside either trip. Read the two named
addresses with no tuple values in the estimator. For a second
check, retain only known single closes. That check uses the
single flag to eliminate the bias. The reported standard errors
describe Gaussian meter noise. They omit selection uncertainty.

| L2 | A, C | Initial terms | Outside trips | Single closes only |
|---|---|---|---|---|
| 6093 | 26, 30 | +1, −1 | 0.834, −0.957 | 0.834 ± 0.171, −0.957 ± 0.170 |
| 7093 | 237, 236 | +1, +1 | 1.036, 1.024 | 1.107 ± 0.253, 1.005 ± 0.253 |
| 8093 | 97, 96 | +1, +1 | 1.649, 1.327 | 1.521 ± 0.420, 1.327 ± 0.397 |
| 9093 | 35, 44 | −1, +1 | −0.783, 1.291 | −0.698 ± 0.356, 1.405 ± 0.346 |

All eight outside scores classify correctly. The signal gives
a class at a registered address. It cannot uniquely identify a
home from its sign. As a sensitivity check, replay just paired
labels whose home headers can reach A before its second launch
by the [parent-link delays](INSIDE_OUT.md), including the first trip.
For 26 and 30 the means are 0.474 and −0.766. The first rounds
to zero. The other six calls succeed, one with only two labels.
This is a retrospective availability mask. A header alone
cannot reveal the underlying electric words.
