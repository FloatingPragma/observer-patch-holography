# Four terminal seats in ordinary Thread histories

**The same two homes report all four joint outcomes.** On
[L3-1513001](../confirm_view/manifest.json), at 27 contacts a double
arrived at the central comparison on 262's side. Home 201 measured
three different pairs of transaction words. One pair leaves two
possibilities open at 262. All four happened on that one settlement.

[Scope and selection](PLAN.md) · [Reader](observed.py) ·
[Seals and source digests](data/manifest.json) ·
[All individual comparisons](data/results.json) · [Checks](test_observed.py)

## 1 · The local experiment

Select the middle contact of both centres $A<B$. The remaining
contact of $A$ is with $I$, and of $B$ with $J$. Both are last at
both ends, with four distinct homes in all. Call $(A,I)$ inside
and $(B,J)$ outside by address convention. These are local roles.
At the middle contact one centre has load $1+q$ with $q=+1$ for
a double or $-1$ for a vacancy. The other centre has one. Each
partner has one just before the last contact.

The schedule is fixed by the initial ballot or the previous
[closing reports](../../unison_shuttle/law.py). Use the preceding
slot on each home to determine those four inputs. The only
successors of the middle comparison on this write are the two
terminal contacts. Neither has a later contact at either end.
Thus no tested choice can reach any of the four input slots,
including by a different route. Equivalently one can defer the
three independent offer directions until the input readings are
specified. This is a conditional analysis of the sealed records.
The laboratory does not require the four homes to know beforehand
that the other homes qualified.

The [ordinary rule](../law.py) compares independent equal-variance
opening errors about one common signal on each edge. Each direction
is fair conditionally on the past and the other edges' draws.
The central choice sends the signed deviation to either centre
with equal probability. Its next comparison keeps or exchanges
it with equal probability. A vacancy follows the endpoint with
less load. The other comparison leaves two singles unchanged.
Consequently the four final seats are equiprobable conditional on
these inputs. Every branch leaves the same counts of each load
at close. We never condition on a later lifetime or future visit.

## 2a · What can the two centres distinguish?

For a contact word $27a+9b+3x+y$, $a,b$ are the old local and peer
loads and $x,y$ their new loads. Take $A,I,B,J=201,206,262,268$.
The table holds the initial double fixed at 262. Each centre reads
its own middle and last words. The label is the first observed
instance of each outcome, measured at the active write of that
origin. Each reference advances $\pi/(6\log 3)$ per write. There
is no clock duration assigned to the order of slots.

| Final double | First label | 201 reads | 262 reads | Occurrences |
|---|---:|---|---|---:|
| 201 | 161 | 52, 70 | 68, 40 | 8 |
| 206 | 815 | 52, 68 | 68, 40 | 4 |
| 262 | 292 | 50, 40 | 70, 70 | 8 |
| 268 | 1723 | 50, 40 | 70, 68 | 7 |

The same four addresses qualified 50 times in total. The other
visits started with 22 doubles at 201 and one vacancy at 262.
We chose this chart retrospectively for its frequency.

Apply the [finite record bound](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
to these **two transaction words per centre at fixed inputs**.
There are $Z=4$ joint records. In the order “never came to 201,
stayed at 201, moved to 206”, the counts of compatible joint
records are $d=(2,1,1)$. The conditional probability law derived
above gives $p=d/4$. Its entropy is $3\ln 2/2$ and its mean
logarithmic outside count is $K=\ln 2/2$. The last comparison at
262 alone shows a seat change in 7 of the 27 visits. Under the
fair last comparison, twice the probability of that change equals
the probability of an outside seat. The observed fractions
$14/27$ and $15/27$ need only agree in expectation. The proof
uses the fair offers. It does not assume exact empirical equality.

The register matters. Keeping only the central comparison at
262 removes its distinction between 262 and 268. Reducing 201's
reading to whether the double entered gives two inside outcomes
with two completions each. Recording the three offer directions
would allow eight joint settings, since the quiet last comparison
still has a direction. Seven of these occur in the 27 visits.
Continuous meter readings, earlier slots, later histories and
sharp hand signs are outside this four-record calculation.

## 2b · Agreed census

Use every active write, including first and last. For each write
take the shapes in increasing order of $A$ and reserve their four
homes if disjoint from those already reserved. Only afterwards
check the loads. This gives the disjoint panel below. Erasing all
three protected contacts on every reserved shape simultaneously
leaves eligibility unchanged. The full census includes individual
opportunities even if they overlap. One pair shares a final edge
on write 3 of 1503001 and one on write 6 of 1663001. A decision
on one shape could otherwise affect whether its neighbour qualified.

| Settlement | Writes | Seals at 0 / 1279 | Shapes | All eligible | Disjoint eligible | $A$ | $I$ | $B$ | $J$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [1503001](../phase/manifest.json) | 272 | 320 / 316 | 6,043 | 205 | 186 | 51 | 40 | 48 | 47 |
| [1513001](../confirm_view/manifest.json) | 4,518 | 4,566 / 4,562 | 91,794 | 495 | 473 | 120 | 113 | 114 | 126 |
| [1663001](../clock_past/fresh/view/manifest.json) | 443 | 491 / 487 | 10,009 | 414 | 381 | 111 | 90 | 86 | 94 |
| Total | 5,233 | | 107,846 | 1,114 | 1,040 | 282 | 243 | 248 | 267 |

The four seat columns use the disjoint panel. The last comparisons
at $A$ and $B$ show **243 inside and 267 outside seat changes**.
The panel includes 536 doubles and 504 vacancies. Later schedules
respond to previous changes. The census gives no fixed-sample
independence claim across writes.

**Home 0.** On 1663001 it is centre $A$ with $I=256$, $B=64$ and
$J=67$ at labels 115 and 403. A vacancy starts at 0 each time.
It ends at 0 then at 64. Home 0 can tell on which side the vacancy
ended. The second outside seat requires 64's comparison. At seal
0 and 1279 agree on both answers. No physical area, ball, proper
volume or gravitational response has been measured by these counts.

## Replay

The compact data retain all active comparison words, neighbour
orders and sharp signs, plus the six opening readings for each
eligible fork. In the event table, t starts at one. Entry and seat
index $(A,I,B,J)$ from zero. Packed is the prior disjoint selection.
The three directions AB, AI and BJ are positive when the lower
address wins the greater share of an odd sum. Each sign records
the measured offer order even on an even sum. Hand columns use
zero for no active read. The indices of overlaps and home 0
events start at zero.

~~~sh
d=model/candidate_laws/unison_thread/seat_stock
m=model.candidate_laws.unison_thread.seat_stock.observed
python -m "$m" | cmp - "$d/data/results.json"
python -m pytest -q "$d/test_observed.py"
~~~

To re-extract, verify the original three complete settlements,
rebuild the commitments and compare both delivered copies of
each retained column. This needs the two large archives.

~~~sh
scratch=$(mktemp -d)
python -m "$m" ../runs/thread-L3-1513001/confirm ../runs/thread-clock-past-166 "$scratch/data"
cmp "$scratch/data/manifest.json" "$d/data/manifest.json"
~~~
