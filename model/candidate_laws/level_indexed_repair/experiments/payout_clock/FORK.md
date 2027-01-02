# Let one receiver compare two returns

**2a and 2b · level-indexed repair v0.1 · complete Level 4 sphere.**
A second payment lets a receiver distinguish releases whose
original books match across 396 nearby registers. The paid paths
predict the next payer in **310 of 310** trials. The observer
gets a new reading. The durations of the original gaps and the
final law remain open.

[Plan](FORK_PLAN.md) · [Books](fork.json.gz) · [Acquisition](acquire_fork.py)
· [Replay](fork.py) · [Balance control](BALANCE.md) · [Two receivers](NESTED.md)

## A local question with two possible answers

Start from the [155 original launches](LOCAL.md#what-a-third-observer-predicts-and-where-it-fails).
Seed 1477, placement zero, one unit at each worker. In each
single pulse a receiver gets three or more receipts. Call its
first trip back to itself P and the next Q. The trips start with
two different doors and end with two different payers.

On a separate copy give the receiver one extra unit **at its
first receipt**, before it pays. It pays both doors on one visit.
Ask only who pays it next. Use A at 5357 and B at 5521 on
separate copies. No forecast uses a date for the grant.

| Receiver | P returns first | Q returns first | Both in one intake |
|---|---:|---:|---:|
| A | 155 from 5368 | 0 from 5290 | 0 |
| B | 100 from 5160 | 55 from 5526 | 0 |

All readings match the forecast from the smaller number of
payments. Both receipt priorities and both traversal orders
give exactly the same signed books through the first return.
Every copy settles. The archive stops at that local observation.

**Why the forecast works.** The original signed paths have
disjoint interiors. Before the fork there is only one live unit.
When the two doors pay together, Q finds each interior hand as
it did after P on the original copy. No P payment turned it.
Inductively each arm pays once per active half-service until
one returns. Revisiting a register on the same arm is allowed.
The replay matches every issue and receipt on both prefixes,
including revisits. This calculation uses the service rule to
predict a name. The receiver never reads a service counter.

## How far does the information come from?

On launches 5181 and 5541 the [completed books](LOCAL.md)
out to two contacts of A and B agree. Yet at B the added unit
gives 5526 on the first launch and 5160 on the second.

A sharper comparison uses all original books **through B's
third receipt**, even if pooled afterwards. Supply the cut to
the reader but no launcher identity. Include both lanes of
every home within eleven contacts of B.

| Launch | P payments | Q payments | B's next payer with the extra unit |
|---|---:|---:|---:|
| 5298 | 82 | 84 | 5160 |
| 5307 | 82 | 80 | 5526 |

All 396 register books agree even if the approach, P and Q
are handed over separately. P is identical. In Q only 5307,
5300 and 5310 see different postings. Register 5307 lies twelve
contacts away. The launches are outside the eleven contacts.
Across all $100\cdot55$ pairs with opposite answers, four
pairs agree through eleven contacts and none through twelve.
This gives the exact reach for a lookup on this panel. It does
not supply a way to send all the books to B.

**A stricter test for credit clocks.** Count receipts in each
original trip at homes within d contacts of the receiver. Include
the last receipt and exclude the opening one. Call this $N_d$.
Ask whether the smaller score $\sum_d w_d N_d$ with fixed
nonnegative weights always predicts the earlier return, requiring
a strict difference. This is the [ball-count family](../../openRSI/thermal/shells/RELATIVE_GAIN.md)
on a different preparation and level.

* At A radius two alone works. On 5290 the two counts agree
  through radius one.
* At B on 5298 the P counts are at least the Q counts at **every**
  radius through twelve. No such mixture through twelve can
  predict P strictly earlier. Radius thirteen alone works on all
  155 and also at A. If exact ties are assigned to P instead,
  radius twelve works at B. The tie rule changes the question.

## What follows for a clock?

In the 55 trials where Q returns first, its issue follows P's
issue. Its return precedes any return of P. On **every** strictly
increasing dating of that receiver's postings, Q therefore takes
less time than P has already been away when Q returns. If P can
be followed to a later return its full trip is longer still.
The reverse implication fails when P returns first because it
also left first. Later encounters need a separate identity check.

Transferring even a strict ranking to the two original gaps
requires control of travel under the changed release and of the
waits from receipt to issue. Different [relay waits](../../openRSI/thermal/shells/REISSUE_TIMES.md)
remain possible. The [next test](BALANCE.md) compares controlled
changes to the two paths at one receiver.

Run `python -IBS fork.py`. Repeat with `python -IB acquire_fork.py`.
The decompressed SHA-256 is
`e31b2a51ac0ce667ca68849ca0e7c41b01512a0ef533bf6552a5b462d2ea3c7b`.
