# Which advances get through ordinary traffic?

On the supplied Level 202 patch, observer 1 made 286
three-payment visits with something left over. Observer 6
had a short intake on its 196th group. Together the two
ordinary books predicted that **6 would pay 3 early** in
the changed experiment. The extra payment went through
side 0. Observer 3 recorded payment 197 on that contact.

In another trial 25 made 184 such visits. The first 184
intakes at 12 were all full. The model predicted that
the change would stop. The books of everyone outside
the three initial stations kept the same ordered contacts.
Numbers here are twice the physical home plus the lane.

These are results of [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. [Plan](STOCK_PLAN.md) ·
[Reader](stock.py) · [Native runs](stock_run.py) ·
[Recorded decisions](stock.json.gz)

## 2a · A decision from two ordinary books and one test book

Use the default opening with four units per working station.
Follow the first side from an even R to Y, then the first
side of Y to X. Require three distinct working registers.
Advance both first sides one place at R and Y and move
one unit from R to X. Start with clean books. These
are exactly the holdings and hands after two single
payments R to Y to X. No journal entries are fabricated.

On the ordinary opening, read Y until the start of an issue
group with at most three units available to spend. Count the
earlier groups as J. This needs only Y's original book.
At the first issue and after each three issues, count all
receipts before the next issue. Three plus receipts minus
issues gives the available number. Stop when receipts no
longer exceed issues. Earlier groups each pay X once.

Read the first J receipt groups at X, stopping at the first
one with fewer than three payments. In that case predict
one extra issue on that visit in the changed experiment.
Name the side following the ordinary payments. If the
first J groups are full, predict no early issue at X.

Now give a separate reader just the **changed** book of X
and its slot for Y. Skip the first three issues. Skip each
complete triple of receipts and the following three
issues. Read the first short group of receipts. If Y is
among the payers, report an advance and read the extra
issue. Otherwise report a stop. A fourth consecutive issue
closes an empty group. No computer tick enters this test.

## 1 · Why the decisions agree

In the first even visit R leaves out the payment to Y
and makes its other two. X makes three and has one left
to spend. All other senders act as before. Y now lacks
one unit and its hand is one further on.

While ordinary Y has more than three to spend and X gets
full intakes, both changed stations pay through all three
doors on each visit. The order of Y's issues changes.
The sets of contacts agree, and receivers have fixed
priorities. The same one-unit differences persist.
There are two ways out.

* If the first short intake at X comes within J, Y still
  pays all three. X receives one or two payments in both
  runs. Its extra unit buys exactly the next side.
* Otherwise, on visit J + 1 ordinary Y has between one
  and three to spend. It has at least one since the
  previous visit left a surplus. The changed Y skips
  precisely its first payment to X and pays the remaining
  sides. Both hands at Y now agree. X misses that one
  receipt and spends its surplus to pay exactly the same
  sides as in the ordinary run. Holdings and directions
  agree everywhere. The changed short intake excludes Y.

The first group with no surplus at Y need not be complete. Settlement
guarantees an end to the earlier surplus visits. Payloads
do not decide any issue. A claim about contact order
alone therefore leaves the carried information open.

## 2b · Comparisons on complete books

Survey all eligible starts at placement 1 and seed 1477.
These counts are **forecasts** from seven ordinary
settlements. The last column counts an early payment
straight to a collector or an absorbing exit.

| Level | Stops | Pays back to Y | Pays another worker | Exit |
| --- | ---: | ---: | ---: | ---: |
| 0 | 2 | 2 | 6 | 0 |
| 1 | 21 | 4 | 22 | 0 |
| 2 | 99 | 34 | 74 | 0 |
| 3 | 334 | 156 | 340 | 4 |
| 4 | 1,346 | 690 | 1,358 | 18 |
| 5 | 5,492 | 2,656 | 5,401 | 51 |
| 202 patch | 868 | 362 | 834 | 25 |
| All | 8,162 | 3,904 | 8,035 | 98 |

Of 20,199 forecasts, run **39** changed openings. Twenty-one
positions were fixed by address before scoring. The other
18 fill out the first examples of the different outcomes.
X's local reading agreed with all 39 forecasts, including
the visit and side on every early issue. The fixed positions
gave nine stops, two returns to Y and ten other workers.
The full sample gave 13 stops, nine returns, 13 other
workers and four exits.

At every worker receiving an early issue, match the directed
ordinal and the payload. On short intake number k the extra
payment is number k + 1 on that contact, counting the opening
departure. All 13 new workers had different contact books.
All 13 stops preserved every outside contact book. Across
the 39 comparisons two had changes of payload somewhere
outside on otherwise identical contact words. The archive
includes Y and X from the ordinary arm, X from the test,
the receiving prefix for a working destination and the
full settlement fingerprints. Regeneration checks the
other books.

## Why the lead cannot accumulate on a contact

The following bound also works beyond stock four. Assume
fixed cyclic doors, initially at least one unit per worker,
no later grants and the ordinary alternating service. First
compare two openings differing by a single legal two-edge
advance as above. Write $u_i$ for the cumulative number of
issues at worker $i$. Use the ordinary cyclic lists.
Let $N_i(u)$ count all arrivals at $i$ among those
prefixes. If $b_i$ is the ordinary initial stock less
one, the update of an active worker is

$$
u_i'=\min(u_i+3,\ b_i+N_i(u)).
$$

The inactive coordinates remain unchanged. Both terms
are increasing in the weak sense in every count. The
changed opening has the same recursion if its cumulative
count includes one advance at each of R and Y. Indeed
the differences of the two openings are exactly those
two debits and their two credits. Its initial corrected
vector lies between zero and the ordinary vector after
two half-services. R can pay, and its payment lets Y pay.
Both comparisons are at the same lane parity. Induction
therefore bounds the corrected counts after any number
of half-services by the ordinary counts then and two
half-services later.

Applying the cyclic lists to those bounds shows that
**each directed side is ahead by zero or one payment**.
In one visit no side is paid twice. Extend settled runs
by empty service. The bounds coincide at settlement, so
the corrected counts agree everywhere. A negative launch
in the [regular experiment](README.md) reverses the two
roles. A meeting uses disjoint advances of opposite signs
at launch. Compare each arm with the opening obtained by
advancing the missing pair. This gives the terminal
identity for the meeting too.

The calculation bounds order effects despite changes in
stored messages. It excludes a permanent gain at a distant
collector from this advance alone. An observer can still
distinguish the ordered contacts on its way there. It
provides no measurement of a force or a particle mass.

## Replay

Run `python stock.py` here for the local decisions and
`python stock_run.py` in the native environment to repeat
the survey and changed openings. Check the bound at every
half-service on Levels 0 and 1, every 257 on larger levels
and around the two deciding visits. Compare settled stock,
hands and all directed totals. Reverse independent work
and check fingerprints. The uncompressed archive has SHA-256
`445ed516723f8a8999cc0431dc2017d6a62cadc083d60bd49e1e54fbd20979ac`.
