# One bit from 5170 rules out all sharp qubit pairs on this menu

**2a · OW-03.** Ask 5170 **whether 4947 paid its first or fourth new
receipt, or both**. Include that one bit alongside 4720's signed contacts.
No choice of weights or release labels on this panel gives two sharp,
complementary questions at 4720 that a single qubit can answer while also
accounting for the shared results. The obstruction already appears on the
two chosen settings. There is no such fit from which to predict a third
fringe.

[The fit at 4720 alone](README.md) · [One failed prediction at 5170](REMOTE.md) ·
[Checker](fringe.py) · [Untreated chains](../../../../../../openRSI/thermal/shells/common_rates.json.gz)

## A test that does not depend on the weights

Let B = 4720 choose between two settings, each spending one unit after
a local posting. A = 5170 reads its own book. Each setting must distinguish
two opposing preparation pools with certainty using B's book alone. On the
opposing pools of the other setting require both answers to be possible.
This includes the half-and-half test. The same four preparations must
work at both settings, with the detector independent of the preparation.

In a qubit fit each opposing pair occupies two orthogonal lines. The
binary yes effect is a rank-one projector because it has eigenvalues
zero and one. Every finer outcome, including the pair of complete books
at A and B, has a positive effect bounded by the projector for its B answer.
It must be a multiple of that projector. Therefore **each nonzero book
pair must occur in both opposing pools of the other setting**. The
same argument works if A reports only a bit from its book.

Each release gives a deterministic pair of books at each setting, for
fixed intake priority. Keep the union of releases used by the four pools.
For each release in this union there must be another giving

* exactly the same pair of books at the first setting, and
* a different B book at the second setting, since the two opposing pools
  there answer differently with certainty.

Apply the same test in reverse. Delete releases without partners, repeating
until no further deletion is possible. No used release can be the first
one deleted. An empty remainder excludes every choice of pools, even
with unequal weights. A nonempty remainder alone proves no fit.

## What the search covers

Use bounded Level 202 opening 1477, stock one, placement zero. Clear 8,192
each at 732 and 2124 together. Use the 520 single releases from the
[native panel](../../../../../../openRSI/thermal/shells/acquire_common_rates.py).
B has 6, 12 or 14 new untreated entries on 477, 30 or 13 releases
respectively. A cut numbered j spends immediately after entry j.
For each pair of cuts retain every release reaching both.

| Records included | Cut pairs surviving out of 91, per priority |
|---|---|
| B alone | 12, cuts 1–6 paired with 7 or 8 |
| B with one bit from A | 0 |

Only the twelve surviving pairs require A's report. Each requires at least
seven untreated entries at B, leaving 43 eligible releases. On all these
trials A receives four times or more. Its bit compares credits 216 and 219.
The bit was chosen after inspecting the panel. The exclusion is an exact
comparison on that panel.

Allowing B to choose the cut from signed postings gives the same exclusion.
The first payer is 4509 on 518 releases and 4505 on two. Within each
class every untreated payer sequence is a prefix of the longest, and
the outgoing doors turn in fixed order. A deterministic policy spending
on every trial therefore selects one cut per class on its support.
Partner releases must stay in the same class because the first receipt
is recorded. Identical cuts in a class give no partners either. If all
four pools also have identical untreated B distributions, a policy that
never triggers on some untreated word cannot be sharp. Both opposing
pools would give that same word on the corresponding trials.

Run `python3 -IBS fringe.py`. For each priority the checker computes
3,404 paid continuations by the [local replay](read.py) and matches
both receivers' books on the 176 overlapping
[native purchases](../../../../../../openRSI/thermal/shells/paid_return.json.gz).
The tested outcomes are the ordered local contacts. There is no
silence detector, external time input or remote control of the grant.

The release label and a classical response for each setting reproduce
these data. The exclusion concerns an exact two-dimensional carrier of
all preparation information on this menu. It leaves open noisy effects,
larger systems and other operations. It establishes neither contextuality
nor a recurring phase or rest frequency.
