# Can P tell that two jobs met at D?

**Yes. P can certify both arrivals from its first two receipts and
one issue. It needs no extra grant.** The extra observation is a
credit report carried through the other arm of the guide. These
are prepared Level 202 experiments with level-indexed repair v0.1.
The final law remains open.

## 2a · What the two observers read

Give P = 32676930 and V = 32674355 the two reader roles in the
[ordinary service](../../../SPEC.md). Both begin at credit zero.
No source has a label. P and V report the latest credit of the
other that has reached them through payments. Intermediate payers
retain the greater of two reports. Both arms can send this
information without a direct P to V contact.

P tests three consecutive entries, starting with its first.

| Local entry at P | Credit of V known to P |
| --- | ---: |
| Receives from K = 32674341 | 0 |
| Pays D = 32676953 | |
| Receives from D | 2 |

The [prediction](CLOCK_PLAN.md) uses just this table. It says D
has already received from P and Q = 32676940 before its first issue.
On the original double launch the other observer, V, hears from
32674364, 32674358 and Q. Its first report of P's credit 1 arrives on
that third receipt. The same three reports reach V on both of the
[tied alternatives](APERTURE.md).

### Why the table certifies a joint arrival

Use two extra units on a settled opening, single residents at P,
V, Q and D, and no grants there. D pays P first. Q pays D first.
V pays 32674358 first and Q second. V and D are in the same lane,
two contacts apart. Leave the other opening doors free. The argument
uses ordinary alternating service and immediate delivery. It needs
no rate for that service.

* P has already paid D and has yet to receive anything from D before
  the last line. That line must therefore be D's first issue.
* The report of credit 2 has left V. By the end of the visit when
  that report first leaves, V has made at least two payments. It
  retains one unit, has received at least two and has at most two
  jobs. Its second payment reaches Q.
* Q sends to D on its first issue, at latest on the next visit of
  Q's lane after receiving from V. This is also the earliest visit
  when any relay can pass the new V report into D. D cannot use it
  before that delivery. Hence D has also received from Q.

Two payments have reached D before its first issue. With just two
jobs both must be there. This is a sufficient test for the catch.
Other catches can have different reporters. The conclusion says
nothing about who funded the two payments.

## 2b · Prediction and independent checks

On the [fixed opening](APERTURE.md), allow the two grants at any
of the 19 outside residents, including twice at one. Without the
credit column P's three entries fit 101 of the 190 releases. Only
two grants at 32674364 fit the full table. Both priorities at each
of twelve mountings give that answer in the corresponding roles.
All 4,560 sets of payment words match those in the earlier runs
without the two readers. The first mounting supplied the search
data. The others reuse the same local pattern.

### Can a changed door imitate the result?

Use [the earlier question at W](QUESTION_PLAN.md). Begin with a
vacancy at U = 32674367 and a resident at W = 32674362. On one
copy fill U directly, on another fund W to pay U. Balance the cost
with three remote stations. A = 32674318 has a resident, B = 32674315
and C = 32674330 are empty. A starts toward B, B toward C.

| Funding | Earlier payments | W's answer on two grants at 32674364 | P's two readings |
| --- | --- | --- | --- |
| U, A, B | A to B, B to C | U | 0, 2 |
| W, B, B | W to U, B to C | 32674347 | 0, 2 |

Both preparations cost three grants, worth −1 on the ternary meter.
Every holding matches. Only W and A have different ready doors.
Earlier tickets remain in the journals. W gives the answer formerly
associated with the other donors. P's prediction survives, even on
copies with no inquiry. On the other two donor pairs, prepayment
prevents V from receiving anything. The question then never fires.
Those are missing trials for W, counted separately from a negative
reply. All three mountings that collect both signs give these results
under both priorities.

### Does the rule require simultaneous funding?

At 32676953 delay the second grant by every possible number of
half-visits from one through clearance of the first, with all
19 choices of each donor. These are laboratory settings. Under each
priority the table accepts two of 7,353 trials. Both use the same
single donor as the simultaneous success. Both are the same local
admission at 32674364. It pays K, hears K, pays U and receives its
second grant before its next opportunity to pay. Its payment book
alone differs from the simultaneous success. D and both readers
agree, including the 14 payments in the catch and the three changed
readings at P, Q and V.

On the same donor, admitting the second grant one or two half-visits
after the first gives P two receipts before its first issue. Even a
last report of 2 then fails the sequence test. From five half-visits
through clearance P sees the right payment sequence but both reports
are zero. A late release can therefore conceal the original source
from this detector. The detector describes a joint arrival. A
credit comparison supplies neither proper duration nor a rest energy.

[Changing the paid preparation](EXCHANGE.md) produces the same catch
from opposite launch signs. All 21 allowed reader pairs within two
contacts then give identical journals.

### Reproduce

Run `python -IB credits.py` for the [native acquisition](credits.py)
at collar widths four and seven. The permutation places P's home in
the first reader slot and V in the second, retaining lanes, names,
door order and priorities. Run `python -IBS clocks.py` to
[check](clocks.py) the [stored records](clocks.json.gz). For each
receipt the checker traces the matching issue and the local prefixes
at each end. It derives both credit sequences without reading the
service order. It also checks the delayed payments by independent
service and compares D's private book only when scoring the prediction.
