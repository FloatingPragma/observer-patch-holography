# When three observers agree on the wrong source

The question is which door 7133 paid first. The answer
can be read in its own book. We withhold that book and
try to recover the answer elsewhere. All experiments
here use [level-indexed repair v0.1](../../../../SPEC.md).
The final law remains open.

## 2a · Observer measurements

The [two-group reading](README.md) depends on the
response at 7134. For example, compare the ordinary
preparation omitting 7122 with the changed preparation
omitting 7134 and turning 7134 toward 7129. All six
books are identical through both groups, including the
directions of all payments from opening and the carried
marks in the cut. In one run the correct answer is
door 0, in the other door 2. This tie holds at either
receiving priority.

We used the original 42 trials to pick a [longer
test](LATE_PLAN.md). At each of 6945, 2752 and 2759,
count successive groups of receipts until the first
group of two or the fourth group. A following issue
closes each group. Infer the first paid door from the
digits. The entries 2, 32, 3332 and 3333 give 1, 2, 0
and 2 respectively.

On the [fresh cut trials](late.py) all three readers
were right in 22 of 24 runs. The two misses are the
**same preparation** at opposite receiving priorities.
The door at 7134 was 0, the opening stock at 7129 was
one and the door at 7106 was 1. Each reader saw 3332
and called door 0. The source paid door 2 first.

## 2b · Shared events

In the two confused cases 6945 received four groups
of the same sizes. The last two payers differed.

| First door at 7133 | Fourth group at 6945 | Fourth count at 2752 |
| ---: | --- | ---: |
| 0 | 2752 and 7104 | 2 |
| 2 | 2752 and 6950 | 2 |

This suggested [two tests](WITNESS_PLAN.md) on
disjoint sets of readers. For 3332, observer 6945
keeps door 0 only if it hears from 7104 in the
fourth group. Otherwise it calls 2.

Separately, 2752 can ask 7106 about the bypass. After
420 local receipts and paying all three neighbours,
7106 counts the replies before its next issue. If there
are only two, 2752 changes its 3332 answer to door 2.
The same comparison works with 2759 in place of 2752.
Neither test changes the verdict for any other code.

The [complete Level 6 runs](witness.py) used two fresh
backgrounds. All three reports agreed with the withheld
book on all six preparations. For seed 92178 the responses
were

| First door at 7133 | Groups used at 2752 | First group at 7106 | Door from the pair |
| ---: | --- | ---: | ---: |
| 1 | 2 | 3 | 1 |
| 0 | 3332 | 3 | 0 |
| 2 | 3332 | 2 | 2 |

**Neither member could always do this alone.** For
doors 0 and 2, the first 900 entries of 2752 agree
byte for byte. For doors 1 and 0, the first 899 entries
of 7106 agree. Both ties cover the entire local reading
used in this test, even with access to the carried marks.
The first 858 entries of 2759 also agree for doors 0 and 2.
In contrast, 6945 distinguishes those doors in entry 845.

For seed 92179 the first 900 entries at 7106 agreed
across all three settings. The far readers could already
identify the answer from their own counts. They kept the
right answer when they included 7106.

These are two comparisons of the same signal. No
individual unit has to carry the whole answer. The
readers use their local records and compare afterwards.
We checked the actual offers, responses and corresponding
issues at both ends of each contact used in the reports.
All six preparations reproduced the full history digest
and selected entries with reversed independent work.

## 1 · Substrate

The [integer calculation](witness.py) covers all
36 combinations of doors at 7134 and 7106 and stock
one through four at 7129, for each first door at 7133.
We keep the same 400 first directions as in the
[whole-sphere control](WHOLE_PLAN.md) with the stated
overrides. All other working registers start with
four units and all other first directions are free.
There are no later grants.

We count [missing inputs](PACKING.md) to enclose all
outside payments at each contact. The only change
to the account is the initial spendable reserve at
7129, on the second lane. It starts with the specified
stock less one. Thus after a cumulative deficit of
$d$ there, the cumulative outgoing deficit is
$\max(0,d-(s_{7129}-1))$. All the monotonicity and
per-side bounds still apply.

The bounds meet through the needed payment directions
at every reader, including all 24 entries after each
of the three main appointments and six after the
appointment at 7106. Out of 108 settings the four-group
count rule misses exactly the one above. Both revised
tests give the right answer in all 108. Reordering the
payers within a group preserves the payer set, count,
issues and later groups. This calculation predicts
the specified reports on the complete Level 202 sphere.
It makes no prediction about which marks they carry.

Recovering the source setting jointly shows how a
signal can be legible across several records. A charge
that follows the signal, a persistent species and a
proper duration per receipt remain unmeasured.

Run `python late.py --read` and `python witness.py --read`
to check the local evidence and bounds. Omit `--read`
to repeat the native settlements and compare all stored
prefixes and history digests. The [tests](../../../../test_paid_returns.py)
also pin the SHA-256 of each uncompressed archive.
