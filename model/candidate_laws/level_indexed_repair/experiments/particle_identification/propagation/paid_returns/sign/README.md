# Can a shortage carry the same sign through three exits?

**Observer 4918 can predict which neighbour loses a payment.
The sign that reaches that neighbour can be positive, negative
or zero.** What stays behind at 4918 makes up the difference.
Four earlier readers cannot identify how the loss started.

We used [level-indexed repair v0.1](../../../../../SPEC.md)
on complete Level 4 spheres. The final law remains open.
The [three-gateway comparison](FACE.md) shows why even the
combined sign leaves a counting explanation. It gives a
separate test of a charged pair in the paper's five-level code.

## 2a · What the receivers predict

In the [first test](PLAN.md) we change the first doors of
two senders. At junction 4972 each change costs one reply.
After its thirtieth local receipt the junction buys three
jobs. With neither change it gets three replies and pays
4975, 4985 and 4907. With either change alone it gets two
and pays the first two. With both it gets one and pays
only 4975.

At 4985, 4962, 4917 and 4918, count the replies after
three offers at local credits 33, 33, 36 and 36 respectively.
Stop at the very next issue. These readings hold in all
64 settings, including both receiving priorities. Each
reader's earlier book agrees across the four inputs for the
same opening and reserve choices.

| Opening | 4985 | 4962 | 4917 | 4918 |
| --- | ---: | ---: | ---: | ---: |
| Neither change or either alone | 3 | 3 | 3 | 3 |
| Both, no spare at 4985 or 4917 | 2 | 2 | 2 | 2 |
| Both, three spares at 4985 | 2 | 3 | 3 | 3 |
| Both, spares only at 4917 | 2 | 2 | 2 | 3 |

The [earlier loss](EARLY_PLAN.md) changes neither sender.
Taking one unit away at 4975 makes it miss 4972 earlier.
This costs 4907 a reply, then costs 4972 one more.
The two successive losses at the junction have the same
consequence downstream as losing two replies at once.
One extra unit at 4907 stops the second loss.

The books of Both and Early first differ at word 59 at the
junction. At the downstream readers their common prefixes,
including every mask, have the following lengths. A length
of 144 reaches the archive limit.

| Seed and priority | 4985 | 4962 | 4917 | 4918 |
| --- | ---: | ---: | ---: | ---: |
| 108151, either | 107 | 144 | 105 | 144 |
| 108152, ordinary | 101 | 127 | 125 | 144 |
| 108152, reversed | 101 | 129 | 125 | 144 |

In the [exit test](EXIT_PLAN.md), 4918 reads its previous
last payee and counts two or three replies through its next
issue. With two replies it predicts that this payee alone
will miss its return. With three it predicts no loss.
All 24 predictions hold. Each payee's own report still agrees
between Both and Early through this reading.

## 2b · Who gets the sign?

Match an offer and its receipt by the two sides, ordinal
on that contact and carried marks. From the recipient's
purchases after that receipt, check which go back and
match each one the same way. Stock comes from opening
credits plus receipts less purchases. This uses no common
time coordinate.

Subtract each single input's outgoing payments from Both
and add Neither. At 4972 this leaves \(+1\) to 4907,
\(-1\) to 4985 and zero to 4975. The positive difference
returns from 4907 to 4972. The negative difference follows
the table until a spare covers it. This calculation needs
all four openings. The exit forecast needs just one.

Use the [additive meter](../../../charge/CLASSIFICATION.md)
modulo three, with collector price zero. A stock unit at
\(u\) has price \(q_u\). Advancing its hand when it pays \(v\)
adds \(q_u-q_v\) to its hand account. The net debit at \(u\)
is therefore \(q_v\). In the exit test the lost receipt
contributes \(-q_u\) at \(u=4918\). Omitting the last job
leaves \(q_v-q_u\) there and costs the payee \(q_v\).
These are changes against full groups of three at each
of the readers' own appointments.

| Missing payee | Change left at 4918 | Change at payee | Openings |
| --- | ---: | ---: | ---: |
| 4913 | −1 | 0 | 4 |
| 4915 | +1 | +1 | 4 |
| 4917 | 0 | −1 | 4 |
| None | 0 | 0 | 12 |

## 1 · What fixes the calibration?

The [contact calculation](meter.py) finds one free
ternary coefficient per lane on 5,100 working homes with
20 collectors. An independent rank calculation agrees.
Normalize register 12 and register 13 to \(+1\).
Each lane then has 1,749 positive, 1,677 negative and
1,674 zero coefficients. Among 60 junctions opposite a
collector, the three neighbours have mixed prices at 36.
They are all positive at seven, negative at eight and zero
at nine.

All five registers from 4972 to 4918 cost \(+1\) in
this convention. Fixing 13 alone leaves register 12 free
at \(a\). Then 4985 still costs one but 4962 costs \(a\).
A missing payment leaves \(a-1\) at 4985. Keeping the
sign entirely mobile along the chosen line requires
\(a=1\). This choice was fixed before the readings.
No electric calibration follows from it.

## 2a and 2b · Ordinary traffic

With four units everywhere and no doors set by the experiment,
we tested [both directions of every link](ORDINARY_PLAN.md)
on the same line. U first buys three jobs. V replies with one
of three jobs, spending down to one retained unit. U then
gets two replies and skips V or gets three and pays everyone.
The table counts V's following replies, using all three
respondents' books. If none answers, V alone cannot date
the silence. Any positive count equals V's next job count.

| Seeds | U's action | Zero | One | Two | Three |
| --- | --- | ---: | ---: | ---: | ---: |
| 108171–108174 | Skips V | 16 | 53 | 93 | 0 |
| Same | Pays all | 0 | 77 | 261 | 976 |
| 108181–108182 | Skips V | 10 | 38 | 34 | 0 |
| Same | Pays all | 0 | 37 | 123 | 491 |

The first forecast of exactly two after a skip failed
69 times in 162 opportunities. Other payers could also
miss V. Four straight runs continued for two links and
85 for one. The two fresh spheres gave three runs of two
links and 28 of one. No clean loss crossed the entire
line in these openings. A link counts only when the
answering offer is the precise offer tested next.
Opportunities overlap. These are counts on fixed books.

**How much can earlier records guarantee?** Take a payer
other than U that paid V just before V's three offers.
Reconstruct its balance through that payment. If it has
at least three units left including its retained one,
it must pay V again. Indeed, let \(j\) be the number of
further jobs in its current purchase, at most two.
The next payment to V needs \(3-j\) more jobs by the
cyclic rule. After buying those \(j\) jobs and receiving
one from V, the payer can afford at least \(3-j\).
Its next purchase takes up to three jobs.

We [reserved two fresh seeds](PAYER_PLAN.md) for this
rule. It predicted 686 individual replies across the
comparisons. All occurred. When both other payers qualify,
the count is fixed. This covered 4 of 82 skips and 249
of 651 controls, all correct. The rule leaves 480 counts
open. Earlier records thus explain some clean transfers
without giving the excitation a persistent identity.

## Replay

Run from this directory. The first five commands settle
each whole sphere twice with opposite orders of independent
work, compare the complete fingerprints and job counts,
then check the archived bytes. Add `--read` to use the saved
books alone. The prepared runs store the first 144 words
at each enrolled register. The ordinary runs store their
complete books. [Tests and decompressed SHA-256 values](../../../../../test_signed_returns.py)
cover all five files.

```text
python runs.py
python runs.py --early
python runs.py --exit
python ordinary.py
python ordinary.py --fresh
python audit.py
python face.py
```
