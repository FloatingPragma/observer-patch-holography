# Can a three-sector dial identify a phase?

**Register 539 can display the probabilities of a rotating
dial at six successive settings using ordinary payments.**
The other readers can account for its entire reading. The
weights change between settings. There is no measured phase
evolution here.

On a complete Level 3 sphere, observers 535 and 541 predict
539's first receipt count on 16 preparations. With 527 they
predict it on 32 more. The first count means the number of
receipts **before the first issue**, including zero. The same
book at 539 illustrates why keeping all the counts and payers
changes what a clock can establish.

This is Level-Indexed Repair 0.1. The final law remains open.
[Which comparison would separate the predictions?](THIRDS.md)

## 1 · What was supplied

Use the [two hidden histories](../../source_cone_geometry/arrivals/reciprocity/replies/pulses/echoes/hidden_histories/README.md)
with 51,000 units, placement one and seed 61081. Call their
alternatives A and B. Use ordinary supply and then the original
probe, a unit moved from 0 to 542. The two new panels change
the openings further.

* [Three readers](PLAN.md). Move one additional unit from 0
  to 532. Its first payment goes to 535 or 539 by the starting
  door.
* [Four readers](FOUR.md). Also return 2,999 units from 522 to
  0. Its first payment now goes to 527 or 539 by the starting
  door. This is a follow-up to the first panel.

Test both priorities on every combination. No intervention
during settlement. An apparatus choice, including the
weight of an opening in a mixture, is an input.

## 2a · Predict the first count

Use only the first issues in the other books and the supply
choice. Put b = 0 if 541 first pays 542 and b = 1 if it first
pays 516. Let m be the credit at 535's first issue. In the
four-reader panel let j be the credit at 527's first issue.
In the first panel put j = 0 by convention. Withhold 539's
book and predict its credit n as

    k = 3 − j − m
    n = k                 ordinary supply
    n = k + b             with the probe.

For example, with the probe, 535 has two receipts and 541
pays 516. In the three-reader panel this gives n = 2.
In the four-reader panel, if 527 also reports one receipt,
the prediction is n = 1.

**Reason.** On the [first dispatch](../../../SPEC.md), 530 pays
both 535 and 541. The only possible additional payment to 535
comes from 532, which pays exactly one of 535 and 539. With
three readers, 522 pays all its doors, including 539. With
four readers, it pays just one of 527 and 539, and 527 has
no other payer before its first issue. Thus k counts the
payments from 522 and 532 to 539. Register 541 receives
only from 530 and its first payee distinguishes A from B.
With the probe, 542 pays 537 in A and 539 in B. Without
the probe it pays neither before 539 issues.

All 48 predictions match, including the payer lists in each
priority order. These are exact checks over a finite panel.
The two ways to send one of 522 and 532 toward 539 on the
second panel have the same count and different payers.

## 2b · What can the readers agree on?

The [ticket check](../../../test_dispatch_phase.py) matches
issues and receipts by sender, door, ordinal, recipient and
packet labels. The comparisons use separately retained books
on the same settlement. The prediction is a comparison of
reports afterwards. It makes no claim that 539 knows the
other counts when it issues. There is no synchronization
or common elapsed time in the calculation.

With the probe, the sum of the participating counts gives
3 or 4 according to the first payee at 541. At 539 alone
the payer list distinguishes A from B by the presence of
542. Even dispensing with the payer names leaves more
information than the sector alone.

### A signal that disappears on inspection

Use the first panel with the probe. Call n = 2 a click.
On either A or B, give each door at 532 equal weight among
the two selected settings.

| First payment at 532 | n on A | n on B |
| --- | ---: | ---: |
| To 535 | 1 | 2 |
| To 539 | 2 | 3 |

Both click rates are one half. Pair A with a payment to 535
and B with one to 539. There are no clicks. Swap the pairings
and every trial clicks. Both mixtures are balanced in A and B
and in the two door choices. They differ in the correlation
between those choices. The two marginal frequencies alone
cannot identify interference.

### What retaining the counter costs a phase interpretation

Take a proposed two-dimensional description on orthogonal
alternatives A and B. Hold the measurement, including the
independent distribution of its settings, fixed across
calibration and test. Give each outcome i a positive effect

$$
 E_i=\begin{pmatrix}a_i&z_i\\ \bar z_i&b_i\end{pmatrix},
 \qquad \sum E_i=I.
$$

The probabilities on A and B give the diagonal entries.
Positivity requires \(|z_i|\le\sqrt{a_i b_i}\), completeness
requires \(\sum z_i=0\). For a click made up of outcomes in S,
the maximum probability range as the relative phase varies
at populations \((1-p,p)\) is

$$
 4\sqrt{p(1-p)}
 \min\left(\sum_{i\in S}\sqrt{a_i b_i},
           \sum_{i\notin S}\sqrt{a_i b_i}\right).
$$

Indeed the two sums of cross terms cancel. The triangle
inequality bounds either sum. Attain the bound by choosing
real terms of one sign in S and the other sign outside,
scaling the larger total down to match the smaller. Opposite
pure phases then give the extremes. This proves sharpness
over all such effects compatible with the specified
probabilities. The diagonal effects always remain possible.
Any further jointly readable report can only tighten the
bound by Cauchy–Schwarz.

Keeping only click or no click permits a range of one at
p = 1/2. Keeping n itself leaves just one common outcome,
n = 2. Only its cross term could be nonzero, and the sum
forces it to vanish. In fact the click effect must be I/2.
The two correlated mixtures above violate the fixed
independent setting premise. They retain a classical
explanation throughout.

### Two components of a phase

Repeat on the second panel with the probe. Weight k = 0,1,2
equally on each basis path. Split the middle weight equally
between its two routings. For a varying phase at fixed
nonzero populations, changes of the probability vector
lie along the real and imaginary parts of the vector of
cross terms. With r outcomes common to both paths, the
largest possible dimension is min(2, max(0, r−1)). The sum
constraint gives the upper bound. With two common outcomes
use small opposite real terms. With three use small terms
of equal magnitude spaced by a third of a turn. In the
latter case a known pair of independent components can
distinguish a full turn of phase in the probabilities.

| Retained at 539 | Common outcomes | Maximum independent components |
| --- | --- | ---: |
| Sector n modulo three | 0, 1, 2 | 2 |
| Full credit n | 1, 2 | 1 |
| Ordered payers | None | 0 |

The rows give separate limits when **only** the indicated
calibration is imposed. The actual book retains all three.
A perfectly distinguishing report jointly readable with the
measurement forces zero contrast, even if nobody consults
it. This conclusion concerns this fixed path pair. A different
encoding, a destructive measurement incompatible with the
report, or a changing population is a different test.

## Replay

From this directory run `python -IBS observe.py` with Python
3.11 or later. The [reader](observe.py) checks SHA-256 over
the decompressed [first](dispatch.json.gz) and [second](four.json.gz)
panels. Each entry gives the settings, settlement fingerprint,
reader addresses and journal prefixes. To repeat all native
settlements with NumPy and a C11 compiler on Linux run

```sh
python -IB acquire.py
python -IB acquire.py --reverse-work
```

The [acquisition](acquire.py) compares both traversal orders
against the same records.
