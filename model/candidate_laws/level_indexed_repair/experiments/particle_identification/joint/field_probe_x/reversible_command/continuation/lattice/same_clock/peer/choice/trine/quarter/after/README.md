# Two earlier receipts predict either late answer

**2a and 2b · Level-indexed repair v0.1.** The junction at **1028** on complete Level 4 or **32674306** on either of two bounded Level 202 placements records two signs. The experimenter then chooses which of two questions to ask. After one private exchange, predicting the answer from the two signs succeeds on **every trial**. The original three-direction quantum calibration allows at most **three out of four** on its calibrated states. Keeping just the two final positive fractions hides the difference.

[Predictions](PLAN.md) · [Five local books per trial](books.json.gz) · [Replay](test_after.py) · [Finite bound and a model with one more level](BOUND.md)

## Which phase comparison survives?

Use the [three facing pairs](../README.md). The controller loads both gate instructions, then chooses the straight or turned order of the paid relays. The first two pairs send one sign each to the junction. A mask of 3 or 5 means plus, 7 means minus. Call those signs $a,b$. The junction records two receipts and an issue before the final setting. Give the third pair’s U two units for the reference question Z or its V two for the phase question M. Let ordinary service settle. Multiply all three incoming signs. This product is the answer.

Use the [balanced census](../check.py) of two copies of L+ and one of Z+. For each gate order count 96 prepared trials per setting, with the same ticket weights throughout.

| Positive answers per 96 at each placement | Straight | Turned |
|---|---:|---:|
| Direct Z | 48 | 48 |
| Direct M | 48 | 72 |
| M after recording Z | 48 | 48 |
| M after a blank payment | 48 | 48 |
| Z after a private exchange | 48 | 48 |
| M after a private exchange | 48 | 48 |

On the direct trials changing the gate leaves the **entire Z book identical ticket by ticket**. Even conditional on each $a,b$, direct M rises from 12 to 18 positives in 24. This is a controlled phase response in the [earlier representation](../PROOF.md). The instruction weights and gate order are supplied. A classical account of the private instructions still works.

## A mark and a blank

| Placement | Third U | Third V | U outlet | V outlet |
|---|---:|---:|---:|---:|
| Level 4 | 1074 | 77 | 1085 | 78 |
| Both Level 202 | 32676968 | 32676905 | 32676945 | 32676910 |

After $a,b$, first give U two units and let it finish. The junction has now recorded Z. Alternatively give U just one unit. In that case U pays V, V pays back the joined mask 7, and U delivers 7 to its outlet regardless of U’s original sign. This is the blank. The private writers retain their books.

Now give V the usual two units. In both cases its outlet receives 7 on its first receipt. The junction receives no fourth sign. Compare this outlet receipt with $a,b$ from the junction. On direct M trials this same comparison agrees with the junction's product on every ticket. When Z was recorded, the new product is fair even separately for either Z answer. A repeatable sharp Z measurement leaving the corresponding trine pole would give positive M fractions 1/4 after Z+ and 3/4 after Z−. The measured fractions are both 1/2. A fixed decoder of just $a,b$ and the V outlet’s first payload cannot repair that mismatch. The direct M+ and M− trials together cover all eight triples and force the product rule on each, even for a randomized decoder. A detector with additional memory could behave differently.

The blank also removes the contrast. The payments themselves suffice to explain this loss, so the loss alone cannot establish quantum conditioning.

## A decision after the first two receipts

In a separate experiment, **before** releasing either of the first two pairs, give third U one unit. Permit just U to V and V to U. Park the returned surplus. Both now hold mask 7 and both face out. The laboratory and the two payers know about the intervention. Every payment word outside the two stations is unchanged through the junction's first two receipts and issue. This is a comparison of payment books, excluding the controller's balance and choices.

At this point the junction can already predict $-ab$. Ask Z or M as before on separate copies. Either way the third mask is 7. For example, on Level 4 with split 1 and initial signs 0 (archive key `100`) in straight order the junction's first entries are `1b 1d 18`. Direct Z and M give third receipts `1c` and `2c`. After the exchange each gives `3c`. At 32674306 the corresponding prefix is `1c 1b 18`, with direct receipts `1d` and `2d` and exchanged receipt `3d` on either choice. Read the mask by dropping the three low bits. The paid contacts inside this protocol explain the change without assigning elapsed time to the service order.

| Straight order, balanced census | Z positives | M positives | Correct predictions of $-ab$ across both questions |
|---|---:|---:|---:|
| Direct | 48 | 48 | 96/192 |
| Private exchange | 48 | 48 | 192/192 |

Under the calibrated sharp relations $Z+M=-N$ with $N^2=I$, the sum of the two signed means for a given earlier record has magnitude at most one. With equal weight on the two questions this gives a success bound of 3/4. [The proof](BOUND.md) allows arbitrary correlations with the earlier record and arbitrary extra dimensions. If the detector and its earlier record are the same measurement operations, the exchanged input must lie wholly outside the original support. One additional level suffices for the displayed junction statistics. A change of apparatus is another explanation. No change of clock or basis reconciles the two forecasts within the original support.

## Reproduce the comparison

Run `python3 -IBS test_after.py` here for the local books and the earlier trine checks. With the [native dependencies](../../../../two_returns/README.md#replay), run `python3 -IBu acquire.py` for the [acquisition](acquire.py). It compares both traversal orders and records the junction, U, V and both outlets at the stops. In addition to the planned 64 straight instructions it includes the same 64 with turned gate order. The two choices, two exchanged choices and two prior-payment controls make six histories per instruction and traversal. These are exact censuses. Repeated tickets and placements supply no independent sampling precision or physical preparation probabilities.
