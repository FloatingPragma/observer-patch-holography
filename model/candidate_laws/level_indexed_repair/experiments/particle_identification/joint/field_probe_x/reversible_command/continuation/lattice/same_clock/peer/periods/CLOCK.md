# What the sender’s clock rules out

**2a and 2b · The same [six grant histories](README.md) on both Level 202 collars.** N can choose a clock that makes the signals from P exactly regular. P can choose one that makes its own receipts exactly regular. For one ordering of the grants, no strictly increasing comparison of their records can do both.

We number the entries of the [archived books](records.json) from one, **including** the commissioning exchange W → N → W. Thus the first payer in the [earlier table](README.md) reaches N at N2. W, P and Z count incoming payments from N up to the end of the drive. Later purchases by the six buyers are separate. These are local labels. None identifies an initial moment for another observer.

## Two short intervals decide the question

In WPW the first four P signals arrive at N2, N6, N9 and N11. Use only the order in each book and the matching issues and receipts. The first four receipts at P obey

    N2 < P1 < P2 < N6
    P3 < N9 < N11 < P4

For instance, N responds to N2 by paying P. P issues to N after P2 and this payment becomes N6. The issue after P3 reaches N9, and the issue after N11 reaches P4. These inequalities are strict on any dating with positive transmission times.

The first P gap is shorter than the first received signal gap. The third P gap is longer than the third received signal gap. They cannot both be regular, even if the two periods may differ. More quantitatively, write A and C for the first and third signal gaps at N, and a and c for the corresponding gaps at P. If every crossing takes at least d on a proposed scale, then

    (A − C) + (c − a) ≥ 4d.

This is a constraint on a proposed comparison, with no global time in the records. It concerns the regularity of the two sequences. It says nothing by itself about the regularity of emission, which may occur between receipts.

## Which rates are fixed?

For each leaf receipt find the last N credit before N issues to that leaf and the N credit carrying its next reply. For the kth leaf receipt the lower index is 3(k−1)+i, with i = 1, 2, 3 for W, P, Z. The difference between upper and lower indices repeats as follows.

| Drive | W | P | Z |
|---|---|---|---|
| WWP | 1,1,1 | 1,1,1 | 1,7,4 |
| WPW | 2,1,1 | 4,1,1 | 1,7,4 |
| ZZP | 7,4,1 | 1,1,1 | 1,1,1 |

The [check](windows.py) omits unobserved final replies. In each long trial W3 and W12 lie inside N7–8 and N34–35. Similarly P3 and P12 lie inside N8–9 and N35–36, and Z1 and Z10 inside N3–4 and N30–31. Each nine-gap interval encloses 26 N gaps and fits inside 28. The lengths in any proposed comparison are bounded by the actual enclosing and enclosed spans, allowing arbitrary jitter.

For an indefinitely continued drive with passive buyers and enough storage, the hands return every six triples. The same reply table repeats. Leaf receipt k is therefore between two N indices of the form 3k plus bounded offsets. Dividing dates by k and taking limits gives a leaf mean interval **three times** the N mean whenever N has a positive finite limiting mean. Conversely, bracketing N by leaves a bounded number of indices either side of k/3 gives the reverse implication. This is conditional on repetition. Neither bounded jitter in dates nor equal individual intervals follows from a limiting mean.

## The exact ambiguity in travel

Restrict to the direct links between N and the three leaves. Suppose N credits are one unit apart, leaf credits three units apart and all direct flights take d. Allow arbitrary positive waits. **Every 0 < d < 1/2 works, and no larger value works.**

A one-gap round trip, for example N7 → W3 → N8, requires two flights and positive waits inside one N interval. For sufficiency give N receipt j date j, leaf receipt k date 3(k−1)+i+1/2, and each direct issue the date of its destination receipt less d. The checker verifies every local ordering at both ends of the interval, allowing ties there and requiring strict order throughout the interior by linearity. This construction fits all six books on these edges. It places no common flight constraint on buyer links. In WWP and ZZP it also makes the P signals regular. In WPW those signals have gaps 4,3,2.

## How much can N hide by retiming?

Any common price by receipt index alone fails across orders. WWP needs the two spans N3–6 and N6–9 equal. WPW needs N2–6 and N6–9 equal. This would identify N2 and N3.

Allow N to set the duration ending at each new receipt by its last payers, including the current one. Drop commissioning for this readout. A fixed positive price from the last two letters also fails. The WPW sequence contains both PWWP and PWP. The first gap costs the second plus the positive price for WW.

Three letters suffice. They require a price ratio of at least **three**. In the repeated WPW book the two-receipt gap costs WPW + PWP, while the four-receipt gap costs WPW + PWZ + WZW + ZWP. Equality forces the price of PWP to equal the sum of three positive prices. Here is one fitted rule attaining the bound. Use the available suffix until three letters have arrived.

| Suffix | Price |
|---|---:|
| PWZ, WZW, ZWP, PWW, PZZ, ZZW | 1/2 |
| PW, PZ, WPW, PWP, WPZ, ZPZ, PZP | 3/2 |
| Other | 1 |

This makes all P gaps three and all sparse payer gaps nine, including the irregular WPW trial. The rule also fits the other three cyclic shifts of the drives by the door recurrence. Those three are algebraic controls. The price table was chosen with the orders known. The sender comparison above still excludes joint regularity. A steady signal fitted on the receiver alone cannot justify using that price for physical work or propagation.

Run `python3 -IBS windows.py` here to replay the original checks and verify the comparisons, travel interval and retiming control.
