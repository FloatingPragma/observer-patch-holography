# What do two observers' clocks read beside the retained source?

On each of two bounded Level 202 patches, 124 and 101 exchange signed payments and read their own three-sector modular hands. One incoming payment advances the installed hand by one increment. Each observer keeps the lap count. The total budget and clock mechanism are supplied. The issues, arrivals, their order, and the number of local ticks before the source changes come from the settled repair. [Preparation and controls](PLAN.md) · [Modular hand and reciprocal pulse records](../README.md)

With three donor grants, B alone can purchase a job for one further grant in preparation B3. In C3, C alone can do so. In the blank each needs two. Independently bidding on copies verifies these prices at both ends of each exposure. Protect the original preparation by ending the exposure before the first receipt at an initially vacant source landmark. Equal transmitter funding and its asymmetric controls were tested. Here are the results when 124 receives 24 grants and 101 receives six.

| Source | Receipts at 124 and 101 | Allowed period at 101 in units of the period at 124 | Same test using the first 7 and 6 receipts |
|---|---:|---:|---:|
| B3 | 9, 9 | (4/5, 1) | (4/5, 5/4) |
| C3 | 7, 6 | (1, 5/4) | (1, 5/4) |
| Blank | 7, 6 | (1, 5/4) | (1, 5/4) |

These are exact **open** intervals conditional on each clock keeping a steady period during its exposure. Both full-record bounds touch equality. A common ratio such as 9/8 fits all three receipt-count controls. Those controls retain the causal evidence for ordering their selected receipts and impose no shared stopping event. The direct pulse spacing from emission to reception also changes. The first two pulses in each direction span 1 emitter tick and 1 receiver tick on B3. On C3 and the blank the forward spans are 2 and 1, and the reverse spans are 1 and 2.

In **all 22 settings**, B3 and the blank give distinct dated books at the selected clock pair. C3 and the blank give **byte-identical books** at both selected stations, including the opening receipt counts, doors, order and marks. Any calculation on that pair of records alone must return the same result on C3 and the blank. The separate job bids do distinguish these preparations. This comparison covers the protected exposures on the two tested patches.

### What could the clocks see before a fresh payment from the source?

B3 already leaves a receipt during source preparation. When the clock experiment opens, 124 and 101 show counts (1, 0) on B3 and (0, 0) on C3 and the blank. The corresponding opening counts at 20 and 23 are (1, 1) and (0, 0). There is also a difference within the exposure itself. Stop reading a local journal before the first entry that could depend on a fresh issue from B, and compare equal-length prefixes with the blank, ignoring all marks. On each of the five ordinary drives, 124's second incoming payment uses a different door. The same test finds no difference at 101. Both 20 and 23 distinguish B3 on their five drives. Thus observers can detect the earlier preparation before a new message from B reaches them. A static gravitational response and a persistent record of source preparation still need an independent discriminating test. [Causal prefix check](precontact.py)

### How the journals give a bound

Number the selected receipts locally starting at 1. In a proposed stationary comparison, assign receipt number i at the first station comparison date i, and receipt number j at the second station date δ + qj. The offset δ is unknown and q is positive. Local book order and both signed ends of each transfer determine which events must precede which. If the first station's i precedes the second station's j, then δ > i − qj. If the second station's l precedes the first station's k, then δ < k − ql. The largest lower bound must be strictly below the smallest upper bound. Eliminating δ gives the table. Every admissible set of anchor dates extends to the finite record order by placing its undated events in order between the anchors. This tests causal comparability and leaves the durations of individual waits and flights free.

For example, on B3 the seven periods from receipt 2 through 9 at 101 lie strictly inside the seven periods from 1 through 8 at 124. On C3 one period at 101 strictly encloses one at 124. Each observation rules out exactly equal stationary rates on that full record. Neither supplies a minimum departure from equality.

### Funding, independent arrivals and a second pair of observers

* On B3, giving each transmitter 12 grants excludes **every** steady ratio for its full receipt stream. The apparatus can therefore violate the stationarity hypothesis itself.
* Keep the transmitters at 24 and 6. Let observers 127 and 102 independently fund arrivals at 124 and 101 with six and twelve grants. When only those payers' arrivals mark time, B3 admits (3/5, 4/3) and C3 and the blank admit (1/3, 3). Equality fits all three. With the reference budgets reversed, the full streams on C3 and the blank both require (7/6, 3/2). A positive separation from equality can thus also occur with both source landmarks vacant.
* At stations 20 and 23, which receive the released job, six grants apiece on B3 admit (6/7, 7/6). Changing to 24 and 6 gives (1, 7/6). C3 and the blank provide just three and two dated receipts at that asymmetric setting. B3's first three and two put no bound beyond positivity on the ratio.

The readings distinguish several proposed clock comparisons. To attribute a clock shift to gravity, the observers still need a common physical calibration that holds when the source and the payers are changed. The record ratios use no external clock.

### Replay

Run `python3 -ISB read.py --all` to check the three archives and every witness. In the simulator environment, run `python -IB acquire.py`, `python -IB acquire.py --references` and `python -IB acquire.py --shell` to regenerate and check every record on collar widths 14 and 18. There are 15 transmitter exposures, 36 additional-payer exposures and 15 shell-station exposures per width. [Acquisition](acquire.py) · [Independent reader](read.py)
