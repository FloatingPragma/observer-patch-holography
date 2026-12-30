# Can the two reference windows fall on opposite sides of a two-to-one ratio?

In the original bounded Level 202 flight (source 5 paid 96, seed 1477, pilot at 35’s second local entry), let P be 56’s first-to-second flight receipt interval and Q be 52’s second-to-third. From just after its first receipt through its second, home 56 pays through door 0 and receives through inlet 1, the word `00 04`. Home 52 records `01 04` across Q. All three target arrivals at 35 are inside Q and its first gap contains P. A reference ratio at most two would force the second target gap to be shorter than the first. [Measured windows and sharp passive bound](../README.md)

**A finite implication.** Suppose that at each of the two homes each of its three payment doors and each of its three receipt inlets contributes a fixed positive local clock increment. Read the sum only at the receipts. All twelve increments are free, can differ between homes, and must transfer between funding preparations. Both clock origins can be chosen afresh at each exposure. Holding and propagation times remain free along every signed causal path. Under those hypotheses, **Q/P > 24/11**. No port weight, transit duration or numerical lapse is prescribed to derive that inequality.

Only three books are needed to force the bound. None is the target flight or its source preparation. Each cell below lists two signed order relations between receipt pages, each counted from the start of its respective book. Use the physically identified observer rather than a receipt’s position in a combined file.

| Measured book | Earlier → later local pages | Second comparison | Integer multiplier |
| --- | --- | --- | ---: |
| Source purchase of 92 | 52:32 → 56:21 | 56:5 → 52:1 | 3 |
| Same purchase of 92 | 52:32 → 56:21 | 56:35 → 52:55 | 6 |
| Source purchase of 128 | 52:64 → 56:39 | 56:5 → 52:1 | 2 |
| Source 97, four-unit pilot at 35 page 6 | 52:3 → 56:1 | 56:10 → 52:11 | 11 |

The two paths in each row allow the clock origins to cancel. Count the signed door operations between the named pages, divide the coefficient vector by its positive common divisor and multiply by the tabulated integer. Adding the four rows and the six positive port contributions specified in the verifier gives **11Q − 24P > 0**. The verifier follows paths through all participating homes and never assumes a signal arrived immediately. It uses the archived source and ordinary pilot books. This is a retrospective comparison across independent preparations.

**How sharp is it?** Across eight source purchases and 372 original and changed-source flights, the exact range for the additive clocks is **(24/11, ∞)**. The archive contains a strict integer assignment with Q/P=3. Two closed limiting assignments also satisfy every order weakly. One has (P,Q)=(11,24), the other (0,1). Mixing them with the strict assignment attains every interior ratio, with origins free on each preparation. No limiting assignment with a zero interval is claimed as a physical clock.

**A source-blind counterexample.** An observer may instead keep one positive duration for each *complete* interval word between receipts, without adding a separate price for each operation. The same table at that home must work on every preparation. One exact table gives P=60, Q=90, **Q/P=3/2** and respects strict signed causality on all 380 books. Both readers use only local words and ignore the source label. In this counterexample the measured passive nesting forces the final gap at 35 to be shorter. The additive model’s lower bound is compatible with a longer final gap but does not by itself establish its sign.

Thus the records decide the threshold under additivity; they do not establish that physical lapse is additive in local signed work. Both clock choices are compatible descriptions of the evidence on these preparations. An independent measurement comparing intervals with identical multisets of local operations grouped into different receipt words would test the condition responsible for the result. All numbers are in relative observer units.

Run `python3 -IBS read.py` here. The [exact candidate calendars](calendars.json) serve as existence and limiting witnesses. The lower-bound proof uses only the recorded comparisons and positivity. [Original source control](../source_control.py) · [Funding-transfer books](../../clock_sweep/higher_dose/signed_clock/source_transfer/)

A [prospectively registered reversal](reversal/README.md) subsequently changed the preparation while retaining source 5’s purchase of 96. In the new free flight, the entire Q and a further positive 52 interval fit strictly inside P. This reverses their original order and excludes either stationary calendar on the expanded domain.
