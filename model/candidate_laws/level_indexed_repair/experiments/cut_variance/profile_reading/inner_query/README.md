# What can observer 0 learn by sending a query?

Twenty inner observers initially have identical journals for four different placements of the ordinary source on bounded Level 202 opening 1501. Give observer 0 sixteen units in one dose after the source settles. Two later payments in its own notebook now separate **three of the four possibilities** into the classes below. No message contains the placement as a label. [Unqueried inner and outer books](../README.md) · [Experiment plan](PLAN.md)

| Placement | Payer at 0's credit 1931 | Payer at 0's credit 1940 | Outer-source inference on this opening |
|---|---:|---:|---|
| 0 | 5 | 7 | Both grants at their nearer homes |
| 4 | 5 | 3 | The grant at 4 moved to 13 |
| 8 or 12 | 7 | 7 | The grant at 6 moved to 1. The 4→13 move remains ambiguous. |

Nearer here means fewer working links from 0. Every source placement has four grants. The extra dose at 0 funds the instrument and is identical on all four arms. The two readings are receipts 16 and 25 after the dose. They identify the same classes as the entire common 25-receipt prefix. No single receipt among those 25 separates all three classes. The four source labels come from the separately checked outer counts. The two-receipt lookup was selected on this opening. [Bilateral deposit and query journals](questions.json.gz) · [Receiver readings and held transfers](readings.json)

### How much can the centre infer?

We tested doses 1, 2, 4, 8, 16 and 32 in independent continuations. At each dose we compared only positive local prefixes that all four placements reached. On 1501 the first four doses give the same positive-prefix class on all four placements. The full one-unit flight can already differ away from the centre: it uses 945 transfers on placement 4 and 943 on placement 0. Both go out through (6252,0), and observer 0 gets the same sequence of incoming doors. At dose 32, combining local issues and receipts again resolves the three classes. Even pooling **all six complete, unlabelled queries** cannot distinguish 8 from 12 at 0. The complete local words, including payload and length, agree for that pair at every dose.

This gives a quantitative optical limit on this particular central instrument. Under the two-aperture weak-field calibration in the parent experiment, let **u** be the shear difference between placements 8 and 12. Its two components cannot both vanish for independently specified positive endpoint masses and distinct ordered radii. The four placements are equally likely. Any estimate from the six unmarked home-0 records must assign the same value to 8 and 12. Its least possible mean squared error summed across both apertures is **‖u‖²/8**. Assign each singleton its calibrated shear and the ambiguous pair their midpoint to attain that bound. This is a resolution limit in terms of a conditional signal size. Measuring that shear or its size in physical units requires an optical instrument. [Finite error identity](UnresolvedPair.lean) · [Two-aperture prediction](../README.md#the-conditional-optical-reading)

The query can also distinguish source *distributions*. With equal prior odds, suppose the source chooses equally from (0,12) or equally from (4,8). A singleton reading tells 0 which distribution was used. The ambiguous pair gives equal odds. The best success probability on one 16-unit query is **¾**, compared with ½ for the original twenty identical books.

A paid reply from home 19 separates the last pair during the same 32-unit
query. Observer 0 then has a four-way source reading on 1501. [Local relay
and held controls](relay/README.md)

### What transfers to a different opening?

On 1499, a dose of eight separates all four placements by its twelfth receipt. On 1500, the best of the six doses distinguishes the 6→1 move alone. No four-way decoder was found on the enrolled 1501 calibration, so none qualified for its planned transfer test. In a follow-up we applied the 1501 three-class lookup unchanged. The full 25-receipt pattern recognizes none of the eight held trials. The shorter two-receipt lookup produces two correct answers, three incorrect answers and three unknowns across those trials. A calibration learned on one opening can return a confident wrong source on another.

Run `python3 -I -S -B check.py` in this folder for all 72 comparisons. It checks both ends of every working payment, conservation on the entire graph and all one-unit trajectories. With NumPy and a C compiler, `python3 -I -B measure.py` repeats the native deposits and queries.
