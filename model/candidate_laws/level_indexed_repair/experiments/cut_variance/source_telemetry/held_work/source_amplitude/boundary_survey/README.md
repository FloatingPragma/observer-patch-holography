# A boundary survey on the same forty-eight clearings

On bounded Level 202, twenty-five identified inward payments enter the region where the [two source counts](../README.md) were made. Every one gets a first exit. Across all sixteen source placements on each of three openings, the observers count **25 different exit doors and 69 interior payments**. The routes carry more information than either total. On opening 1500 the full entrance-to-exit map distinguishes every source placement. Three entrance reports suffice to determine whether the number of relocated sources is even or odd. [Source comparison and local dates](readings.json) · [Survey protocol](PLAN.md)

| Region | Homes | Distinct first-exit doors in the books | Interior payments |
|---|---:|---:|---:|
| A | 5 | 7 | 15 |
| B | 18 | 20 | 54 |
| Their union | 23 | 25 | 69 |
| Union extended through 5 and 12 | 25 | 27 | 75 |
| Union extended through 41 and 64 | 25 | 25 | 75 |

Each of the last two regions encloses the same four eligible original source locations and excludes all four alternatives. The second extension completes a six-edge loop. The same interior payment count therefore admits two distinct measured aperture counts. At the original union, variation of the source parity weights gives zero slope for both survey totals. At the positive reference the joint entropy of the two source counts has slope −ln(3)/2. The whole vector of counts by exit door is identical across placements. Consequently any fixed function of that vector, including unequal positive area weights for individual doors, has zero slope. Such a calibration cannot give the +ln(3)/(2η) area slope required **if** this record entropy is physical and equilibrium holds at fixed proper volume. Proper width per aperture, angular acceptance, light propagation, the volume calibration and which regional records enter equilibrium remain physical premises.

**2a and 2b · What the observers do.** On openings 1499, 1500 and 1501 first reproduce each archived source clearing byte for byte. Give every exterior home adjacent to the survey region three additional units. Each pays its three ordinary doors in cyclic order. After each inward payment, schedule the receiving home to forward its surplus and continue until the first outward payment. The entrance is a native, bilaterally recorded transfer. Future payments from the exterior follow the funded survey protocol. Each ray in the table is this chain of paid work. The scheduling, illumination and interpretation of these chains as a survey are supplied.

The reader checks both entries and their local dates for every working transfer. It follows each inward ticket through the next actual local issue after each receipt to the matching dated exit. Every interior issue belongs to precisely one such chain. [Native words from all 240 surveys](books.json.gz) · [Independent decoder](read_survey.py)

**What changes in an individual path?** On opening 1500, ticket (3, side 2, ordinal 645) starts one such path into home 0. At placement 0 observer 5 receives its exit on credit 1895. Move one source to its mate in placement 1 and 3 receives the exit on its own credit 1931. The two other surveyed paths from 1 into 4 and 6 have the same exits in this comparison. Across all sixteen placements those three entrance reports together distinguish parity; none of the pairs of entrance reports suffices. The three reports were selected after reading this opening. On each other opening, using the same three addresses and the 1500 decoding table gives two correct, two incorrect and twelve unrecognized readings. These records require following the paths in the full balanced survey. The observers' ticket matches supply the path identities.

## Why the balanced counts are exact

For a finite undirected region with three cyclic issues per home, suppose each home begins with one resident and its last-used door leads eventually out of the region if those doors are followed. The reader verifies this forest condition separately on every source clearing and mount. Suppose the driver sends exactly one payment inward per exterior door. Before any home could make its fourth issue, every internal neighbour could have paid it at most once, and every exterior door could also have paid it at most once. Its initial reserve and at most three receipts allow only three issues. Each ray therefore exits after finitely many steps. At completion every interior stock is one.

Compare each actual local sequence to a whole turn of three issues. Outgoing payments missing from that turn equal missing incoming payments at each home, by the final balance and the full inward illumination. Summing over the region shows that zero missing payments can go to the exterior. Thus every exit door receives once even for an opening with a cycle. The forest is needed for the interior length. As a finite control, take two adjacent homes, each with two exterior doors. Let each pay the exterior doors first and the internal door third. Four inward grants all leave directly, giving four interior issues where a complete turn at both homes would give six. In the tested forests, at any home missing an issue, the missing suffix of its cycle contains the last-used opening door. Its payee must likewise have missed an issue, by the same balance. Following those doors would therefore stay forever in the region, contrary to the checked forest condition. Every home made all three issues. Every outward door was paid once. This proof permits arbitrary order of the funded entrances under the specified forwarding and stopping rules.

The exit count and the sum of the in-region path lengths are operational measures in door and payment units. The positive control tests sensitivity to an actual change of region at matched interior work. The changing routes show that the probes can respond to the source even when both totals stay fixed. Translating the measurements into the area and volume of a common proper ball would require independently established transverse and radial standards on the same preparations. [Open gravity premises](../../../../../../openwave/GRAVITY.md)

Run the acquisition with NumPy and a C11 compiler. The independent reader needs only the Python standard library.

```sh
python3 -I -B acquire.py
python3 -I -S -B read_survey.py
```
