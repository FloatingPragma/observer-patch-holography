# What do two boundaries learn about the same four sources?

On a bounded Level 202 slice, observer 72 could identify which of two stations received a grant by counting payments at either of two doors. This worked at both openings where we discovered the reading. At a third opening the same detector gave exactly the same counts for every location of all four grants. At the outer boundary even observers pooling every archived endpoint journal could not distinguish any of the sixteen placements. All three openings still gave the correct total of four grants. [Registered third-opening test](PLAN.md) · [Results](readings.json)

## What the observers count

**2a · Local measurements and 2b · Consensus.** Four stations can admit one unit each. In the presence experiment each unit can be switched on or off. In the location experiment each unit is always present and one switch moves it between two distinct stations. On the bounded graph the pairs are (0,3), (2,9), (4,13) and (6,1). Equal exposure to all sixteen settings gives each switch independent fair odds. The eight source stations can check the total independently by adding fresh issues less fresh receipts in their own clearing journals. The original and cleared local stocks are equal. The odds and the funding are preparation choices. [Original apparatus and controls](../README.md)

Boundary number k surrounds homes reachable from 0 in at most k working contacts. On every crossing, two observers compare the paid label sequence in each direction. A home dates the encounter by the index of its own journal entry and its local credit count. No comparison needs a common time zero. Cuts with an absorbing door in the region are excluded. We replayed the six archives on whole Levels 0 and 3 and a bounded Level 202 slice, then acquired a third opening of the identical bounded graph. The seven openings contain 224 clearings. [Native control archive](books-202-1501.json.gz) · [Bilateral decoder](read.py)

## One grant can cross several boundaries

Let Q be outward issues less inward receipts on all doors of a boundary. Local balance gives the enclosed funding on each exposure. For a set of four independent fair switches, a cut has a constant baseline plus four signed switch responses bᵢ. Expanding the covariance of two cuts gives Σ bᵢ dᵢ / 4 from their respective responses. The decoder checks this against the joint records for every pair of cuts, both funding menus and every opening. It also checks each possible fixed funding total in the presence menu.

| Bounded Level 202 presence experiment | What observers can count |
|---|---|
| Boundaries 6, 7 and 8 | All three give the same total K, from zero to four. Each variance is 1. The variance of the sum is 9. Treating the three readings as independent would give 3. |
| Same boundaries, fixed K | Every signed count is K. The variance of each count and of each annular difference vanishes. |
| Boundaries 0 and 4 | The inner group counts one possible grant and the outer group counts three, including that one. Variances are 1/4 and 3/4, with covariance 1/4. The standard deviation after summing the two counts is √(3/2). Adding their separate standard deviations gives (1+√3)/2. |

The perfectly correlated case shows why agreement of the two ways to add amplitudes on exterior cuts cannot identify new gravitating mass on each layer. They agree already by counting the same funding several times. The unequal-coverage case separates the operations with native records. Under fixed total K = k, two counted source subsets S and T have covariance k(4−k)(4|S∩T|−|S||T|)/48. This follows by counting the ways to choose k of the four stations. Fixed total can leave measurable redistribution between partial boundaries.

## A shared placement signal and a held counterexample

Door 49 → 72 crosses cut 7. Door 72 → 103 crosses cut 8. Observer 72 can count the first door's fresh receipts and the second door's fresh issues in one notebook. Each counterpart can independently confirm its own count. Move the second grant from 2 to 9 and vary all three other switches. Every setting admits exactly four units, and both signed boundary totals stay four.

| Bounded opening | Count at 49 → 72 | Count at 72 → 103 | Both counts match the frozen reading |
|---|---|---|---|
| 1499, discovery | 2 with the grant at 2, 1 at 9 | 2 at 2, 1 at 9 | 16 of 16 |
| 1500, discovery | 2 at 2, 1 at 9 | 2 at 2, 1 at 9 | 16 of 16 |
| 1501, registered control | 0 for every setting | 1 for every setting | 0 of 16 |

On each discovery opening the two gross counts have variance and covariance 1/4. Their sum has variance 1, twice the sum of their separate variances. Their difference is always zero, as are the changes in the signed net at these two individual doors when locations vary. Equal gross counts do not identify an individual unit in transit. With only the second switch set, 72 receives from 49 at credit 1732, entry 3466 on opening 1499, then sends to 103 at credit 1733, entry 3469. Opening 1500 reverses the order, with the issue at credit 1730, entry 3463 and the receipt at credit 1732, entry 3466. [Local clock entries](readings.json)

For a detector-independent control within the archived instrument, take the tuple of complete fresh compact journals of each endpoint cohort (inner and outer at cuts 7 and 8). Two settings indistinguishable to any one of the four cohorts must have the same value for a preparation fact that every cohort can read. Closing that relation transitively gives the finest common partition. Including both discovery openings allows a different decoding table on each opening and side. It leaves three distinguishable cases: the grant is at 9, or it is at 2 and the fourth grant is at 6 or at 1. Only the switch 2 → 9 survives as a nonconstant linear combination of individual switches, up to rescaling and adding a constant. To see this, the groups contain pairs differing on each of switches 0, 2 and 3 alone. These groups and their separation apply to this menu and journal format. [Exact partition and equivalence check](read.py)

On opening 1501, the two endpoint cohorts of cut 7 have four and one distinct journal tuples respectively. At cut 8 both cohorts have exactly one, even allowing the complete compact journal at every endpoint. Thus this outer boundary can detect the total across the presence menu while every four-grant placement gives identical observer records there. The test covers the compact paid journals through clearance. Another detector can ask a new question or send another probe.

## Which gravity premise does this test?

The [per-cut theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/PerCutCollarComposition.lean) requires additive variances of independent **source components within each cut**. It defines each layer's induced mass as one positive amplitude, then sums those amplitudes. It imposes no independence between adjacent layers. The measured covariance and the held counterexample limit two interpretations of these tickets: independence of repeated exterior counts and a universally readable four-grant placement in the two registered doors. Neither is required by the theorem.

The remaining physical comparison is to prepare equal independently measured ordinary mass and vary a locally measured overlap contribution, then predict how independently calibrated area or light and motion records respond to that same contribution. The amount per unit of mass, proper spacing of cuts, and ordinary gravitational coupling remain open for these records. The theorem's conditional relation a₀ = Gn²c counts n cuts per unit of proper length and c units of variance per unit of mass. No opening determines either calibration. [Dark matter paper, proposition on per-cut composition](../../../../../../cosmology/oph_dark_matter_paper.tex) · [Gravity scorecard evidence](../../../openwave/GRAVITY.md)

## Replay

Run these commands in this directory. The first uses only the Python standard library and checks all seven openings against the saved result. The second uses NumPy and the unchanged native settlement engine to reproduce the third archive byte for byte after decompression.

~~~sh
python3 -I -S -B read.py
python3 -I -B acquire_control.py
~~~

[Which source could account for the order of two payments?](annular_balance/README.md)
