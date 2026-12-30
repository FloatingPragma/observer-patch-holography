# Time the fork from one observer's notebook

A paid receipt advances Y's local clock by one. At the original near-fork launch, the largest timing ratio consistent with those whole ticks is **16/3**. Even if a distant event can occur anywhere between two of Y's marks, the ratio is at most **51/4**. Nine different launch phases give upper bounds of **31** and **96**, respectively. The earlier motor-clock analysis allowed 1,024 because it dated the events in a different clock. Here Y can make the comparison without synchronizing with another observer. [Test plan](PLAN.md) · [Continuously funded records](../return_pilot/meter.json.gz) · [Nine release phases](../return_pilot/release_phases/books.json.gz)

### Which tickets tell Y when the probe flew?

On two matched preparations P (home 12) issues the probe to Y. Y receives it, forwards it and the receiving station records its landing. The occupied preparation lands at F; the vacant preparation lands at O. Let *d* be the interval from P's issue to landing, and *v* the interval from Y's receipt to landing. The [three-direction comparison](../../../central_direction/README.md) uses the ratio of *v d* on the occupied arm to *v d* on the vacant arm. Both factors on each arm are expressed on **that copy of Y's clock**.

| Original launch, in Y ticks | Occupied arm | Vacant arm |
|---|---|---|
| Earliest witness for P's issue | After Y's third credit, Y paid P before P issued science | After Y's second credit, Y paid P before P issued science |
| Y receives science | Credit 17 | Credit 17 |
| Y forwards science | After credit 19 | After credit 19 |
| Landing bracket | After credit 19 and before F's payment reached Y at credit 20 | After credit 19 and before O's payment reached Y at credit 21 |

In the occupied notebook Y's entry 6 pays P's entry 1. P's entry 11 pays Y's entry 21. Y's entry 24 pays F's entry 29. F's entry 31 pays Y's entry 25. On the vacant copy the corresponding entries are Y5→P1, P11→Y20, Y23→O36 and O38→Y25. Entries count issues and receipts. Y's *clock* counts receipts. Each link is matched by door, payload and ordinal. The two copies need only a common credit unit. Shifting either clock origin leaves the ratio unchanged.

### Bounds that can be checked by hand

For whole ticks, give a remote event the number of Y receipts preceding it in any ordering consistent with the paid tickets and local pages. The occupied issue can be as early as count 3 and the landing as late as 19, giving at most (19−3)(19−17) = 32. The vacant issue must precede credit 17 and the landing follows credit 19, giving at least (19−16)(19−17) = 6. The reader constructs two full event orders attaining 32 and 6 simultaneously on their respective arms. If remote dates can take fractional values, the occupied product is bounded by (20−3)(20−17) = 51 and the vacant product below by (19−17)² = 4. This wider enclosure uses only the order of events relative to Y's marks.

| P's release phase | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Sharp whole-tick upper bound | 16/3 | 6 | 20/3 | 22/3 | 8 | 25/6 | 9 | 29/3 | 31 |
| Continuous upper bound in Y credit units | 51/4 | 57/4 | 63/4 | 69/4 | 75/4 | 13 | 21 | 45/2 | 96 |

Both Level 202 collar widths (14 and 18) and both held-return controls agree. At phase 3 all six choices of the later calibration pulse give the same result. As an information control, remove only the pre-flight Y→P match and keep all local notebook entries. P's issue then has no earlier Y credit in its causal past on any phase. This identifies exactly which shared record justifies the lower time bracket.

### What this establishes for gravity

We [repeated the six distance purchases on copies taken at the actual phase-3 landings](ranges/README.md). At 192 grants the narrow mounting admits no common inward transverse direction for any positive durations. The wide mounting would need a timing ratio above 1,142.95. Y's continuous cap is 12.75. The [independent uncertainty check](ranges/tolerance/README.md) preserves the exclusion across both mountings and both purchase sizes when each length moves independently by up to ±0.45%. This rules out a single inward transverse direction for all three guide settings in the registered work frames. A positive prediction of Newtonian attraction still requires an independently calibrated free probe and a source-to-motion law.

The [reference clock convention](../../../../../../../../../../../DETAILS.md#07--clocks-and-accessible-histories) assigns the same modular increment to each incoming credit. A single constant conversion to seconds cancels from the ratio. More generally, if all credit intervals used on both arms last between *m* and *M* in some second calibration, the continuous cap grows by at most (*M/m*)². The proof brackets each remote duration by whole intervals on Y. For example, a factor of two gives a nine-phase ceiling of 384. This is a tolerance for testing a calibration. The books alone establish the bounds in Y credits.

Run `python3 -IBS read.py`. It reconstructs the full local prefixes, pairs all archived tickets whose two endpoints were collected, checks their causal order, replays both extremal assignments and repeats the missing-ticket control.
