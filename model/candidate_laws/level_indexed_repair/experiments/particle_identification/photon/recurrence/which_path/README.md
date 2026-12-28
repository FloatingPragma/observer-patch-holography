# A late probe can read the route while the original stays captured

**Two physical relays can each identify which way 1357 launched one unit.** The distinction survives four returns to 1712 and a common escape to 1765. It also survives leaving the original unit at 1765 and releasing a different probe. Both relays can be made to give the same positive answers with the original source off. This identifies an independently readable memory of the route. [Plan and controls](PLAN.md) · [28 preparations](books.json.gz) · [Eight held calibrations](offring.json.gz)

## What circulated?

Match every issue to its receipt on the two [held solo flights](../held.json.gz). On each edge count forward payments minus reverse payments. Subtract the map for launch door 1 from the map for door 0. The entire difference is **one directed circuit**, 1357 → 1714 → 1719 → 1712 → 1353 → 1358 → 1357, with zero difference on every other edge. In that orientation, the six net edge counts are (1,1,1,0,0,0) on door 0 and (0,0,0,−1,−1,−1) on door 1. These are currents of paid units. An identification with electric current or magnetic flux would require a field-sensitive calibration.

Off this circuit, every edge incident to either 1716 or 1725 has zero **net** current on both flights. On door 0, each relay received from its neighbor on the circuit and paid that neighbor back. On door 1 neither relay was visited. A new probe can distinguish these two histories without reading the earlier books.

## The original and an independently released probe

Keep one resident at 1765 so the same travelling unit passes through its usual 1766→1765 ticket and continues. All marks are muted. On matched copies with the reporting clock at 1712, the terminal actually reads its fourth mark. With both reporting stations moved away, no clock mark travels. The measured sides agree in these two settings.

At fresh station 1784, select one of two return paths before launch. Up to the selected relay, every station after 1765 is new to both flights. The issuing side of the fresh fork changes with its setting and agrees across launch doors at each setting. The selected relay then **always makes a positive payment**. Its new incoming ticket is the first on the same physical side for both launch doors.

| Independent guide setting | Relay's new payer | Relay pays after launch 0 | Relay pays after launch 1 |
| --- | ---: | ---: | ---: |
| Guide from 1784 toward 1763 | 1763 → 1716 | 1716 → 1723 | 1716 → 1719 |
| Guide from 1784 toward 1773 | 1726 → 1725 | 1725 → 1700 | 1725 → 1714 |

Next make 1765 vacant. The original unit is absorbed there and traffic stops. Release one independent unit at 1788, on the fresh side of the terminal. It gives **the same four replies**. Throughout this probe the only entry at 1765 is its original receipt from 1766. The independent unit never touches that station or the source. On the unmarked trials it reaches either relay without a clock, page or source label. The reply depends on the relay’s next ready door.

With the original source off, both relays send the independent probe back toward the circuit. Priming a relay with an immediate out-and-back payment along its previously traversed edge changes its reply to the launch-0 answer even though the priming current on every edge at that relay is zero. In a held control, admit a primer from its other outside neighbor and catch it at the circuit vertex. **No payment on any of the six circuit edges** occurs before the separate probe. The same reply changes; removing the primer restores the other reply. This separates the physical sensitivity to one local prior issue from any need for circulating electric charge or polarization in the captured unit. [Independent ticket reconstruction](read.py)

## Which optical comparison does this constrain?

Suppose a proposed coherent preparation uses the two sharp launches as alternatives and preserves this independently readable guide record. In a balanced two-path recombination, let the conditional environment vectors be \(e_0,e_1\). An observer who ignores the environment sees a plus-port probability \((1+\operatorname{Re}(e^{i\phi}\langle e_0,e_1\rangle))/2\). For the two outcomes of any environment probe, insert its positive effects into the inner product and apply Cauchy–Schwarz. If its conditional wrong answers have probabilities \(a,b\), the inclusive phase-fringe visibility satisfies

\[
V\leq |\langle e_0,e_1\rangle|\leq\sqrt{(1-a)b}+\sqrt{a(1-b)} .
\]

The late probe gives \(a=b=0\) on these sharp preparations. **Retaining that discriminator in the coherent experiment forces zero inclusive visibility** for interference between these two alternatives. Errors of at most 1% on each alternative would permit visibility of at most 0.199. The comparison uses all trials, stable calibration and a recombiner with no access to the guide record. The actual launches are individually prepared, with no supplied relative phase. A new preparation could erase the record; a joint measurement on the guide, or an internal polarization independent of the route, calls for its own test. The experiment establishes neither a free polarization state nor a measured optical fringe.

Both physical collars of radii 12 and 13 gave the same words in all 36 preparations. Outside the prepared local apparatus every working site has one resident, with no exterior grant. Run `python3 -IBS read.py` for the two-ended receipt checks, and `python3 -IB acquire.py` and `python3 -IB acquire.py --off-ring` for the native replays.
