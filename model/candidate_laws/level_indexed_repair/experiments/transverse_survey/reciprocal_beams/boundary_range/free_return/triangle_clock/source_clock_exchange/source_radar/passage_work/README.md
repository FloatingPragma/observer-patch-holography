# Which release paid for the return?

Observer 0 receives the same ticket at credit 1934 in two histories. In the first, 0 sent a travelling unit through 3. In the second, 0 kept that unit and 3 received a fresh grant. All 673 subsequent payments have the same senders, doors, ordinals and recipients. The local books at 0 and 3 distinguish the histories. This comparison uses grant 36 at 47 on the ordinary bounded Level 202 opening 1503/11. The original admission at 47 and all payments through 0's credit 1933 are identical on both runs. [Original free-flight books](../../../../held-books.json.gz) · [Preparation and clock comparison](../README.md)

### Follow the work from one observer to another

| Observer | Incoming ticket | Local credit | Next paid task |
| --- | --- | ---: | --- |
| 0 | 7, door 0, issue 644 | 1933 | Pay 3 on door 0, issue 646 |
| 47 | 30, door 1, issue 631 | 1908 | Pay 26 on door 2, issue 649 |
| 26 | 47, door 2, issue 649 | 1966 | Pay 13 on door 2, issue 657 |
| 13 | 26, door 2, issue 657 | 1974 | Pay 4 on door 1, issue 659 |
| 13 | 24, door 0, issue 665 | 1976 | Pay 26 on door 0, issue 660 |
| 47 | 26, door 1, issue 657 | 1909 | Pay 70 on door 0, issue 650 |
| 0 | 5, door 2, issue 638 | 1934 | The excursion ends at this comparison |

On a fresh copy of each cut, let the named observer attempt its next ordinary payment. If it cannot pay, admit one local grant and retry. Its neighbour must record the matching receipt. At 47 the price drops from one additional grant to zero on the incoming ticket at credit 1908. At 13 it drops from one to zero at credit 1974 and returns to one when 13 forwards the work to 4. All these prices also hold on the replacement funded at 3.

### Two controls preserve the return credit

At each fork, first hold the travelling unit at the caller. Each of the other 6,425 working observers attempts its next task without a grant. All attempts fail and their books stay unchanged. On a second copy keep the unit parked and fund the first intended recipient locally. Service the freely routable replacement until its return to the caller. The additional grant and held payer are interventions.

| Caller and held departure | Subsequent matched payments | Return on both histories | What distinguishes the replacement? |
| --- | ---: | --- | --- |
| 0 at 1933, intended payee 3 | 673 | Ticket (5, 2, 638), credit 1934 | 0 has 3,870 entries after the ordinary return and 3,869 after replacement. Immediately after the scheduled departure, 0 needs one grant to pay again on the ordinary arm and zero on the held arm. |
| 47 at 1908, intended payee 26 | 75 | Ticket (26, 1, 657), credit 1909 | 47 has 3,856 entries after the ordinary return and 3,855 after replacement. Its next payable door leads to 70 on the ordinary arm and to 26 on the held arm. |

The comparison covers the native compact issue and receipt words of all 6,426 working stations through each stated return. In the first pair, only 0 and 3 have different tapes. In the second, only 47 and 26 do. The caller's tape loses the withheld issue and the first intended recipient's tape loses its receipt. The reader reconstructs and compares each following ticket, payee, local version and receipt counter on both arms. The new grant is also recorded in a separate funding log. Additional metadata and reports that a later query could deliver are outside the tape comparison. Observer 13 has identical compact records and work prices in each pair. The unmodified replay reproduces the entire archived grant, including the payments after 0’s return.

The separate [signed-particle preparation](../../../../../../../../particle_identification/joint/exit_charge/README.md) uses its own terminal-work meter. A price of one grant here measures what it costs to pay a neighbour. Its equivalent in inertial energy remains open.

### What can the same passage say about distance?

On this same grant, the particle team priced the tasks at both ends of the 26-to-13 crossing. They also found 110 causally successive receipt gaps at 94 observers within 0’s 1933→1934 return. Their proper-time comparison tests an additional assumption that 0 maximizes proper time between those returns. Our range bound instead tests the elapsed coordinate time assigned to the two gaps at 13 in 47’s stationary reconstruction. [Particle team’s independent crossing and clock comparison](https://github.com/FloatingPragma/observer-patch-holography/tree/22afa10123ba783dc835cedc0465453db829af0b/model/candidate_laws/level_indexed_repair/experiments/particle_identification/joint/motion_clocks/gravity_track)

On the ordinary excursion, 47 sends at local credit 1908 and receives at 1909. In between, 13 receives at credits 1974, 1975 and 1976. The travelling work leaves 13 and comes back during those two gaps. After the last visit it follows 13 → 26 → 45 → 68 → 45 → 26 → 47. These are matched encounters. The 76 payments and the two gaps count different records.

In 47’s stationary reconstruction, let $D$ be the elapsed duration of the outer pair of events at 47. Let $H$ be the elapsed time that an **independent clock comparison** assigns to the interval between the first and last visits at 13, expressed in the same stationary time coordinate. For fixed endpoints separated by distance $d$, if transmission is bounded by $c$ along the outward and homeward pieces, each piece takes at least $d/c$. Thus $2d/c+H\le D$. The two gaps include excursions away from 13. A calibration for $D,H,c$ would give a physical upper bound on range. A measured radar distance would additionally need an independently identified ranging signal and a calibrated turnaround. Assigning every receipt gap the same positive duration in this common time coordinate would already give $H=2D$, inconsistent with the ordering. [Finite implication](RangeBudget.lean)

The [previous interval at the two observers](clock_cycles/README.md) reverses their roles, yielding a stationary range bound from two local duration ratios. The [prompt reply control](prompt_range/README.md) admits two different distance ratios even with calibrated receipt-to-receipt intervals. It identifies the physically timed receipt-to-issue interval at 13 as a discriminating measurement.

Run `python3 -IB replay.py` with the ordinary reference-law native dependencies from this folder. It compares the native journal against the archive and both interventions against the stored reading. In `firstTaskPrices`, a key gives the number of bilateral payments in the original grant followed by the challenged observer. Each arm reports the extra grants needed, the paid ticket and the payee. Payment numbers locate the comparison in the books. [Reproduction](replay.py) · [Exact readings](readings.json)
